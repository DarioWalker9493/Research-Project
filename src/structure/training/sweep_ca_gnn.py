#!/usr/bin/env python3
"""Resumable validation-only H100 hyperparameter sweep for AF3 C-alpha GNN.

Stage 1: deterministic random/global search and local refinement, all with seed 42.
Stage 2: retrain ten best stage-1 configurations using five fixed seeds,
         select by validation ENSEMBLE MAE. No test prediction or evaluation.

Each trial writes to a unique directory. Rerunning the same command reuses
complete trials, and an interrupted trial can be retried. The orchestration
stops starting new trials before the Slurm walltime and reserves time for stage 2.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import random
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
TRAIN = HERE / "train_ca_gnn.py"
ROOT = HERE.parents[2]
DEFAULT_ROOT = ROOT / "artifacts/gnn/af3_ca/spatial_sweep_v2"

SEEDS = (42, 123, 456, 789, 2026)
WIDTHS = (64, 96, 128, 192, 256)
LAYERS = (2, 3, 4, 5)
BATCHES = (64, 128, 256)


def atomic_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, sort_keys=True, default=str) + "\n")
    tmp.replace(path)


def fingerprint(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def compact_config(c: dict):
    return {
        "width": int(c["width"]),
        "layers": int(c["layers"]),
        "batch_size": int(c["batch_size"]),
        "dropout": round(float(c["dropout"]), 5),
        "lr": round(float(c["lr"]), 9),
        "weight_decay": round(float(c["weight_decay"]), 10),
    }


def config_key(c: dict) -> str:
    return json.dumps(compact_config(c), sort_keys=True)


def sample_global(rng: random.Random):
    return compact_config({
        "width": rng.choice(WIDTHS),
        "layers": rng.choice(LAYERS),
        "batch_size": rng.choice(BATCHES),
        "dropout": rng.uniform(0.04, 0.42),
        "lr": math.exp(rng.uniform(
            math.log(0.00015), math.log(0.004)
        )),
        "weight_decay": math.exp(rng.uniform(
            math.log(1e-6), math.log(0.01)
        )),
    })


def sample_local(rng: random.Random, base: dict):
    width_idx = WIDTHS.index(base["width"])
    batch_idx = BATCHES.index(base["batch_size"])

    return compact_config({
        "width": WIDTHS[max(
            0, min(len(WIDTHS) - 1,
                   width_idx + rng.choice((-1, 0, 1)))
        )],
        "layers": max(
            min(base["layers"] + rng.choice((-1, 0, 1)),
                max(LAYERS)),
            min(LAYERS)
        ),
        "batch_size": BATCHES[max(
            0, min(len(BATCHES) - 1,
                   batch_idx + rng.choice((-1, 0, 1)))
        )],
        "dropout": max(
            0.03, min(0.45,
                      base["dropout"] + rng.gauss(0, 0.07))
        ),
        "lr": max(
            0.0001, min(0.006,
                        base["lr"] * math.exp(rng.gauss(0, 0.50)))
        ),
        "weight_decay": max(
            1e-7, min(0.025,
                      base["weight_decay"] * math.exp(rng.gauss(0, 0.9)))
        ),
    })


def make_global_plan(n: int, seed: int):
    rng = random.Random(seed)

    baseline = compact_config({
        "width": 128,
        "layers": 3,
        "batch_size": 128,
        "dropout": 0.15,
        "lr": 0.001,
        "weight_decay": 0.0001,
    })

    configs = [baseline]
    keys = {config_key(baseline)}

    while len(configs) < n:
        trial = sample_global(rng)
        if config_key(trial) not in keys:
            keys.add(config_key(trial))
            configs.append(trial)

    return [
        {
            "trial_id": f"G{i:04d}",
            "config": c,
            "phase": "global",
        }
        for i, c in enumerate(configs)
    ]


def load_or_create_plan(path: Path, make):
    if path.is_file():
        return json.loads(path.read_text())

    plan = make()
    atomic_json(path, plan)
    return plan


def score_from_summary(path: Path, expected_seeds: int):
    if not path.exists():
        return None

    try:
        summary = json.loads(path.read_text())

        if summary.get("num_seeds") != expected_seeds:
            return None

        if summary.get("pilot"):
            return None

        if summary.get("test_evaluated") is not False:
            return None

        if expected_seeds == 1:
            result = summary["mean_validation_mae"]
        else:
            result = summary["ensemble_validation_metrics"]["mae"]

        result = float(result)

        return result if math.isfinite(result) else None

    except (ValueError, KeyError, TypeError, json.JSONDecodeError):
        return None


def write_csv(path: Path, rows: list[dict]):
    if not rows:
        return

    cols = list(dict.fromkeys(k for r in rows for k in r))
    tmp = path.with_suffix(path.suffix + ".tmp")

    with tmp.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cols)
        writer.writeheader()
        writer.writerows(rows)

    tmp.replace(path)


def trial_dir(root: Path, trial: dict) -> Path:
    return root / "screen" / trial["trial_id"]


def get_screen_results(root: Path, plan: list):
    records = []

    for item in plan:
        path = trial_dir(root, item)
        mae = score_from_summary(
            path / "validation_summary.json", 1
        )

        if mae is not None:
            records.append({
                "trial_id": item["trial_id"],
                "phase": item["phase"],
                "validation_mae_seed42": mae,
                "directory": str(path),
                **item["config"],
            })

    return sorted(
        records,
        key=lambda x: x["validation_mae_seed42"]
    )


def make_local_plan(root: Path, global_plan: list,
                    n: int, seed: int):
    results = get_screen_results(root, global_plan)

    if not results:
        return []

    rng = random.Random(seed + 97531)
    top = results[:min(20, len(results))]

    keys = {
        config_key(row["config"])
        for row in global_plan
    }

    local = []
    attempts = 0

    while len(local) < n and attempts < n * 200 + 1000:
        attempts += 1

        parent = rng.choice(top)
        cfg = sample_local(rng, parent)

        if config_key(cfg) in keys:
            continue

        keys.add(config_key(cfg))

        local.append({
            "trial_id": f"L{len(local):04d}",
            "config": cfg,
            "phase": "local",
            "parent": parent["trial_id"],
        })

    return local


def train_command(args, trial: dict,
                  out: Path, *, final: bool) -> list[str]:
    c = trial["config"]

    return [
        sys.executable,
        str(TRAIN),

        "--device", args.device,
        "--graph-mode", args.graph_mode,
        "--output", str(out),

        "--epochs", str(
            args.final_epochs if final else args.screen_epochs
        ),
        "--patience", str(
            args.final_patience if final else args.screen_patience
        ),

        "--width", str(c["width"]),
        "--layers", str(c["layers"]),
        "--batch-size", str(c["batch_size"]),
        "--dropout", str(c["dropout"]),
        "--lr", str(c["lr"]),
        "--weight-decay", str(c["weight_decay"]),

        "--seeds",
        *(str(s) for s in (SEEDS if final else (42,))),
    ]


def run_trial(args, trial: dict, out: Path,
              *, final: bool, deadline: float):
    n_seeds = len(SEEDS) if final else 1

    old = score_from_summary(
        out / "validation_summary.json", n_seeds
    )

    if old is not None:
        print(
            f"[CACHED] {trial['trial_id']} score={old:.5f}",
            flush=True
        )
        return old

    remaining = deadline - time.monotonic()

    if remaining < 90:
        print(
            f"[TIME] no time for next {trial['trial_id']}",
            flush=True
        )
        return None

    out.mkdir(parents=True, exist_ok=True)

    cmd = train_command(
        args, trial, out, final=final
    )

    atomic_json(
        out / "sweep_trial.json",
        {
            "trial": trial,
            "command": cmd,
            "kind": "five_seeds" if final else "screen",
        }
    )

    max_trial_minutes = (
        args.final_trial_minutes
        if final else args.screen_trial_minutes
    )

    timeout = max(
        60,
        min(
            remaining - 35,
            max_trial_minutes * 60
        )
    )

    print(
        f"[START] {'FINAL' if final else 'SCREEN'} "
        f"{trial['trial_id']} "
        f"{trial['config']} "
        f"timeout={timeout / 60:.0f}min",
        flush=True
    )

    start = time.monotonic()
    status = "failed"

    try:
        with (
            (out / "stdout.log").open("w") as stdout,
            (out / "stderr.log").open("w") as stderr
        ):
            result = subprocess.run(
                cmd,
                stdout=stdout,
                stderr=stderr,
                timeout=timeout,
                check=False
            )

        status = (
            "completed"
            if result.returncode == 0
            else f"exit_{result.returncode}"
        )

    except subprocess.TimeoutExpired:
        status = "timeout"

    except OSError as exc:
        status = f"launch_error:{exc}"

    duration = time.monotonic() - start

    value = (
        score_from_summary(
            out / "validation_summary.json", n_seeds
        )
        if status == "completed"
        else None
    )

    atomic_json(
        out / "sweep_status.json",
        {
            "status": status,
            "seconds": round(duration, 2),
            "score": value,
        }
    )

    print(
        f"[END] {trial['trial_id']} "
        f"{status} "
        f"score={value if value is not None else 'NA'} "
        f"{duration:.1f}s",
        flush=True
    )

    return value


def check_manifest(args, root: Path):
    paths = {
        "train_script": TRAIN,
        "model_script": ROOT / "src/structure/models/ca_gnn.py",
    }

    manifest = {
        "sweep_version": 1,
        "graph_mode": args.graph_mode,
        "search_seed": args.search_seed,
        "global_trials": args.global_trials,
        "local_trials": args.local_trials,
        "top_k": args.top_k,
        "screen_epochs": args.screen_epochs,
        "screen_patience": args.screen_patience,
        "final_epochs": args.final_epochs,
        "final_patience": args.final_patience,
        "file_sha256": {
            name: fingerprint(path)
            for name, path in paths.items()
        },
    }

    dest = root / "sweep_manifest.json"

    if dest.exists():
        old = json.loads(dest.read_text())

        if old != manifest:
            raise RuntimeError(
                "Sweep settings/model/training code changed. "
                "Use a NEW --output directory instead of mixing results."
            )
    else:
        atomic_json(dest, manifest)


def main():
    p = argparse.ArgumentParser(description=__doc__)

    p.add_argument(
        "--output", type=Path, default=DEFAULT_ROOT
    )
    p.add_argument(
        "--device",
        choices=("cpu", "cuda"),
        default="cuda"
    )
    p.add_argument(
        "--graph-mode",
        choices=("spatial", "sequence_only"),
        default="spatial"
    )

    p.add_argument("--global-trials", type=int, default=200)
    p.add_argument("--local-trials", type=int, default=120)
    p.add_argument("--top-k", type=int, default=10)
    p.add_argument("--search-seed", type=int, default=2026)

    p.add_argument("--screen-epochs", type=int, default=120)
    p.add_argument("--screen-patience", type=int, default=16)

    p.add_argument("--final-epochs", type=int, default=220)
    p.add_argument("--final-patience", type=int, default=25)

    p.add_argument("--search-hours", type=float, default=8.0)
    p.add_argument("--total-hours", type=float, default=11.65)

    p.add_argument(
        "--screen-trial-minutes",
        type=float,
        default=25.0
    )
    p.add_argument(
        "--final-trial-minutes",
        type=float,
        default=50.0
    )

    args = p.parse_args()

    if not TRAIN.is_file():
        p.error(f"Missing training code: {TRAIN}")

    if (
        min(
            args.global_trials,
            args.top_k,
            args.screen_epochs,
            args.final_epochs,
            args.screen_patience,
            args.final_patience
        ) < 1
        or args.local_trials < 0
    ):
        p.error("Invalid number of trials, epochs or patience")

    if not (0 < args.search_hours < args.total_hours):
        p.error("Must have 0 < search-hours < total-hours")

    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=True)

    check_manifest(args, root)

    start = time.monotonic()

    search_deadline = (
        start + args.search_hours * 3600
    )
    final_deadline = (
        start + args.total_hours * 3600
    )

    print("Resumable AF3 C-alpha sweep", flush=True)
    print("Output:", root, flush=True)

    print(
        f"Mode={args.graph_mode}; "
        f"{args.global_trials} global + "
        f"{args.local_trials} local trials, "
        f"top {args.top_k} x {len(SEEDS)} seeds",
        flush=True
    )

    print(
        "NO held-out TEST evaluation; "
        "all ranking on validation.",
        flush=True
    )

    plan_path = root / "global_plan.json"

    global_plan = load_or_create_plan(
        plan_path,
        lambda: make_global_plan(
            args.global_trials,
            args.search_seed
        )
    )

    # Stage 1a: global random search
    for item in global_plan:
        if time.monotonic() >= search_deadline - 90:
            print(
                "[TIME] global stage search budget reached",
                flush=True
            )
            break

        run_trial(
            args,
            item,
            trial_dir(root, item),
            final=False,
            deadline=search_deadline
        )

    global_done = len(
        get_screen_results(root, global_plan)
    )

    local_path = root / "local_plan.json"

    # Stage 1b: local refinement near strong configurations
    if (
        global_done >= max(10, args.global_trials // 2)
        and time.monotonic() < search_deadline - 90
    ):
        local_plan = load_or_create_plan(
            local_path,
            lambda: make_local_plan(
                root,
                global_plan,
                args.local_trials,
                args.search_seed
            )
        )

        for item in local_plan:
            if time.monotonic() >= search_deadline - 90:
                print(
                    "[TIME] local stage search budget reached",
                    flush=True
                )
                break

            run_trial(
                args,
                item,
                trial_dir(root, item),
                final=False,
                deadline=search_deadline
            )

    elif local_path.exists():
        local_plan = json.loads(local_path.read_text())

    else:
        local_plan = []

    results = get_screen_results(
        root, global_plan + local_plan
    )

    write_csv(
        root / "screen_leaderboard.csv",
        results
    )

    print(
        f"Stage1 completed: {len(results)} / "
        f"{len(global_plan) + len(local_plan)}",
        flush=True
    )

    if not results:
        raise RuntimeError(
            "No successful screen trial: "
            "inspect screen/*/stderr.log"
        )

    # Stage 2: five-seed retraining of best configurations
    shortlist_path = root / "final_shortlist.json"

    shortlist = load_or_create_plan(
        shortlist_path,
        lambda: [
            {
                "rank_stage1": i + 1,
                "trial_id": row["trial_id"],
                "validation_mae_seed42": (
                    row["validation_mae_seed42"]
                ),
                "config": {
                    k: row[k]
                    for k in (
                        "width",
                        "layers",
                        "batch_size",
                        "dropout",
                        "lr",
                        "weight_decay"
                    )
                },
            }
            for i, row in enumerate(
                results[:args.top_k]
            )
        ]
    )

    final_results = []

    for selected in shortlist:
        out = (
            root / "final_five_seeds" /
            selected["trial_id"]
        )

        val = score_from_summary(
            out / "validation_summary.json",
            len(SEEDS)
        )

        if (
            val is None
            and time.monotonic() < final_deadline - 90
        ):
            val = run_trial(
                args,
                selected,
                out,
                final=True,
                deadline=final_deadline
            )

        if val is not None:
            summary = json.loads(
                (out / "validation_summary.json").read_text()
            )

            final_results.append({
                "trial_id": selected["trial_id"],
                "stage1_rank": selected["rank_stage1"],
                "screen_mae_seed42": (
                    selected["validation_mae_seed42"]
                ),
                "ensemble_val_mae": val,
                "mean_seed_val_mae": (
                    summary["mean_validation_mae"]
                ),
                "sd_seed_val_mae": (
                    summary["sd_validation_mae_across_seeds"]
                ),
                "ensemble_val_rmse": (
                    summary["ensemble_validation_metrics"]["rmse"]
                ),
                "ensemble_val_r2": (
                    summary["ensemble_validation_metrics"]["r2"]
                ),
                "ensemble_val_spearman": (
                    summary["ensemble_validation_metrics"]["spearman"]
                ),
                **selected["config"],
                "directory": str(out),
            })

    final_results.sort(
        key=lambda r: r["ensemble_val_mae"]
    )

    write_csv(
        root / "final_leaderboard.csv",
        final_results
    )

    report = {
        "status": (
            "finished"
            if len(final_results) == len(shortlist)
            else "partial"
        ),
        "selection_metric": "ensemble_validation_mae",
        "n_screen_successful": len(results),
        "n_final_complete": len(final_results),
        "n_final_planned": len(shortlist),
        "best": (
            final_results[0]
            if final_results else None
        ),
        "hours_used": (
            (time.monotonic() - start) / 3600
        ),
        "test_evaluated": False,
        "important": (
            "Many validation comparisons cause selection optimism. "
            "Report final generalization only on a held-out "
            "peptide-disjoint test set after freezing the configuration."
        ),
    }

    atomic_json(
        root / "sweep_summary.json",
        report
    )

    print("\n===== SWEEP RESULT =====", flush=True)
    print(
        json.dumps(report, indent=2, default=str),
        flush=True
    )

    if len(final_results) < len(shortlist):
        print(
            "Partial sweep: rerun SAME command/output "
            "to finish incomplete trials.",
            flush=True
        )
        return 3

    return 0


if __name__ == "__main__":
    sys.exit(main())
