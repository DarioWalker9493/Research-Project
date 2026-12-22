#!/usr/bin/env python3
"""49-case Full-MSA ORCA recovery v6.2: SCF warmstart / MPI / Cartesian."""

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import run_full_msa_xtb_gfn2_v1 as base
import run_full_msa_orca_native_gfn2_v1 as prod
import plan_run_full_msa_orca_recovery_v1 as v1
import plan_run_full_msa_orca_recovery_v2 as v2
import plan_run_full_msa_orca_scf_recovery_v3 as v3
import plan_run_full_msa_orca_geometry_recovery_v4 as v4

ROOT = base.ROOT
MANIFEST = ROOT / "artifacts/qm_full_msa/full_msa_orca_recovery_v6_2.csv"
V61_MANIFEST = ROOT / "artifacts/qm_full_msa/full_msa_orca_recovery_v6_1.csv"
INPUTS = ROOT / "data/qm/full_msa/orca_native/recovery_v6_2_inputs"
OUTPUTS = ROOT / "data/qm/full_msa/orca_native/gfn2_alpb_water_recovery_v6_2"

FIELDS = [
    "recovery_id", "xtb_task_id", "case_id", "peptide_id",
    "cohort", "strategy", "charge", "multiplicity", "atom_count",
    "source_sha256", "prior_result", "prior_result_sha256",
    "restart_source", "restart_source_sha256",
    "restart_xyz", "restart_sha256",
    "v2_manifest_sha256", "v61_manifest_sha256",
    "v3_manifest_sha256", "v4_manifest_sha256",
    "runner_sha256",
]

SUCCESS = prod.SUCCESS
FAIL = prod.FAIL
SCF = "SCF_WARMSTART"
MPI = "MPI_RETRY"
GEO = "CARTESIAN_GEOMETRY"


def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def read_json(path):
    return json.loads(path.read_text()) if path.is_file() else {}


def read_frozen_csv(path, expected):
    sidecar = path.with_suffix(".sha256")
    need(
        path.is_file()
        and sidecar.is_file()
        and sidecar.read_text().split() == [base.sha(path), path.name],
        f"Invalid frozen manifest: {path}"
    )
    with path.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    need(len(rows) == expected, f"Unexpected rows in {path}")
    return rows


def classification(result, folder, case):
    need(result.get("status") == FAIL, f"Unexpected v2 status: {case}")
    reason = result.get("failure_reason", "")

    if "TimeoutExpired" in reason:
        return "V6_1_EXCLUDED"
    if "Geometry not converged" in reason:
        return GEO

    logfile = folder / "orca.out"
    with logfile.open("rb") as f:
        f.seek(max(0, logfile.stat().st_size - 2000000))
        ending = f.read().decode("utf-8", errors="replace")

    if case in {"fullmsa_0416", "fullmsa_0421"}:
        stderr = (folder / "orca.err").read_text(errors="replace")
        need(
            re.search(r"signal 11|Segmentation fault", stderr, re.I),
            f"Unconfirmed MPI segfault: {case}"
        )
        return MPI

    need(
        "SCF NOT CONVERGED AFTER 125 CYCLES" in ending
        and "error termination in LEANSCF" in ending,
        f"Unconfirmed SCF error: {case}"
    )
    return SCF


def plan():
    need(not MANIFEST.exists(), f"Refusing overwrite: {MANIFEST}")

    v2rows = read_frozen_csv(v2.MANIFEST, 192)
    v61rows = read_frozen_csv(V61_MANIFEST, 72)
    v3rows = v3.read_plan()
    v4rows = v4.read_plan()
    sources = base.read_manifest()

    exclusions = (
        {r["case_id"] for r in v61rows}
        | {r["case_id"] for r in v3rows}
        | {r["case_id"] for r in v4rows}
    )

    planned = []
    snapshots = []
    counts = Counter()

    for old in v2rows:
        source = sources[int(old["xtb_task_id"])]
        case = old["case_id"]
        folder = v2.OUTPUTS / case
        result_path = folder / "result.json"
        result = read_json(result_path)

        need(
            case == source["xtb_case_id"]
            and old["peptide_id"] == source["peptide_id"]
            and result.get("case_id") == case
            and result.get("peptide_id") == source["peptide_id"]
            and result.get("manifest_sha256")
                == base.EXPECTED_MANIFEST_SHA256
            and result.get("recovery_manifest_sha256")
                == base.sha(v2.MANIFEST),
            f"Previous-run provenance mismatch: {case}"
        )

        if result["status"] == SUCCESS:
            counts["V2_SUCCESS_EXCLUDED"] += 1
            continue

        strategy = classification(result, folder, case)
        counts[strategy] += 1

        if strategy == "V6_1_EXCLUDED":
            continue

        need(case not in exclusions, f"Overlapping recovery: {case}")
        _, elements = base.verify_case(source)

        origin, previous_xyz, xyz, frames = v2.last_geometry(
            source, folder
        )
        need(
            origin == "orca.xyz" and frames >= 1,
            f"Unexpected restart source: {case}"
        )

        target = INPUTS / f"{case}.xyz"
        payload = xyz.encode("utf-8")

        planned.append({
            "recovery_id": len(planned),
            "xtb_task_id": old["xtb_task_id"],
            "case_id": case,
            "peptide_id": source["peptide_id"],
            "cohort": source["cohort"],
            "strategy": strategy,
            "charge": source["charge"],
            "multiplicity": source["multiplicity"],
            "atom_count": len(elements),
            "source_sha256": source["xyz_sha256"],
            "prior_result": str(result_path.relative_to(ROOT)),
            "prior_result_sha256": base.sha(result_path),
            "restart_source": str(previous_xyz.relative_to(ROOT)),
            "restart_source_sha256": base.sha(previous_xyz),
            "restart_xyz": str(target.relative_to(ROOT)),
            "restart_sha256": v1.sha(payload),
            "v2_manifest_sha256": base.sha(v2.MANIFEST),
            "v61_manifest_sha256": base.sha(V61_MANIFEST),
            "v3_manifest_sha256": base.sha(v3.MANIFEST),
            "v4_manifest_sha256": base.sha(v4.MANIFEST),
            "runner_sha256": base.sha(Path(__file__)),
        })
        snapshots.append((target, payload))

    need(
        counts == {
            "V2_SUCCESS_EXCLUDED": 72,
            "V6_1_EXCLUDED": 71,
            SCF: 45,
            MPI: 2,
            GEO: 2,
        },
        f"Unexpected cohort counts: {dict(counts)}"
    )
    need(
        len(planned) == len({r["case_id"] for r in planned}) == 49,
        "Expected 49 distinct cases"
    )

    INPUTS.mkdir(parents=True, exist_ok=True)

    for target, payload in snapshots:
        if target.exists():
            need(target.read_bytes() == payload,
                 f"Existing snapshot changed: {target}")
        else:
            with target.open("xb") as f:
                f.write(payload)

    MANIFEST.parent.mkdir(parents=True, exist_ok=True)

    with MANIFEST.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f, fieldnames=FIELDS, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(planned)

    MANIFEST.with_suffix(".sha256").write_text(
        f"{base.sha(MANIFEST)}  {MANIFEST.name}\n"
    )

    print("V6_2_PLAN_PASS 49/49")
    print("STRATEGIES:", {k: counts[k] for k in (SCF, MPI, GEO)})
    print("ARRAY=0-48; NO_QM_EXECUTED")


def read_plan():
    rows = read_frozen_csv(MANIFEST, 49)

    need(
        all(int(r["recovery_id"]) == i
            for i, r in enumerate(rows)),
        "Invalid recovery task ordering"
    )
    need(
        Counter(r["strategy"] for r in rows)
        == {SCF: 45, MPI: 2, GEO: 2},
        "Unexpected v6.2 strategies"
    )
    need(
        len({r["case_id"] for r in rows}) == 49,
        "Duplicate case in v6.2"
    )
    return rows


def verify_row(row, sources):
    case = row["case_id"]
    source = sources[int(row["xtb_task_id"])]
    _, elements = base.verify_case(source)

    need(
        source["xtb_case_id"] == case
        and source["peptide_id"] == row["peptide_id"]
        and source["xyz_sha256"] == row["source_sha256"]
        and int(source["charge"]) == int(row["charge"])
        and int(source["multiplicity"]) == int(row["multiplicity"])
        and int(row["atom_count"]) == len(elements),
        f"Input metadata mismatch: {case}"
    )

    xyz = ROOT / row["restart_xyz"]
    original = ROOT / row["restart_source"]
    prior = ROOT / row["prior_result"]

    need(
        xyz.is_file()
        and base.sha(xyz) == row["restart_sha256"]
        and base.read_xyz(xyz) == elements
        and original.is_file()
        and base.sha(original) == row["restart_source_sha256"]
        and prior.is_file()
        and base.sha(prior) == row["prior_result_sha256"],
        f"Restart SHA/atom order mismatch: {case}"
    )

    need(
        row["v2_manifest_sha256"] == base.sha(v2.MANIFEST)
        and row["v61_manifest_sha256"] == base.sha(V61_MANIFEST)
        and row["v3_manifest_sha256"] == base.sha(v3.MANIFEST)
        and row["v4_manifest_sha256"] == base.sha(v4.MANIFEST)
        and row["runner_sha256"] == base.sha(Path(__file__)),
        f"Frozen provenance changed: {case}"
    )

    old = read_json(prior)
    need(
        old.get("status") == FAIL
        and old.get("case_id") == case,
        f"Previous result changed: {case}"
    )
    return xyz, elements


def make_input(row, temperature, optimize=False, cartesian=False,
               difficult_scf=False):
    ranks = int(os.environ.get("SLURM_NTASKS", "0"))
    need(ranks == 8, "Expected eight MPI ranks")

    keywords = "! Native-GFN2-xTB ALPB(Water)"
    if optimize:
        keywords += " TightOpt"
    if difficult_scf:
        keywords += " VerySlowConv"

    lines = [
        keywords,
        "%maxcore 10000",
        "%pal",
        f"  nprocs {ranks}",
        "end",
        "%scf",
        f"  SmearTemp {temperature}",
    ]

    if difficult_scf:
        lines += [
            "  UseXTBMixer false",
            "  MaxIter 500",
        ]

    lines += ["end"]

    if optimize:
        lines += ["%geom"]
        if cartesian:
            lines += ["  CoordSys Cartesian"]
        lines += ["  MaxIter 1800", "end"]

    lines += [
        f'* xyzfile {int(row["charge"])} '
        f'{int(row["multiplicity"])} input.xyz',
        ""
    ]

    return "\n".join(lines)


def run(row):
    source, elements = verify_row(row, base.read_manifest())

    need(
        prod.ORCA.is_file() and os.access(prod.ORCA, os.X_OK),
        "ORCA executable unavailable"
    )

    budget = int(os.environ.get("ORCA_TIMEOUT_SECONDS", "82800"))
    need(60 <= budget <= 82800, "Invalid time budget")

    out = OUTPUTS / row["case_id"]
    out.parent.mkdir(parents=True, exist_ok=True)
    need(not out.exists(), f"Refusing overwrite: {out}")
    out.mkdir(exist_ok=False)

    shutil.copyfile(source, out / "input.xyz")
    need(
        base.sha(out / "input.xyz") == row["restart_sha256"],
        "Copied input SHA mismatch"
    )

    strategy = row["strategy"]

    if strategy == SCF:
        stages = [
            ("warm_1500K", 1500, False, False, True),
            ("warm_700K", 700, False, False, True),
            ("final_300K", 300, True, False, True),
        ]
    elif strategy == MPI:
        stages = [("final_300K", 300, True, False, False)]
    elif strategy == GEO:
        stages = [("final_cartesian_300K", 300, True, True, False)]
    else:
        raise RuntimeError(f"Unknown strategy: {strategy}")

    record = dict(row)
    record.update({
        "status": "STARTED",
        "method": prod.MODEL,
        "recovery_manifest_sha256": base.sha(MANIFEST),
        "manifest_sha256": base.EXPECTED_MANIFEST_SHA256,
        "runner_sha256": base.sha(Path(__file__)),
        "orca_binary": str(prod.ORCA),
        "mpi_ranks": 8,
        "timeout_seconds": budget,
        "slurm_job_id": os.environ.get("SLURM_JOB_ID", ""),
        "slurm_array_task_id": os.environ.get(
            "SLURM_ARRAY_TASK_ID", ""
        ),
        "chemistry_release": "NO",
        "conformer_selection": "NONE",
        "started_epoch": time.time(),
        "stages": [],
    })
    base.write_json_atomic(out / "result.json", record)

    deadline = time.monotonic() + budget
    previous_wave = None
    failure = None

    env = os.environ.copy()
    env.update({
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "PYTHONDONTWRITEBYTECODE": "1",
    })

    try:
        for name, temp, opt, cart, difficult in stages:
            folder = out / name
            folder.mkdir(exist_ok=False)

            shutil.copyfile(source, folder / "input.xyz")
            need(
                base.sha(folder / "input.xyz") == row["restart_sha256"],
                f"Stage input changed: {name}"
            )

            if previous_wave is not None:
                need(
                    previous_wave.is_file()
                    and previous_wave.stat().st_size > 0,
                    "Previous electronic restart missing"
                )
                shutil.copyfile(
                    previous_wave,
                    folder / "orca.xtbw"
                )

            inp = folder / "orca.inp"
            inp.write_text(
                make_input(row, temp, opt, cart, difficult),
                encoding="utf-8"
            )

            stage = {
                "name": name,
                "temperature_K": temp,
                "geometry_optimization": opt,
                "cartesian": cart,
                "input_sha256": base.sha(inp),
                "restart_xtbw_input_sha256": (
                    base.sha(folder / "orca.xtbw")
                    if previous_wave is not None else None
                ),
                "started_epoch": time.time(),
                "status": "STARTED",
            }
            record["stages"].append(stage)
            base.write_json_atomic(out / "result.json", record)

            remaining = deadline - time.monotonic()
            need(remaining > 60, "Total walltime budget exhausted")

            print(
                "STAGE_START", row["case_id"], row["peptide_id"],
                name, f"T={temp}K", flush=True
            )

            try:
                with (folder / "orca.out").open("xb") as stdout, \
                     (folder / "orca.err").open("xb") as stderr:
                    completed = subprocess.run(
                        [str(prod.ORCA), "orca.inp"],
                        cwd=folder,
                        env=env,
                        stdout=stdout,
                        stderr=stderr,
                        check=False,
                        timeout=remaining,
                    )

                stage["exit_code"] = completed.returncode
                need(
                    completed.returncode == 0,
                    f"{name}: ORCA exit code {completed.returncode}"
                )

                log = (folder / "orca.out").read_text(
                    errors="replace"
                )
                need(
                    "ORCA TERMINATED NORMALLY" in log
                    and "ORCA finished by error termination" not in log
                    and "SCF NOT CONVERGED" not in log,
                    f"{name}: ORCA electronic convergence not confirmed"
                )

                if opt:
                    need(
                        re.search(
                            r"OPTIMIZATION HAS CONVERGED", log, re.I
                        ) is not None
                        and "Geometry optimization failed" not in log,
                        f"{name}: TightOpt convergence missing"
                    )

                    optimized = folder / "orca.xyz"
                    need(
                        optimized.is_file()
                        and base.read_xyz(optimized) == elements,
                        f"{name}: optimized XYZ invalid"
                    )
                    shutil.copyfile(optimized, out / "orca.xyz")
                    record["optimized_xyz_sha256"] = base.sha(
                        out / "orca.xyz"
                    )
                    record["optimized_xyz_stage"] = name
                else:
                    wave = folder / "orca.xtbw"
                    need(
                        wave.is_file() and wave.stat().st_size > 0,
                        f"{name}: native xTB restart file missing"
                    )
                    stage["xtbw_output_sha256"] = base.sha(wave)
                    previous_wave = wave

                stage["status"] = "COMPLETED"

            finally:
                stage["finished_epoch"] = time.time()

                for filename, key in (
                    ("orca.out", "stdout_sha256"),
                    ("orca.err", "stderr_sha256"),
                ):
                    path = folder / filename
                    if path.is_file():
                        stage[key] = base.sha(path)

                base.write_json_atomic(
                    out / "result.json", record
                )

            print(
                "STAGE_COMPLETED", row["case_id"], name,
                flush=True
            )

        record["status"] = SUCCESS
        (out / SUCCESS).touch(exist_ok=False)

    except (
        OSError, ValueError, RuntimeError,
        subprocess.TimeoutExpired
    ) as exc:
        failure = f"{type(exc).__name__}: {exc}"
        record["status"] = FAIL
        record["failure_reason"] = failure

        if record["stages"]:
            if record["stages"][-1]["status"] == "STARTED":
                record["stages"][-1]["status"] = "FAILED"

        (out / "FAILED_REASON.txt").write_text(
            failure + "\n"
        )

    finally:
        record["finished_epoch"] = time.time()
        record["elapsed_seconds"] = round(
            record["finished_epoch"] - record["started_epoch"], 2
        )
        base.write_json_atomic(out / "result.json", record)

    print(
        record["status"], row["case_id"],
        row["peptide_id"], failure or "",
        flush=True
    )
    return 0 if record["status"] == SUCCESS else 2


def collect(rows):
    totals = Counter()
    groups = {}

    for row in rows:
        result = read_json(
            OUTPUTS / row["case_id"] / "result.json"
        )
        status = result.get("status", "NOT_RUN")

        if result:
            need(
                result.get("recovery_manifest_sha256")
                    == base.sha(MANIFEST),
                f"Result provenance mismatch: {row['case_id']}"
            )

        totals[status] += 1
        groups.setdefault(row["strategy"], Counter())[status] += 1

    print("===== FULL-MSA ORCA RECOVERY V6.2 =====")
    print("TOTAL:", len(rows))
    print("OVERALL:", dict(sorted(totals.items())))

    for strategy, entries in sorted(groups.items()):
        print(strategy, dict(sorted(entries.items())))

    print("NO_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    modes = p.add_mutually_exclusive_group(required=True)
    modes.add_argument("--plan", action="store_true")
    modes.add_argument("--preflight", action="store_true")
    modes.add_argument("--collect", action="store_true")
    modes.add_argument("--task-id", type=int)
    args = p.parse_args()

    if args.plan:
        plan()
        return 0

    rows = read_plan()

    if args.preflight:
        sources = base.read_manifest()
        for row in rows:
            verify_row(row, sources)
        print("V6_2_PREFLIGHT_PASS 49/49; NO_QM_EXECUTED")
    elif args.collect:
        collect(rows)
    else:
        need(
            args.task_id is not None
            and 0 <= args.task_id < 49,
            "Task ID must be 0..48"
        )
        return run(rows[args.task_id])

    return 0


if __name__ == "__main__":
    sys.exit(main())
