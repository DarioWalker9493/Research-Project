#!/usr/bin/env python3
"""Read-only assessment of the last *complete ORCA geometry convergence table*
for each previously extracted TIMEOUT restart structure.

This is a heuristic triage, NOT proof of convergence and NOT a prediction
of remaining runtime. Electronic SCF convergence is not geometry convergence.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
from collections import Counter, deque
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
DEFAULT_MANIFEST = ROOT / "artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv"
DEFAULT_ORIGINAL = ROOT / "data/qm/msa_free/xtb_orca_native/crash_recovery"
DEFAULT_TIMEOUT = ROOT / "data/qm/msa_free/xtb_orca_native/crash_recovery_retries_20261017/timeout"
DEFAULT_ARTIFACTS = ROOT / "artifacts/qm_xtb_recovery_20261009"
METRICS = ("Energy change", "RMS gradient", "MAX gradient", "RMS step", "MAX step")
GEOM_HEADER = re.compile(r"\|\s*Geometry convergence\s*\|", re.I)
CYCLE_RE = re.compile(r"GEOMETRY OPTIMIZATION CYCLE\s+(\d+)", re.I)
METRIC_RE = re.compile(
    r"^\s*(Energy change|RMS gradient|MAX gradient|RMS step|MAX step)\s+"
    r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)\s+"
    r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)\s+"
    r"(YES|NO)\s*$", re.I)


def extract_tables(path: Path):
    recent = deque(maxlen=5)
    cycle = None
    pending = None
    pending_cycle = None
    started_tables = 0
    complete_tables = 0
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            cyc = CYCLE_RE.search(line)
            if cyc:
                cycle = int(cyc.group(1))
            if GEOM_HEADER.search(line):
                started_tables += 1
                pending = {}
                pending_cycle = cycle
                continue
            if pending is None:
                continue
            match = METRIC_RE.match(line)
            if not match:
                continue
            name = next((n for n in METRICS if n.lower() == match.group(1).lower()), None)
            if name is None:
                continue
            value, threshold = (float(x.replace("D", "E").replace("d", "e")) for x in match.group(2, 3))
            if not all(math.isfinite(x) for x in (value, threshold)) or threshold <= 0:
                pending = None
                continue
            pending[name] = (value, threshold, match.group(4).upper())
            if len(pending) == len(METRICS):
                # Ratios are based on the absolute value for signed energy changes.
                ratios = {n: abs(pending[n][0]) / pending[n][1] for n in METRICS}
                recent.append((pending_cycle, dict(pending), ratios))
                complete_tables += 1
                pending = None
    return list(recent), started_tables, complete_tables


def parse_manifest(path: Path):
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if len({row["recovery_id"] for row in rows}) != len(rows):
        raise ValueError("Duplicate recovery_id in manifest")
    if len({row["peptide_id"] for row in rows}) != len(rows):
        raise ValueError("Duplicate peptide_id in manifest")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=0, help="0=all; positive integer=small smoke check")
    parser.add_argument("--job-id", default="19516671")
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--original-root", type=Path, default=DEFAULT_ORIGINAL)
    parser.add_argument("--timeout-root", type=Path, default=DEFAULT_TIMEOUT)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_ARTIFACTS)
    args = parser.parse_args()
    if args.limit < 0:
        parser.error("--limit must be nonnegative")
    manifest = parse_manifest(args.manifest)
    todo = [r for r in manifest if (args.timeout_root / r["peptide_id"] / "restart_from_traj.xyz").is_file()]
    restart_dirs = {p.name for p in args.timeout_root.iterdir() if p.is_dir() and (p / "restart_from_traj.xyz").is_file()}
    if restart_dirs != {r["peptide_id"] for r in todo}:
        raise ValueError("TIMEOUT folders not consistently represented in manifest")
    if args.limit == 0 and args.job_id == "19516671" and len(todo) != 255:
        raise ValueError(f"Expected 255 extracted TIMEOUT geometries, found {len(todo)}")
    if args.limit:
        todo = todo[:args.limit]

    result = []
    counts = Counter()
    for i, row in enumerate(todo, 1):
        outfile = args.original_root / row["peptide_id"] / "orca.out"
        entry = {"recovery_id": row["recovery_id"], "group": row["group"],
                 "peptide_id": row["peptide_id"], "natoms": row["natoms"],
                 "orca_out_exists": outfile.is_file(), "complete_geom_tables": 0,
                 "started_geom_tables": 0, "last_complete_cycle": "", "n_criteria_met": "",
                 "max_normalized_ratio": "", "previous_max_normalized_ratio": "",
                 "max_ratio_trend": "", "category": "NO_OUTPUT"}
        for name in METRICS:
            key = name.lower().replace(" ", "_")
            entry[key] = ""
            entry[key + "_threshold"] = ""
            entry[key + "_ratio"] = ""
            entry[key + "_orca_pass"] = ""
        if outfile.is_file():
            recent, started, n_complete = extract_tables(outfile)
            entry["started_geom_tables"] = started
            entry["complete_geom_tables"] = n_complete
            if recent:
                cycle, values, ratios = recent[-1]
                entry["last_complete_cycle"] = cycle if cycle is not None else ""
                entry["n_criteria_met"] = sum(values[n][2] == "YES" for n in METRICS)
                worst = max(ratios.values())
                entry["max_normalized_ratio"] = round(worst, 5)
                if len(recent) >= 2:
                    prev_max = max(recent[-2][2].values())
                    entry["previous_max_normalized_ratio"] = round(prev_max, 5)
                    entry["max_ratio_trend"] = "improving" if worst < prev_max else "worsening_or_flat"
                entry["category"] = "WITHIN_2X_ALL" if worst <= 2 else "WITHIN_10X_ALL" if worst <= 10 else "OVER_10X_SOME"
                if entry["n_criteria_met"] == 5:
                    entry["category"] = "ALL_FIVE_MET_IN_LAST_TABLE_CHECK_LOG"
                for name in METRICS:
                    key = name.lower().replace(" ", "_")
                    entry[key] = values[name][0]
                    entry[key + "_threshold"] = values[name][1]
                    entry[key + "_ratio"] = round(ratios[name], 5)
                    entry[key + "_orca_pass"] = values[name][2]
            else:
                entry["category"] = "NO_COMPLETE_GEOMETRY_TABLE"
        counts[entry["category"]] += 1
        result.append(entry)
        if i % 25 == 0 or i == len(todo):
            print(f"Read {i}/{len(todo)} TIMEOUT outputs", flush=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    suffix = f"_smoke_{args.limit}" if args.limit else ""
    prefix = f"timeout_convergence_{args.job_id}{suffix}"
    out_csv = args.output_dir / f"{prefix}.csv"
    out_json = args.output_dir / f"{prefix}_summary.json"
    tmp_csv = out_csv.with_suffix(".csv.tmp")
    with tmp_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(result[0].keys()) if result else [])
        writer.writeheader()
        writer.writerows(result)
    os.replace(tmp_csv, out_csv)
    summary = {"job_id": args.job_id, "created_utc": datetime.now(timezone.utc).isoformat(),
               "total_timeout_geometries": len(todo), "category_counts": dict(counts),
               "note": "Last complete ORCA GEOMETRY table, not SCF! Nearness ratios are descriptive, not ETA or convergence confirmation. All TIMEOUT outputs are unvalidated for final geometry.",
               "data_csv": str(out_csv)}
    tmp_json = out_json.with_suffix(".json.tmp")
    tmp_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp_json, out_json)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
