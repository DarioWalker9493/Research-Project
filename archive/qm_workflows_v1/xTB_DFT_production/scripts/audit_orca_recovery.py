#!/usr/bin/env python3
"""Read-only per-peptide audit of an ORCA native-GFN2-xTB SLURM recovery array.

Only writes reports under artifacts/qm_xtb_recovery_20261009/.
Never edits, deletes, or moves source structures, trajectories, or retries.

Run from the IBU project root:
    python src/qm/xTB_DFT_production/scripts/audit_orca_recovery.py --job-id 19516671
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path

MANIFEST_REL = Path("artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv")
ORIGINAL_REL = Path("data/qm/msa_free/xtb_orca_native/crash_recovery")


def load_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    required = {"recovery_id", "group", "source_task_id", "peptide_id", "charge", "natoms"}
    if not rows or required - set(rows[0]):
        raise ValueError(f"Missing required manifest columns: {sorted(required - set(rows[0]) if rows else required)}")
    ids = [int(r["recovery_id"]) for r in rows]
    peptide_ids = [r["peptide_id"] for r in rows]
    if len(ids) != len(set(ids)) or len(peptide_ids) != len(set(peptide_ids)):
        raise ValueError("Duplicate recovery_id or peptide_id in input manifest")
    if any(not re.fullmatch(r"[a-zA-Z0-9_-]+", p) for p in peptide_ids):
        raise ValueError("Unsafe peptide ID in manifest")
    return sorted(rows, key=lambda row: int(row["recovery_id"]))


def load_sacct(job_id: str, sacct_file: Path | None) -> dict[int, dict[str, str]]:
    if sacct_file is None:
        command = ["sacct", "-j", job_id, "-X", "--format=JobID,State,Elapsed,ExitCode", "--parsable2", "--noheader"]
        raw = subprocess.run(command, check=True, text=True, capture_output=True).stdout
    else:
        raw = sacct_file.read_text(encoding="utf-8")
    matches: dict[int, dict[str, str]] = {}
    for line in raw.splitlines():
        columns = line.split("|")
        if len(columns) < 4:
            continue
        m = re.fullmatch(re.escape(job_id) + r"_(\d+)", columns[0])
        if not m:
            continue
        idx = int(m.group(1))
        if idx in matches:
            raise ValueError(f"Duplicate sacct task: {idx}")
        matches[idx] = {"slurm_state": columns[1].strip(),
                        "elapsed": columns[2].strip(),
                        "exit_code": columns[3].strip()}
    return matches


def audit(root: Path, job_id: str, sacct_file: Path | None, outdir: Path) -> dict:
    manifest = load_manifest(root / MANIFEST_REL)
    accounting = load_sacct(job_id, sacct_file)
    expected = {int(r["recovery_id"]) for r in manifest}
    unknown = set(accounting) - expected
    missing = expected - set(accounting)
    if unknown or missing:
        raise RuntimeError(f"sacct/manifest mismatch: unexpected task IDs={sorted(unknown)[:20]}, missing={sorted(missing)[:20]}")

    base = root / ORIGINAL_REL
    reports: list[dict] = []
    for row in manifest:
        rid = int(row["recovery_id"])
        folder = base / row["peptide_id"]
        trajectory = folder / "orca_trj.xyz"
        ok = (folder / "_ORCA_XTB_COMPLETE").is_file()
        failed = (folder / "_ORCA_XTB_FAILED").is_file()
        state = accounting[rid]["slurm_state"]
        size = trajectory.stat().st_size if trajectory.is_file() else 0
        anomalies = []
        if state == "COMPLETED" and not ok:
            anomalies.append("completed_without_success_marker")
        if state != "COMPLETED" and ok:
            anomalies.append("noncompleted_with_success_marker")
        if ok and failed:
            anomalies.append("both_success_and_failed_markers")
        if ok and size == 0:
            anomalies.append("success_without_trajectory")
        if not folder.is_dir():
            anomalies.append("missing_output_directory")
        reports.append({
            **row,
            "slurm_state": state,
            "elapsed": accounting[rid]["elapsed"],
            "exit_code": accounting[rid]["exit_code"],
            "directory_exists": int(folder.is_dir()),
            "complete_marker": int(ok),
            "failed_marker": int(failed),
            "trajectory_exists_nonempty": int(size > 0),
            "trajectory_size_bytes": size,
            "original_orca_xyz_exists": int((folder / "orca.xyz").is_file()),
            "original_input_exists": int((folder / "input.xyz").is_file()),
            "anomalies": ";".join(anomalies),
        })

    unexpected_folders = sorted(p.name for p in base.iterdir() if p.is_dir() and p.name not in {r["peptide_id"] for r in manifest}) if base.is_dir() else []
    outdir.mkdir(parents=True, exist_ok=True)
    csv_path = outdir / f"recovery_audit_{job_id}.csv"
    json_path = outdir / f"recovery_audit_{job_id}_summary.json"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(reports[0]))
        writer.writeheader()
        writer.writerows(reports)
    summary = {
        "job_id": job_id,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "original_manifest": str(root / MANIFEST_REL),
        "original_output_root": str(base),
        "records": len(reports),
        "states": dict(sorted(collections.Counter(r["slurm_state"] for r in reports).items())),
        "success_markers": sum(r["complete_marker"] for r in reports),
        "failure_markers": sum(r["failed_marker"] for r in reports),
        "nonempty_trajectories": sum(r["trajectory_exists_nonempty"] for r in reports),
        "per_state_nonempty_trajectory": {
            state: sum(r["trajectory_exists_nonempty"] for r in reports if r["slurm_state"] == state)
            for state in sorted({r["slurm_state"] for r in reports})
        },
        "missing_trajectory_ids": [r["recovery_id"] for r in reports if not r["trajectory_exists_nonempty"]],
        "anomalies": [{"recovery_id": r["recovery_id"], "peptide_id": r["peptide_id"], "problems": r["anomalies"]}
                      for r in reports if r["anomalies"]],
        "unexpected_output_folders": unexpected_folders,
        "xyz_frame_validation_performed": False,
        "notes": "Read-only audit: a nonempty trajectory does not imply valid, complete, or converged coordinates.",
    }
    json_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)
    print(f"Wrote: {csv_path}\nSummary: {json_path}", flush=True)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--job-id", default="19516671", help="Original SLURM array job ID")
    parser.add_argument("--project", type=Path, default=Path.cwd(), help="Repository root (default: cwd)")
    parser.add_argument("--sacct-file", type=Path, default=None, help="Optional previously saved sacct --parsable2 output")
    parser.add_argument("--output-dir", type=Path, default=None, help="Optional report directory")
    args = parser.parse_args()
    root = args.project.resolve()
    outdir = args.output_dir if args.output_dir is not None else root / "artifacts/qm_xtb_recovery_20261009"
    audit(root, args.job_id, args.sacct_file, outdir)


if __name__ == "__main__":
    main()
