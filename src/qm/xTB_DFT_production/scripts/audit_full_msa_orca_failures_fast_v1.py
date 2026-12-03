#!/usr/bin/env python3
"""Fast, read-only diagnosis of the 87 Full-MSA ORCA failures."""

import csv
import json
import re
import subprocess
from collections import Counter
from pathlib import Path

import run_full_msa_xtb_gfn2_v1 as base
import run_full_msa_orca_native_gfn2_v1 as prod
import plan_run_full_msa_orca_recovery_v1 as v1

ROOT = base.ROOT
DEST = ROOT / "artifacts/qm_full_msa"
SUCCESS = prod.SUCCESS
FAIL = prod.FAIL

PATTERNS = {
    "SCF": r"SCF NOT CONVERGED|SCF.{0,60}FAILED|SCF CONVERGENCE FAILURE",
    "GEOMETRY": r"OPTIMIZATION DID NOT CONVERGE|MAXIMUM NUMBER OF OPTIMIZATION|GEOMETRY.{0,60}FAILED",
    "MPI_CRASH": r"SIGSEGV|SEGMENTATION FAULT|MPI_ABORT|SIGNAL 11|PMIX ERROR",
    "MEMORY": r"OUT OF MEMORY|OOM.KILL|BAD_ALLOC|CANNOT ALLOCATE MEMORY",
    "NUMERICAL": r"FLOATING POINT EXCEPTION|DIAGONALIZATION FAILED|\bNAN\b",
    "FILESYSTEM": r"NO SPACE LEFT|DISK QUOTA|I/O ERROR",
    "ORCA_ERROR": r"ERROR TERMINATION|FATAL ERROR|ORCA ABORT|ERROR IN MODULE",
}
PATTERNS = {
    k: re.compile(v, re.IGNORECASE)
    for k, v in PATTERNS.items()
}


def read(path):
    return json.loads(path.read_text()) if path.is_file() else {}


def tail(path, n):
    if not path.is_file():
        return ""
    result = subprocess.run(
        ["tail", "-n", str(n), str(path)],
        capture_output=True,
        text=True,
        errors="replace",
        check=True,
        timeout=60,
    )
    return result.stdout


def classify(reason, text):
    for name in (
        "MEMORY", "FILESYSTEM", "MPI_CRASH",
        "SCF", "NUMERICAL", "GEOMETRY", "ORCA_ERROR"
    ):
        if PATTERNS[name].search(text):
            return name

    if "Geometry not converged" in reason or \
       "geometry optimization not confirmed" in reason:
        return "GEOMETRY_UNCONFIRMED"

    return "UNKNOWN_REQUIRES_LOG_REVIEW"


def main():
    rows = base.read_manifest()
    v1rows = v1.read_plan()
    lookup = {r["case_id"]: r for r in v1rows}

    findings = []
    details = []

    for i, source in enumerate(rows):
        case = source["xtb_case_id"]

        original = read(prod.RESULTS / case / "result.json")
        previous = read(v1.OUTPUTS / case / "result.json")

        if original.get("status") == SUCCESS or \
           previous.get("status") == SUCCESS:
            continue

        if previous.get("status") == FAIL:
            stage = "RECOVERY_V1"
            folder = v1.OUTPUTS / case
            record = previous
            rid = int(lookup[case]["recovery_id"])
            prefix = f"fullmsa_orca_rec_v1_21787983_{rid}"

        elif original.get("status") == FAIL and \
             "TimeoutExpired" not in original.get("failure_reason", ""):
            stage = "ORIGINAL"
            folder = prod.RESULTS / case
            record = original
            prefix = f"fullmsa_orca_gfn2_21739840_{i}"

        else:
            continue

        assert record["case_id"] == case
        assert record["peptide_id"] == source["peptide_id"]

        logdir = ROOT / "logs/qm/production"

        logs = {
            "ORCA_OUT": tail(folder / "orca.out", 1000),
            "ORCA_ERR": tail(folder / "orca.err", 150),
            "SLURM_ERR": tail(logdir / f"{prefix}.err", 150),
            "SLURM_OUT": tail(logdir / f"{prefix}.out", 150),
        }

        combined = "\n".join(logs.values())
        reason = record.get("failure_reason", "UNKNOWN")
        category = classify(reason, combined)

        matched = []
        for name, pattern in PATTERNS.items():
            for line in combined.splitlines():
                if pattern.search(line):
                    matched.append(f"[{name}] {line[:250]}")

        finding = {
            "task_id": i,
            "case_id": case,
            "peptide_id": source["peptide_id"],
            "stage": stage,
            "atom_count": source["atom_count"],
            "charge": source["charge"],
            "category": category,
            "exit_code": record.get("exit_code", ""),
            "failure_reason": reason,
            "orca_out_size_mb": round(
                (folder / "orca.out").stat().st_size / 1e6, 2
            ) if (folder / "orca.out").is_file() else -1,
            "orca_xyz_exists": (folder / "orca.xyz").is_file(),
            "orca_trj_exists": (folder / "orca_trj.xyz").is_file(),
        }

        findings.append(finding)
        details.append(
            f"\n{'=' * 75}\n"
            f"TASK {i} | {source['peptide_id']} | {stage}\n"
            f"CATEGORY: {category}\n"
            f"REASON: {reason}\n"
            f"EXIT: {record.get('exit_code', 'UNKNOWN')}\n"
            f"\nMATCHED ERRORS:\n" +
            "\n".join(matched[-20:]) +
            "\n\nORCA OUTPUT TAIL:\n" +
            "\n".join(logs["ORCA_OUT"].splitlines()[-35:]) +
            "\n\nORCA STDERR:\n" +
            "\n".join(logs["ORCA_ERR"].splitlines()[-25:]) +
            "\n\nSLURM STDERR:\n" +
            "\n".join(logs["SLURM_ERR"].splitlines()[-20:])
        )

        if len(findings) % 10 == 0:
            print(
                f"AUDITED {len(findings)}/87",
                flush=True
            )

    if len(findings) != 87:
        raise RuntimeError(
            f"Expected 87 failures, found {len(findings)}"
        )

    DEST.mkdir(parents=True, exist_ok=True)

    csv_path = DEST / "full_msa_orca_failure_audit_fast_v1.csv"
    txt_path = DEST / "full_msa_orca_failure_audit_fast_v1.txt"

    with csv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(findings[0])
        )
        writer.writeheader()
        writer.writerows(findings)

    txt_path.write_text("\n".join(details) + "\n")

    print("\n===== FULL-MSA FAST ERROR AUDIT =====")
    print("TOTAL:", len(findings))

    for name, count in Counter(
        f["category"] for f in findings
    ).most_common():
        print(f"{name:40s} {count}")

    print("\n===== ALL FAILED CASES =====")
    for f in findings:
        print(
            f"{f['task_id']:4d} "
            f"{f['peptide_id']:20s} "
            f"{f['category']:35s} "
            f"{f['stage']}"
        )

    print("\nCSV:", csv_path)
    print("DETAILS:", txt_path)
    print("READ_ONLY_QM; NO_CHEMISTRY_RELEASE")


if __name__ == "__main__":
    main()
