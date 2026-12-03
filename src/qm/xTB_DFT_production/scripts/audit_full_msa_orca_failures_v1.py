#!/usr/bin/env python3
"""Read-only error audit for Full-MSA ORCA production and recovery v1."""

import csv
import json
import re
from collections import Counter, defaultdict, deque
from pathlib import Path

import run_full_msa_xtb_gfn2_v1 as base
import run_full_msa_orca_native_gfn2_v1 as prod
import plan_run_full_msa_orca_recovery_v1 as v1

ROOT = base.ROOT
OUT = ROOT / "artifacts/qm_full_msa"
CSV = OUT / "full_msa_orca_failure_audit_v1.csv"
REPORT = OUT / "full_msa_orca_failure_audit_v1.txt"

PATTERNS = {
    "SCF": r"SCF.{0,80}(NOT CONVERGED|FAILED TO CONVERGE|CONVERGENCE FAILURE)",
    "GEOMETRY": r"(OPTIMIZATION|GEOMETRY).{0,80}(NOT CONVERGED|FAILED|MAXIMUM)",
    "MEMORY": r"OUT OF MEMORY|OOM[-_ ]KILL|BAD_ALLOC|MALLOC\(|NOT ENOUGH MEMORY",
    "MPI_SIGNAL": r"SEGMENTATION FAULT|SIGSEGV|SIGNAL 11|MPI_ABORT|PMIX|ORTED",
    "NUMERICAL": r"\bNAN\b|FLOATING POINT EXCEPTION|DIAGONALIZATION FAILED|SINGULAR MATRIX",
    "FILESYSTEM": r"NO SPACE LEFT|DISK QUOTA|PERMISSION DENIED|I/O ERROR",
    "ORCA_ERROR": r"ERROR TERMINATION|FATAL ERROR|ORCA ABORT|ERROR IN MODULE",
}
PATTERNS = {
    name: re.compile(pattern, re.I)
    for name, pattern in PATTERNS.items()
}


def read_json(path):
    return json.loads(path.read_text()) if path.is_file() else {}


def scan(path):
    tail = deque(maxlen=16)
    hits = defaultdict(lambda: deque(maxlen=6))
    n = 0

    if path.is_file():
        with path.open(errors="replace") as handle:
            for n, raw in enumerate(handle, 1):
                line = " ".join(raw.strip().split())[:300]
                if not line:
                    continue
                tail.append(line)
                for label, pattern in PATTERNS.items():
                    if pattern.search(line):
                        hits[label].append(f"L{n}: {line}")

    return {
        "path": str(path.relative_to(ROOT)),
        "bytes": path.stat().st_size if path.is_file() else -1,
        "lines": n,
        "tail": list(tail),
        "hits": {k: list(v) for k, v in hits.items()},
    }


def classify(reason, signals):
    for tag in (
        "MEMORY",
        "MPI_SIGNAL",
        "FILESYSTEM",
        "SCF",
        "NUMERICAL",
        "GEOMETRY",
    ):
        if tag in signals:
            return tag + "_SIGNAL"

    if (
        "Geometry not converged" in reason
        or "geometry optimization not confirmed" in reason
    ):
        return "GEOMETRY_UNCONFIRMED"

    if "ORCA_ERROR" in signals:
        return "UNSPECIFIED_ORCA_ERROR"

    return "MISSING_TERMINATION_UNCLASSIFIED"


def main():
    rows = base.read_manifest()
    assert len(rows) == 1225

    v1rows = v1.read_plan()
    by_case = {r["case_id"]: r for r in v1rows}
    assert len(by_case) == len(v1rows) == 896

    failures = []

    for task_id, row in enumerate(rows):
        case = row["xtb_case_id"]

        a = read_json(prod.RESULTS / case / "result.json")
        b = read_json(v1.OUTPUTS / case / "result.json")

        if (
            a.get("status") == prod.SUCCESS
            or b.get("status") == prod.SUCCESS
        ):
            continue

        if b.get("status") == prod.FAIL:
            stage = "RECOVERY_V1"
            folder = v1.OUTPUTS / case
            record = b
            array_id = int(by_case[case]["recovery_id"])
            logprefix = (
                f"fullmsa_orca_rec_v1_21787983_{array_id}"
            )

        elif (
            a.get("status") == prod.FAIL
            and "TimeoutExpired" not in a.get("failure_reason", "")
        ):
            stage = "ORIGINAL"
            folder = prod.RESULTS / case
            record = a
            array_id = task_id
            logprefix = f"fullmsa_orca_gfn2_21739840_{task_id}"

        else:
            continue

        assert record["case_id"] == case
        assert record["peptide_id"] == row["peptide_id"]

        logdir = ROOT / "logs/qm/production"

        paths = {
            "ORCA_OUT": folder / "orca.out",
            "ORCA_ERR": folder / "orca.err",
            "SLURM_OUT": logdir / f"{logprefix}.out",
            "SLURM_ERR": logdir / f"{logprefix}.err",
        }

        logs = {name: scan(p) for name, p in paths.items()}

        evidence = defaultdict(list)
        for name, log in logs.items():
            for tag, matches in log["hits"].items():
                evidence[tag].extend(
                    f"{name}: {line}" for line in matches
                )

        reason = record.get(
            "failure_reason", "NO_REASON_RECORDED"
        )

        def filesize(name):
            p = folder / name
            return p.stat().st_size if p.is_file() else -1

        failures.append({
            "task_id": task_id,
            "case_id": case,
            "peptide_id": row["peptide_id"],
            "cohort": row["cohort"],
            "atom_count": row["atom_count"],
            "stage": stage,
            "array_id": array_id,
            "exit_code": record.get("exit_code", ""),
            "failure_reason": reason,
            "category": classify(reason, evidence),
            "signals": "|".join(sorted(evidence)),
            "orca_out_bytes": logs["ORCA_OUT"]["bytes"],
            "orca_xyz_bytes": filesize("orca.xyz"),
            "orca_trj_bytes": filesize("orca_trj.xyz"),
            "folder": str(folder.relative_to(ROOT)),
            "logs": logs,
            "evidence": dict(evidence),
        })

    assert len(failures) == 87, (
        f"Expected 87 failures, found {len(failures)}"
    )
    assert Counter(f["stage"] for f in failures) == {
        "ORIGINAL": 8,
        "RECOVERY_V1": 79,
    }

    OUT.mkdir(parents=True, exist_ok=True)

    columns = [
        k for k in failures[0]
        if k not in ("logs", "evidence")
    ]

    with CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(
            {k: f[k] for k in columns}
            for f in failures
        )

    with REPORT.open("w", encoding="utf-8") as handle:
        for f in failures:
            print("=" * 80, file=handle)
            print(
                f"TASK {f['task_id']} | {f['peptide_id']} | "
                f"{f['stage']} | {f['category']}",
                file=handle,
            )
            print(
                f"ATOMS={f['atom_count']} "
                f"EXIT={f['exit_code']} "
                f"REASON={f['failure_reason']}",
                file=handle,
            )
            print(
                f"ORCA_XYZ_BYTES={f['orca_xyz_bytes']} "
                f"ORCA_TRAJECTORY_BYTES={f['orca_trj_bytes']}",
                file=handle,
            )

            for tag, lines in f["evidence"].items():
                print(f"\nSIGNAL {tag}:", file=handle)
                for line in lines[-8:]:
                    print("  " + line, file=handle)

            for name, log in f["logs"].items():
                print(
                    f"\n{name} ({log['bytes']} bytes):",
                    file=handle,
                )
                for line in log["tail"]:
                    print("  " + line, file=handle)

            print(file=handle)

    counts = Counter(f["category"] for f in failures)

    print("===== FULL-MSA ORCA ERROR AUDIT =====")
    print("TOTAL:", len(failures))
    print("ORIGINAL:", 8)
    print("RECOVERY_V1:", 79)

    print("\n===== PRELIMINARY ERROR CLASSIFICATION =====")
    for category, count in counts.most_common():
        print(f"{category:45s} {count:4d}")

    print("\n===== EXAMPLES BY CATEGORY =====")
    seen = Counter()

    for f in failures:
        category = f["category"]
        if seen[category] >= 3:
            continue
        seen[category] += 1

        print(
            f"\nTASK={f['task_id']} "
            f"PEPTIDE={f['peptide_id']} "
            f"CLASS={category}"
        )
        print("REASON:", f["failure_reason"])
        print(
            "ORCA_TAIL:",
            " // ".join(f["logs"]["ORCA_OUT"]["tail"][-5:]),
        )
        print(
            "STDERR:",
            " // ".join(f["logs"]["ORCA_ERR"]["tail"][-4:]),
        )

    print("\nCSV:", CSV)
    print("DETAIL_REPORT:", REPORT)
    print("NO_QM_EXECUTED; NO_CHEMISTRY_RELEASE")


if __name__ == "__main__":
    main()
