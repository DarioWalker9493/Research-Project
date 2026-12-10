#!/usr/bin/env python3

"""Freeze the combined M/L DFT recovery population."""

import csv
import json
import re
import subprocess

from pathlib import Path

from run_dft_single_point import ROOT, MANIFEST, OUTPUT, sha, need

JOBS = {
    "M": "21923946",
    "L": "21939003",
}

EXPECTED = {
    "M": {
        2740,2828,3140,3554,3662,3944,4047,
        4396,4415,4494,4507,4586,4686,4746,
        5310,5394,5428,5481,5602,5644,6188,
        6277,6298,6320,6364,6495,6526,6566,
        6775,6817,7043,7104,7134,7145,7166,
        7186,7284
    },
    "L": {
        7602,7633,7648,7683,7707,7720,7741,
        7771,7789,7833,8239,8329,8370,8383,
        8406,8447
    },
}

PASS_ANOMALIES = {4611,4649,4663}

DEST = MANIFEST.parent / "dft_ml_recovery_v1.csv"

need(not DEST.exists(), "Recovery manifest already exists")
need(not DEST.with_suffix(".sha256").exists(), "Checksum already exists")

manifest_hash = sha(MANIFEST)

need(
    MANIFEST.with_suffix(".sha256").read_text().split()
    == [manifest_hash, MANIFEST.name],
    "Production manifest checksum mismatch",
)

with MANIFEST.open(newline="") as f:
    rows = {
        int(r["task_id"]): r
        for r in csv.DictReader(f)
    }

records = []

for tier, job in JOBS.items():

    raw = subprocess.check_output([
        "sacct", "-X", "-j", job, "-n", "-P",
        "--format=JobID,JobIDRaw,State"
    ], text=True)

    failures = {}

    for line in raw.splitlines():

        jid, rawid, state = line.strip().split("|")

        match = re.fullmatch(rf"{job}_(\d+)", jid)

        if not match:
            continue

        state = state.split()[0].rstrip("+")

        if state != "COMPLETED":
            failures[int(match.group(1))] = (rawid, state)

    expected_failures = EXPECTED[tier] | (
        PASS_ANOMALIES if tier == "M" else set()
    )

    need(
        set(failures) == expected_failures,
        f"Unexpected failure population: {tier}",
    )

    for task in sorted(EXPECTED[tier]):

        row = rows[task]
        pid = row["peptide_id"]
        rawid, state = failures[task]

        need(row["tier"] == tier, "Tier mismatch")

        parent = OUTPUT / pid
        attempt = parent / f"attempt_{rawid}"

        need(
            not any(parent.glob("*/_DFT_COMPLETE")),
            f"Successful attempt already exists: {pid}",
        )

        previous = attempt / "result.json"

        need(
            sha(attempt / "input.xyz") == row["input_sha256"],
            f"Previous input mismatch: {pid}",
        )

        restart_hash = ""

        if task == 6817:

            logs = list(
                (ROOT / "logs/qm/production").glob(
                    f"*_{job}_{task}.err"
                )
            )

            need(len(logs) == 1, "Ambiguous error log")

            evidence = logs[0]

            need(
                "Output copy mismatch: orca.gbw"
                in evidence.read_text(),
                "Expected GBW copy failure missing",
            )

            error = "GBW_COPY_MISMATCH"
            restart_mode = "ORIGINAL_XTB_GEOMETRY"

        else:

            evidence = previous

            result = json.loads(previous.read_text())

            need(
                result["status"] == "DFT_SP_REVIEW"
                and result["error"] == "INTERNAL_TIMEOUT"
                and (attempt / "_DFT_REVIEW").is_file(),
                f"Unexpected previous result: {pid}",
            )

            for key in (
                "task_id", "peptide_id", "input_sha256",
                "charge", "multiplicity", "method",
                "solvent", "scf", "calculation"
            ):
                need(
                    result[key] == row[key],
                    f"Previous provenance mismatch: {pid} {key}",
                )

            need(
                result["manifest_sha256"] == manifest_hash,
                "Previous manifest mismatch",
            )

            gbw = attempt / "orca.gbw"

            need(gbw.stat().st_size > 0, "Empty GBW")

            restart_hash = sha(gbw)

            need(
                restart_hash
                == result["output_sha256"]["orca.gbw"],
                f"GBW checksum mismatch: {pid}",
            )

            error = "INTERNAL_TIMEOUT"
            restart_mode = "GBW_MOREAD"

        records.append({
            "task_id": task,
            "peptide_id": pid,
            "tier": tier,
            "input_sha256": row["input_sha256"],
            "production_manifest_sha256": manifest_hash,
            "previous_attempt": str(attempt.relative_to(ROOT)),
            "previous_state": state,
            "previous_error": error,
            "previous_evidence": str(evidence.relative_to(ROOT)),
            "previous_evidence_sha256": sha(evidence),
            "restart_mode": restart_mode,
            "restart_gbw_sha256": restart_hash,
            "mpi_ranks": 16,
            "memory_gib": 96,
            "maxcore_mb": 4608,
            "walltime": "16:00:00",
        })

        print("PASS", tier, task, pid, restart_mode)

need(len(records) == 53, "Unexpected recovery count")

need(
    sum(r["restart_mode"] == "GBW_MOREAD" for r in records) == 52,
    "Unexpected restart population",
)

with DEST.open("x", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(records[0])
    )
    writer.writeheader()
    writer.writerows(records)

DEST.with_suffix(".sha256").write_text(
    f"{sha(DEST)}  {DEST.name}\n"
)

print("\n===== RECOVERY MANIFEST =====")
print("M:", 37)
print("L:", 16)
print("GBW_MOREAD:", 52)
print("ORIGINAL_XTB_GEOMETRY:", 1)
print("ML_RECOVERY_MANIFEST_PASS")
