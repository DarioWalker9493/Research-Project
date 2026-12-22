#!/usr/bin/env python3

"""Prepare and validate XL/XXL DFT recovery v1."""

import csv
import json
import re
import subprocess

JOBS = {
    "XL": "21946748",
    "XXL": "21946717",
}

GROUPS = {
    "XL_OOM": {
        8624, 8629, 8692, 8719, 8720,
        8728, 8730, 8740, 8801, 8830,
        8852, 8857, 8878, 8910, 8911,
    },
    "XL_TIMEOUT": {
        8701, 8743, 8796, 8805, 8826,
        8849, 8899, 8907, 8920, 8921,
    },
    "XXL_OOM": {
        8952, 8954, 8957, 8960, 8962,
        8964, 8965, 8966, 8968, 8969,
        8970, 8972, 8977, 8979, 8980,
    },
    "XXL_TIMEOUT": {8967},
}

RESOURCES = {
    "XL_OOM": ("16", "256", "6144", "24:00:00"),
    "XL_TIMEOUT": ("16", "128", "6144", "24:00:00"),
    "XXL_OOM": ("16", "512", "9600", "48:00:00"),
    "XXL_TIMEOUT": ("16", "200", "9600", "48:00:00"),
}

RESOURCE_KEYS = (
    "mpi_ranks",
    "memory_gib",
    "maxcore_mb",
    "walltime",
)

EXPECTED = {
    task: group
    for group, tasks in GROUPS.items()
    for task in tasks
}

MODE = "XL_XXL_RECOVERY_V1"


def validate_record(
    row, retry, root, output, manifest_hash,
    sha, need, verify_gbw=False
):

    task = int(row["task_id"])
    pid = row["peptide_id"]
    group = EXPECTED[task]

    need(
        retry["recovery_group"] == group
        and retry["tier"] == row["tier"]
        and group.startswith(row["tier"] + "_")
        and str(retry["task_id"]) == row["task_id"]
        and retry["peptide_id"] == pid
        and retry["input_sha256"] == row["input_sha256"]
        and retry["production_manifest_sha256"] == manifest_hash,
        f"Recovery provenance mismatch: {pid}",
    )

    need(
        tuple(retry[k] for k in RESOURCE_KEYS)
        == RESOURCES[group],
        f"Resource mismatch: {pid}",
    )

    parent = output / pid
    attempt = root / retry["previous_attempt"]
    evidence = root / retry["previous_evidence"]

    need(
        attempt.parent == parent,
        f"Previous attempt path mismatch: {pid}",
    )

    need(
        not any(parent.glob("*/_DFT_COMPLETE")),
        f"Successful attempt already exists: {pid}",
    )

    need(
        evidence == attempt / "result.json"
        and sha(evidence) == retry["previous_evidence_sha256"],
        f"Previous evidence mismatch: {pid}",
    )

    need(
        sha(attempt / "input.xyz") == row["input_sha256"],
        f"Previous geometry mismatch: {pid}",
    )

    result = json.loads(evidence.read_text())

    need(
        result["status"] == "DFT_SP_REVIEW"
        and (attempt / "_DFT_REVIEW").is_file(),
        f"Previous review status mismatch: {pid}",
    )

    for key in (
        "task_id", "peptide_id", "input_sha256",
        "charge", "multiplicity", "method",
        "solvent", "scf", "calculation",
    ):

        need(
            result[key] == row[key],
            f"Previous provenance mismatch: {pid} {key}",
        )

    need(
        result["manifest_sha256"] == manifest_hash,
        f"Previous manifest mismatch: {pid}",
    )

    if group.endswith("_TIMEOUT"):

        need(
            retry["previous_state"] == "FAILED"
            and result["error"] == "INTERNAL_TIMEOUT"
            and retry["previous_error"] == result["error"]
            and retry["restart_mode"] == "GBW_MOREAD",
            f"Unexpected timeout evidence: {pid}",
        )

        gbw = attempt / "orca.gbw"

        need(
            gbw.is_file() and gbw.stat().st_size > 0,
            f"Restart GBW unavailable: {pid}",
        )

        need(
            retry["restart_gbw_sha256"]
            == result["output_sha256"]["orca.gbw"],
            f"Restart provenance mismatch: {pid}",
        )

        if verify_gbw:

            need(
                sha(gbw) == retry["restart_gbw_sha256"],
                f"Restart checksum mismatch: {pid}",
            )

    else:

        need(
            retry["previous_state"] == "OUT_OF_MEMORY"
            and result["error"] == "Abnormal ORCA termination"
            and retry["previous_error"] == result["error"]
            and retry["restart_mode"] == "ORIGINAL_XTB_GEOMETRY"
            and not retry["restart_gbw_sha256"]
            and not (attempt / "orca.gbw").exists(),
            f"Unexpected OOM evidence: {pid}",
        )


def apply_xl_xxl_recovery(
    row, root, manifest, output, sha, need
):

    recovery = manifest.parent / "dft_xl_xxl_recovery_v1.csv"

    recovery_hash = sha(recovery)

    need(
        recovery.with_suffix(".sha256").read_text().split()
        == [recovery_hash, recovery.name],
        "Recovery manifest checksum mismatch",
    )

    with recovery.open(newline="") as f:
        records = list(csv.DictReader(f))

    need(
        len(records) == 41
        and {int(r["task_id"]) for r in records}
        == set(EXPECTED),
        "XL/XXL recovery population mismatch",
    )

    matches = [
        r for r in records
        if r["task_id"] == row["task_id"]
    ]

    need(len(matches) == 1, "Invalid recovery task")

    retry = matches[0]

    validate_record(
        row, retry, root, output,
        sha(manifest), sha, need,
    )

    effective = dict(row)

    effective["original_production_resources"] = {
        k: row[k] for k in RESOURCE_KEYS
    }

    effective.update({
        k: retry[k] for k in RESOURCE_KEYS
    })

    effective.update({
        "recovery_mode": MODE,
        "recovery_group": retry["recovery_group"],
        "recovery_manifest_sha256": recovery_hash,
        "previous_attempt": retry["previous_attempt"],
        "previous_evidence": retry["previous_evidence"],
        "previous_evidence_sha256":
            retry["previous_evidence_sha256"],
        "previous_error": retry["previous_error"],
        "restart_mode": retry["restart_mode"],
        "restart_gbw_sha256": retry["restart_gbw_sha256"],
    })

    return effective


def main():

    from run_dft_single_point import (
        ROOT, MANIFEST, OUTPUT, sha, need
    )

    dest = MANIFEST.parent / "dft_xl_xxl_recovery_v1.csv"

    need(not dest.exists(), "Recovery manifest already exists")

    need(
        not dest.with_suffix(".sha256").exists(),
        "Recovery checksum already exists",
    )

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

    need(len(rows) == 8982, "Production population mismatch")

    records = []

    for tier, job in JOBS.items():

        raw = subprocess.check_output([
            "sacct", "-X", "-j", job, "-n", "-P",
            "--format=JobID,JobIDRaw,State"
        ], text=True)

        accounting = {}

        for line in raw.splitlines():

            jid, rawid, state = line.strip().split("|")

            match = re.fullmatch(rf"{job}_(\d+)", jid)

            if not match:
                continue

            task = int(match.group(1))

            need(
                task not in accounting,
                f"Duplicate accounting entry: {task}",
            )

            accounting[task] = (
                rawid,
                state.split()[0].rstrip("+"),
            )

        tier_tasks = {
            task for task, row in rows.items()
            if row["tier"] == tier
        }

        need(
            set(accounting) == tier_tasks,
            f"Incomplete accounting population: {tier}",
        )

        expected_failures = {
            task for task in tier_tasks
            if task in EXPECTED
        }

        failures = {
            task for task, (_, state) in accounting.items()
            if state != "COMPLETED"
        }

        need(
            failures == expected_failures,
            f"Unexpected failure population: {tier}",
        )

        for task in sorted(tier_tasks - failures):

            pid = rows[task]["peptide_id"]

            need(
                any((OUTPUT / pid).glob("*/_DFT_COMPLETE")),
                f"Completed job without PASS marker: {pid}",
            )

        for task in sorted(failures):

            row = rows[task]
            pid = row["peptide_id"]
            rawid, state = accounting[task]

            group = EXPECTED[task]

            attempt = OUTPUT / pid / f"attempt_{rawid}"
            evidence = attempt / "result.json"

            result = json.loads(evidence.read_text())

            timeout = group.endswith("_TIMEOUT")

            restart_mode = (
                "GBW_MOREAD"
                if timeout
                else "ORIGINAL_XTB_GEOMETRY"
            )

            restart_hash = (
                result["output_sha256"]["orca.gbw"]
                if timeout
                else ""
            )

            retry = {
                "task_id": task,
                "peptide_id": pid,
                "tier": tier,
                "recovery_group": group,
                "input_sha256": row["input_sha256"],
                "production_manifest_sha256": manifest_hash,
                "previous_attempt":
                    str(attempt.relative_to(ROOT)),
                "previous_state": state,
                "previous_error": result["error"],
                "previous_evidence":
                    str(evidence.relative_to(ROOT)),
                "previous_evidence_sha256": sha(evidence),
                "restart_mode": restart_mode,
                "restart_gbw_sha256": restart_hash,
            }

            retry.update(dict(
                zip(RESOURCE_KEYS, RESOURCES[group])
            ))

            validate_record(
                row, retry, ROOT, OUTPUT,
                manifest_hash, sha, need,
                verify_gbw=True,
            )

            records.append(retry)

            print(
                "PASS", group, task, pid, restart_mode,
                flush=True,
            )

    need(
        len(records) == 41
        and {r["task_id"] for r in records} == set(EXPECTED),
        "Final recovery population mismatch",
    )

    with dest.open("x", newline="") as f:

        writer = csv.DictWriter(
            f, fieldnames=list(records[0])
        )

        writer.writeheader()
        writer.writerows(records)

    with dest.with_suffix(".sha256").open("x") as f:

        f.write(f"{sha(dest)}  {dest.name}\n")

    print("\n===== RECOVERY MANIFEST =====")

    for group, tasks in GROUPS.items():
        print(group, len(tasks))

    print("TOTAL:", len(records))
    print("GBW_MOREAD:", 11)
    print("ORIGINAL_XTB_GEOMETRY:", 30)
    print("XL_XXL_RECOVERY_MANIFEST: PASS")


if __name__ == "__main__":
    main()
