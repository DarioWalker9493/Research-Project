#!/usr/bin/env python3

"""Recover DBAASPR_11343 after explicit ORCA MaxCore failure."""

import csv
import json

from prepare_dft_xl_xxl_recovery import (
    apply_xl_xxl_recovery,
)

MODE = "XXL_MAXCORE_RECOVERY_V2"

RESOURCES = {
    "mpi_ranks": "16",
    "memory_gib": "850",
    "maxcore_mb": "30000",
    "walltime": "72:00:00",
}


def build_record(row, root, manifest, output, sha, need):

    need(
        row["task_id"] == "8952"
        and row["peptide_id"] == "DBAASPR_11343"
        and row["atom_count"] == "2016"
        and row["tier"] == "XXL",
        "Unexpected recovery population",
    )

    v1 = apply_xl_xxl_recovery(
        row, root, manifest, output, sha, need
    )

    parent = output / row["peptide_id"]
    attempt = parent / "attempt_21950968"
    evidence = attempt / "result.json"

    need(
        not any(parent.glob("*/_DFT_COMPLETE")),
        "Successful calculation already exists",
    )

    result = json.loads(evidence.read_text())

    need(
        result["status"] == "DFT_SP_REVIEW"
        and result["error"] == "Abnormal ORCA termination"
        and result["job_id"] == "21950968"
        and (attempt / "_DFT_REVIEW").is_file(),
        "Unexpected previous result",
    )

    for key, value in v1.items():

        need(
            result.get(key) == value,
            f"Previous provenance mismatch: {key}",
        )

    need(
        result["manifest_sha256"] == sha(manifest),
        "Production manifest mismatch",
    )

    need(
        sha(attempt / "input.xyz") == row["input_sha256"],
        "Previous geometry mismatch",
    )

    need(
        sha(root / row["input_xyz"]) == row["input_sha256"],
        "Original geometry mismatch",
    )

    for name in (
        "input.xyz", "orca.inp", "orca.out", "orca.err"
    ):

        need(
            sha(attempt / name)
            == result["output_sha256"][name],
            f"Output checksum mismatch: {name}",
        )

    text = (attempt / "orca.out").read_text()

    need(
        "Not enough memory available!" in text
        and "21794.5 MB" in text
        and "Please increase MaxCore" in text,
        "Expected MaxCore failure missing",
    )

    need(
        not (attempt / "orca.gbw").exists(),
        "Unexpected restart GBW",
    )

    return {
        "task_id": row["task_id"],
        "peptide_id": row["peptide_id"],
        "tier": row["tier"],
        "input_sha256": row["input_sha256"],
        "production_manifest_sha256": sha(manifest),
        "previous_recovery_manifest_sha256":
            v1["recovery_manifest_sha256"],
        "previous_attempt": str(attempt.relative_to(root)),
        "previous_evidence": str(evidence.relative_to(root)),
        "previous_evidence_sha256": sha(evidence),
        "previous_error": "ORCA_MAXCORE_INSUFFICIENT",
        "required_maxcore_mb": "21794.5",
        "restart_mode": "ORIGINAL_XTB_GEOMETRY",
        "restart_gbw_sha256": "",
        **RESOURCES,
    }


def apply_xxl_recovery_v2(
    row, root, manifest, output, sha, need
):

    recovery = (
        manifest.parent / "dft_xxl_recovery_v2.csv"
    )

    recovery_hash = sha(recovery)

    need(
        recovery.with_suffix(".sha256").read_text().split()
        == [recovery_hash, recovery.name],
        "Recovery v2 checksum mismatch",
    )

    with recovery.open(newline="") as f:
        records = list(csv.DictReader(f))

    expected = build_record(
        row, root, manifest, output, sha, need
    )

    need(
        records == [expected],
        "Recovery v2 provenance mismatch",
    )

    effective = dict(row)

    effective["original_production_resources"] = {
        k: row[k] for k in RESOURCES
    }

    effective.update(expected)

    effective.update({
        "recovery_mode": MODE,
        "recovery_group": "XXL_MAXCORE",
        "recovery_manifest_sha256": recovery_hash,
    })

    return effective


def main():

    from run_dft_single_point import (
        ROOT, MANIFEST, OUTPUT, sha, need
    )

    dest = MANIFEST.parent / "dft_xxl_recovery_v2.csv"

    need(not dest.exists(), "Manifest already exists")

    need(
        not dest.with_suffix(".sha256").exists(),
        "Checksum already exists",
    )

    need(
        MANIFEST.with_suffix(".sha256").read_text().split()
        == [sha(MANIFEST), MANIFEST.name],
        "Production manifest checksum mismatch",
    )

    with MANIFEST.open(newline="") as f:

        rows = list(csv.DictReader(f))

    need(len(rows) == 8982, "Population mismatch")

    row = rows[8952]

    record = build_record(
        row, ROOT, MANIFEST, OUTPUT, sha, need
    )

    with dest.open("x", newline="") as f:

        writer = csv.DictWriter(
            f, fieldnames=list(record)
        )

        writer.writeheader()
        writer.writerow(record)

    with dest.with_suffix(".sha256").open("x") as f:
        f.write(f"{sha(dest)}  {dest.name}\n")

    print(json.dumps(record, indent=2))
    print("XXL_RECOVERY_V2_MANIFEST: PASS")


if __name__ == "__main__":
    main()
