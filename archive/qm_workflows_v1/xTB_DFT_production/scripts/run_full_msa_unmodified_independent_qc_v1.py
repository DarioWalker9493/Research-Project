#!/usr/bin/env python3
"""Independent chemistry QC for 942 clash-screen-clean Full-MSA inputs.

Reuses the existing independent QC function.
Does not modify structures, original QC scripts or previous results.
"""

import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path

from openmm.app import ForceField

import qc_full_msa_unmodified_prepared_v1 as qc


ROOT = Path(__file__).resolve().parents[4]

PROVENANCE = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_unmodified_clash_provenance_v1.csv"
)

PROVENANCE_SHA256 = (
    "1cfc4fe629e12a30edc8630ba5872acb5bbfe38f96e55d5087e12e77d7d6d2c8"
)

DEST = ROOT / (
    "artifacts/qm_full_msa/"
    "independent_qc_unmodified_v1"
)

PARTS = 16

FIELDS = (
    "task_id",
    "peptide_id",
    "review_status",
    "independent_qc_status",
    "qc_detail",
    "provenance_sha256",
)


def digest(path):
    h = hashlib.sha256()

    with path.open("rb") as stream:
        for chunk in iter(
            lambda: stream.read(1024 * 1024),
            b"",
        ):
            h.update(chunk)

    return h.hexdigest()


def cohort():
    if digest(PROVENANCE) != PROVENANCE_SHA256:
        raise RuntimeError(
            "Frozen provenance manifest SHA256 mismatch"
        )

    rows = qc.load_rows()

    if len(rows) != 1022:
        raise RuntimeError(
            f"Unexpected input rows: {len(rows)}"
        )

    with PROVENANCE.open(
        newline="", encoding="utf-8"
    ) as stream:
        review = list(csv.DictReader(stream))

    if len(review) != len(rows):
        raise RuntimeError(
            "Mismatch between QC and provenance manifest sizes"
        )

    counts = Counter()
    selected = []

    for i, (row, status_row) in enumerate(
        zip(rows, review)
    ):
        pid = row["peptide_id"].upper()

        if (
            int(status_row["task_id"]) != i
            or status_row["peptide_id"].upper() != pid
        ):
            raise RuntimeError(
                f"Manifest task/ID mismatch at {i}"
            )

        status = status_row["review_status"]
        counts[status] += 1

        if status == "PENDING_FULL_CHEMISTRY_QC":
            selected.append((i, row))

    expected = {
        "PENDING_FULL_CHEMISTRY_QC": 942,
        "STRUCTURE_REVIEW": 38,
        "CONTACT_REVIEW": 41,
        "TERMINAL_OXT_REVIEW": 1,
    }

    if counts != expected or len(selected) != 942:
        raise RuntimeError(
            f"Unexpected cohort counts: {dict(counts)}"
        )

    return selected


def write_csv_new(path, records):
    if path.exists():
        raise FileExistsError(
            f"Refusing overwrite: {path}"
        )

    with path.open(
        "x", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=FIELDS,
        )
        writer.writeheader()
        writer.writerows(records)


def run_part(part):
    if not 0 <= part < PARTS:
        raise ValueError(
            f"part must be in 0..{PARTS - 1}"
        )

    eligible = cohort()

    jobs = [
        (i, row)
        for k, (i, row) in enumerate(eligible)
        if k % PARTS == part
    ]

    path = DEST / f"part_{part:02d}.csv"

    if path.exists():
        raise FileExistsError(
            f"Already completed; refusing overwrite: {path}"
        )

    print(
        f"PART {part}/{PARTS}: {len(jobs)} structures",
        flush=True,
    )

    ff = ForceField(
        "amber14-all.xml",
        "implicit/gbn2.xml",
    )

    records = []
    counts = Counter()

    for task_id, row in jobs:
        pid = row["peptide_id"].upper()

        try:
            detail = qc.check(task_id, row, ff)

            if not detail.startswith("QC_PASS "):
                raise RuntimeError(
                    f"Unexpected QC result: {detail}"
                )

            status = "PASS"

        except Exception as exc:
            status = "REVIEW"
            detail = (
                f"{type(exc).__name__}: {exc}"
            )

        records.append({
            "task_id": task_id,
            "peptide_id": pid,
            "review_status": "PENDING_FULL_CHEMISTRY_QC",
            "independent_qc_status": status,
            "qc_detail": detail,
            "provenance_sha256": PROVENANCE_SHA256,
        })

        counts[status] += 1

        print(
            f"{status} task={task_id} "
            f"id={pid}: {detail}",
            flush=True,
        )

    DEST.mkdir(
        parents=True,
        exist_ok=True,
    )

    write_csv_new(path, records)

    print(
        f"PART_SUMMARY part={part} "
        f"checked={len(jobs)} "
        f"PASS={counts['PASS']} "
        f"REVIEW={counts['REVIEW']}"
    )

    print(f"REPORT={path}")
    print("INPUT_FILES_UNCHANGED")
    print("NO_XTB_EXECUTED")

    if counts["REVIEW"]:
        raise SystemExit(1)

    print("PART_ALL_CHECKED_PASS")


def collect():
    eligible = cohort()

    expected = {
        i: row["peptide_id"].upper()
        for i, row in eligible
    }

    collected = {}

    for part in range(PARTS):
        path = DEST / f"part_{part:02d}.csv"

        if not path.is_file():
            raise FileNotFoundError(
                f"Missing part {part}: {path}"
            )

        with path.open(
            newline="", encoding="utf-8"
        ) as stream:
            rows = list(csv.DictReader(stream))

        expected_part_ids = {
            i
            for k, (i, _) in enumerate(eligible)
            if k % PARTS == part
        }

        actual_ids = set()

        for row in rows:
            i = int(row["task_id"])

            if (
                i not in expected_part_ids
                or i in collected
                or row["peptide_id"].upper()
                != expected.get(i)
                or row["review_status"]
                != "PENDING_FULL_CHEMISTRY_QC"
                or row["provenance_sha256"]
                != PROVENANCE_SHA256
                or row["independent_qc_status"]
                not in {"PASS", "REVIEW"}
            ):
                raise RuntimeError(
                    f"Invalid/duplicate QC record "
                    f"in {path}: task {i}"
                )

            actual_ids.add(i)
            collected[i] = row

        if actual_ids != expected_part_ids:
            raise RuntimeError(
                f"Incomplete QC part {part}"
            )

    if set(collected) != set(expected):
        raise RuntimeError(
            "Not all 942 eligible peptide IDs are covered"
        )

    records = [
        collected[i]
        for i in sorted(collected)
    ]

    counts = Counter(
        row["independent_qc_status"]
        for row in records
    )

    print(
        "=== FULL-MSA INDEPENDENT QC AGGREGATE ==="
    )
    print("Expected:", len(expected))
    print("Checked:", len(records))
    print("PASS:", counts["PASS"])
    print("REVIEW:", counts["REVIEW"])

    if counts["REVIEW"]:
        for row in records:
            if row["independent_qc_status"] == "REVIEW":
                print(
                    f"QC_REVIEW "
                    f"{row['task_id']} "
                    f"{row['peptide_id']} "
                    f"{row['qc_detail']}"
                )

        print(
            "NOT_ALL_CHECKED_PASS; "
            "FINAL_REPORT_NOT_WRITTEN"
        )

        raise SystemExit(1)

    report = ROOT / (
        "artifacts/qm_full_msa/"
        "full_msa_unmodified_independent_qc_v1.csv"
    )

    checksum = report.with_suffix(".sha256")

    if checksum.exists():
        raise FileExistsError(
            f"Refusing overwrite: {checksum}"
        )

    write_csv_new(report, records)

    with checksum.open(
        "x", encoding="utf-8"
    ) as stream:
        stream.write(
            f"{digest(report)}  {report.name}\n"
        )

    print("ALL_942_INDEPENDENT_CHEMISTRY_QC_PASS")
    print("REPORT:", report)
    print("SHA256:", digest(report))
    print("INPUT_FILES_UNCHANGED")
    print("NO_XTB_EXECUTED")


def main():
    parser = argparse.ArgumentParser()

    mode = parser.add_mutually_exclusive_group(
        required=True
    )

    mode.add_argument(
        "--part",
        type=int,
    )

    mode.add_argument(
        "--collect",
        action="store_true",
    )

    args = parser.parse_args()

    if args.collect:
        collect()
    else:
        run_part(args.part)


if __name__ == "__main__":
    main()
