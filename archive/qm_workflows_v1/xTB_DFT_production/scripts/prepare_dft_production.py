#!/usr/bin/env python3

"""Build the DFT production manifest from the released xTB dataset."""

import csv
import hashlib
import json
import re

from pathlib import Path
from collections import Counter


ROOT = Path(__file__).resolve().parents[4]

XTB = ROOT / "dataset/xtb"

SOURCE = XTB / "manifest.csv"

OUT = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "dft_production_manifest.csv"
)

CHECKSUM = OUT.with_suffix(".sha256")

EXPECTED_POPULATION = 8982

EXPECTED_TIERS = {
    "S": 2675,
    "M": 4871,
    "L": 1072,
    "XL": 334,
    "XXL": 30,
}

RESOURCES = {
    "S":   (8,  32,  "02:00:00"),
    "M":   (16, 64,  "04:00:00"),
    "L":   (16, 96,  "08:00:00"),
    "XL":  (16, 128, "12:00:00"),
    "XXL": (16, 200, "24:00:00"),
}


def need(condition, message):

    if not condition:
        raise RuntimeError(message)


def sha(path):

    h = hashlib.sha256()

    with path.open("rb") as f:

        for block in iter(
            lambda: f.read(1024 * 1024), b""
        ):
            h.update(block)

    return h.hexdigest()


def tier_for_atoms(n):

    if n <= 250:
        return "S"

    if n <= 450:
        return "M"

    if n <= 650:
        return "L"

    if n <= 1000:
        return "XL"

    return "XXL"


def verify_source():

    need(
        SOURCE.is_file(),
        "Final xTB dataset not exported yet",
    )

    need(
        (XTB / "SHA256SUMS").is_file(),
        "Final xTB checksum manifest missing",
    )

    checksums = {}

    for line in (
        XTB / "SHA256SUMS"
    ).read_text().splitlines():

        checksum, filename = line.split(maxsplit=1)

        checksums[filename.lstrip("*")] = checksum

    source_hash = sha(SOURCE)

    need(
        checksums.get("manifest.csv") == source_hash,
        "xTB manifest checksum mismatch",
    )

    summary = json.loads(
        (XTB / "summary.json").read_text()
    )

    need(
        summary["selected_peptides"]
        == EXPECTED_POPULATION,
        "Unexpected xTB population",
    )

    return source_hash


def main():

    need(
        not OUT.exists()
        and not CHECKSUM.exists(),
        "DFT production manifest already exists",
    )

    source_hash = verify_source()

    with SOURCE.open(newline="") as f:
        rows = list(csv.DictReader(f))

    need(
        len(rows) == EXPECTED_POPULATION,
        "Unexpected number of xTB rows",
    )

    seen = set()
    records = []

    for row in rows:

        pid = row["peptide_id"].upper()

        need(
            re.fullmatch(
                r"DBAASP[NRS]_\d+", pid
            ) is not None,
            f"Invalid peptide ID: {pid}",
        )

        need(
            pid not in seen,
            f"Duplicate peptide: {pid}",
        )

        seen.add(pid)

        need(
            row["status"] in {
                "QC_PASS",
                "QC_PASS_INHERITED",
            },
            f"Chemistry QC not passed: {pid}",
        )

        need(
            row["provenance_status"] == "PASS",
            f"Provenance not passed: {pid}",
        )

        need(
            row["dft_release"] == "YES"
            and row["final_geometry_selected"].lower()
                == "true",
            f"DFT release missing: {pid}",
        )

        n = int(row["atom_count"])

        q = int(row["charge"])

        m = int(row["multiplicity"])

        need(n > 0, f"Invalid atom count: {pid}")

        need(
            m == 1,
            f"Unexpected multiplicity: {pid}",
        )

        relative_geometry = (
            f"structures/{pid}.xyz"
        )

        need(
            row["dataset_geometry"] == relative_geometry,
            f"Unexpected dataset geometry path: {pid}",
        )

        xyz = XTB / relative_geometry

        need(
            xyz.is_file(),
            f"Missing final geometry: {pid}",
        )

        geometry_hash = row["geometry_sha256"]

        need(
            re.fullmatch(
                r"[0-9a-f]{64}", geometry_hash
            ) is not None,
            f"Invalid geometry checksum: {pid}",
        )

        tier = tier_for_atoms(n)

        ranks, memory, walltime = RESOURCES[tier]

        maxcore = int(
            memory * 1024 * 0.75 / ranks
        )

        records.append({
            "peptide_id": pid,
            "atom_count": n,
            "charge": q,
            "multiplicity": m,
            "input_xyz": str(
                xyz.relative_to(ROOT)
            ),
            "input_sha256": geometry_hash,
            "xtb_manifest_sha256": source_hash,
            "xtb_case_id": row.get("case_id", ""),
            "xtb_source": row["sources"],
            "method": "r2SCAN-3c",
            "solvent": "CPCM(Water)",
            "scf": "TightSCF",
            "calculation": "SINGLE_POINT",
            "tier": tier,
            "mpi_ranks": ranks,
            "memory_gib": memory,
            "maxcore_mb": maxcore,
            "walltime": walltime,
        })

    counts = Counter(
        r["tier"] for r in records
    )

    need(
        dict(counts) == EXPECTED_TIERS,
        f"Unexpected tier counts: {counts}",
    )

    tier_order = {
        tier: i
        for i, tier in enumerate(RESOURCES)
    }

    records.sort(
        key=lambda r: (
            tier_order[r["tier"]],
            r["peptide_id"],
        )
    )

    records = [
        {"task_id": i, **row}
        for i, row in enumerate(records)
    ]

    with OUT.open("x", newline="") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(records[0]),
        )

        writer.writeheader()
        writer.writerows(records)

    manifest_hash = sha(OUT)

    with CHECKSUM.open("x") as f:

        f.write(
            f"{manifest_hash}  {OUT.name}\n"
        )

    print("\n===== DFT PRODUCTION MANIFEST =====")

    print("TOTAL:", len(records))
    print("UNIQUE_PEPTIDES:", len(seen))
    print("SOURCE:", SOURCE)
    print("SOURCE_SHA256:", source_hash)

    print("\n===== RESOURCE TIERS =====")

    for tier in RESOURCES:

        group = [
            r for r in records
            if r["tier"] == tier
        ]

        estimated_gbw = sum(
            2000 * r["atom_count"] ** 2
            for r in group
        ) / 1024**3

        print(
            tier,
            "PEPTIDES:", len(group),
            "ARRAY:", (
                f"{group[0]['task_id']}-"
                f"{group[-1]['task_id']}"
            ),
            "GBW_ESTIMATE_GiB:",
            round(estimated_gbw, 2),
        )

    print("\n===== OUTPUT =====")

    print("MANIFEST:", OUT)
    print("SHA256:", manifest_hash)
    print("DFT_PRODUCTION_MANIFEST_READY")


if __name__ == "__main__":
    main()
