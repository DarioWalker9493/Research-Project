#!/usr/bin/env python3

import csv
import hashlib
from pathlib import Path
from collections import Counter

ROOT = Path(__file__).resolve().parents[4]

XTB = ROOT / "dataset/xtb"

DFT = (
    ROOT / "src/qm/xTB_DFT_production/manifests/"
    "dft_production_manifest.csv"
)

PILOT = ROOT / "dataset/dft/qc/gbw/pilot/gbw_readability.csv"

OUT = (
    ROOT / "src/qm/xtb_singlepoint/manifests/"
    "xtb_singlepoint_manifest.csv"
)

EXPECTED = 8982


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def main():

    rows = read_csv(DFT)
    cases = read_csv(PILOT)

    parent = read_csv(XTB / "manifest.csv")

    lookup = {
        r["peptide_id"]: r for r in parent
    }

    dft_hash = sha(DFT)
    xtb_hash = sha(XTB / "manifest.csv")

    need(
        dft_hash ==
        "9213a5f3d4f0d6fa4afb6ca0d0e52ce37ea7d81efe097c867c33a75065ea759f",
        "DFT manifest changed",
    )

    need(
        xtb_hash ==
        "7e3d79f61e1e719e9165f79ed85b7f7248493a7229bfc06158f0e4398dea5f54",
        "xTB manifest changed",
    )

    need(
        len(rows) == len(parent) == len(lookup) == EXPECTED,
        "Population mismatch",
    )

    need(
        len({r["peptide_id"] for r in rows}) == EXPECTED,
        "Duplicate DFT IDs",
    )

    pilot_ids = {
        r["peptide_id"]: i
        for i, r in enumerate(cases)
    }

    need(
        len(cases) == len(pilot_ids) == 12,
        "Pilot population mismatch",
    )

    need(
        all(r["status"] == "GBW_READABILITY_PASS" for r in cases),
        "Unapproved pilot case",
    )

    records = []

    for i, row in enumerate(rows):

        pid = row["peptide_id"]
        ref = lookup[pid]

        need(int(row["task_id"]) == i, "Task order mismatch")

        need(
            row["input_xyz"] ==
            f"dataset/xtb/structures/{pid}.xyz",
            f"Unexpected geometry path: {pid}",
        )

        need(
            row["input_sha256"] == ref["geometry_sha256"],
            f"Geometry mismatch: {pid}",
        )

        need(
            row["xtb_manifest_sha256"] == xtb_hash,
            f"Parent mismatch: {pid}",
        )

        need(
            row["charge"] == ref["charge"]
            and row["atom_count"] == ref["atom_count"]
            and row["multiplicity"] == ref["multiplicity"] == "1",
            f"Metadata mismatch: {pid}",
        )

        records.append({
            "task_id": i,
            "pilot_id": pilot_ids.get(pid, ""),
            "peptide_id": pid,
            "tier": row["tier"],
            "atom_count": row["atom_count"],
            "charge": row["charge"],
            "multiplicity": row["multiplicity"],
            "input_xyz": row["input_xyz"],
            "input_sha256": row["input_sha256"],
            "method": "Native-GFN2-xTB",
            "solvent": "ALPB(Water)",
            "calculation": "SINGLE_POINT",
            "orca_version": "6.1.1",
            "xtb_manifest_sha256": xtb_hash,
            "dft_manifest_sha256": dft_hash,
        })

    selected = sorted(
        [r for r in records if r["pilot_id"] != ""],
        key=lambda r: r["pilot_id"],
    )

    need(len(selected) == 12, "Missing pilot cases")

    for row in selected:

        need(
            sha(ROOT / row["input_xyz"]) == row["input_sha256"],
            "Pilot geometry checksum mismatch",
        )

    need(not OUT.exists(), "Manifest already exists")
    need(
        not OUT.with_suffix(".sha256").exists(),
        "Checksum already exists",
    )

    with OUT.open("x", newline="") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(records[0]),
        )

        writer.writeheader()
        writer.writerows(records)

    digest = sha(OUT)

    with OUT.with_suffix(".sha256").open("x") as f:
        f.write(f"{digest}  {OUT.name}\n")

    print("===== XTB SINGLE POINT MANIFEST =====")

    print("Population:", len(records))
    print("Pilot:", len(selected))

    print("Tiers:", dict(Counter(
        r["tier"] for r in records
    )))

    print("\n===== PILOT =====")

    for r in selected:

        print(
            f"{r['pilot_id']:2d} "
            f"{r['peptide_id']:20s} "
            f"{r['tier']:3s} "
            f"atoms={r['atom_count']:>4s} "
            f"charge={int(r['charge']):+3d}"
        )

    print("\nManifest SHA256:", digest)
    print("XTB_SINGLEPOINT_MANIFEST: PASS")


if __name__ == "__main__":
    main()
