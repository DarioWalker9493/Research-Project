#!/usr/bin/env python3
"""Freeze 36 validated exotic xTB inputs into a deterministic task list."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
SOURCE = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_structure_input_status_v1.csv"
)
OUTPUT = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "exotic41_xtb36_tasks_v1.csv"
)
CHECKSUM = OUTPUT.with_suffix(".sha256")

FIELDS = [
    "task_id", "peptide_id", "variant", "sequence",
    "gnn_split", "charge", "multiplicity", "natoms",
    "input_xyz", "input_sha256",
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    require(SOURCE.is_file(), f"Missing {SOURCE}")
    require(
        not OUTPUT.exists() and not CHECKSUM.exists(),
        "Frozen output already exists; refusing overwrite"
    )

    with SOURCE.open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))

    require(len(rows) == 41, "Expected 41 source entries")
    require(
        len({r["peptide_id"] for r in rows}) == 41,
        "Duplicate source peptide ID"
    )

    counts = Counter(r["structure_status"] for r in rows)
    require(
        counts == {
            "INPUT_QC_PASS": 35,
            "EXCLUDED_SIDECHAIN_PTM": 5,
            "CHEMISTRY_HOLD": 1,
        },
        f"Unexpected cohort status distribution: {counts}"
    )

    tasks = []

    for row in sorted(rows, key=lambda r: r["peptide_id"]):
        pid = row["peptide_id"]
        if row["structure_status"] != "INPUT_QC_PASS":
            continue

        paths = row["input_xyz_paths"].split(";")
        hashes = row["input_xyz_sha256"].split(";")
        expected_variants = int(row["n_structure_variants"])

        require(
            len(paths) == len(hashes) == expected_variants,
            f"{pid}: inconsistent number of variants"
        )

        require(
            expected_variants == (
                2 if pid == "dbaasps_24572" else 1
            ),
            f"{pid}: unexpected number of variants"
        )

        for relative, expected_hash in zip(paths, hashes):
            path = (ROOT / relative).resolve()
            require(
                path.is_relative_to(ROOT.resolve()),
                f"{pid}: input outside repository"
            )
            require(
                path.is_file()
                and path.name.endswith(".xyz"),
                f"{pid}: missing input: {path}"
            )
            require(
                (path.parent / "_PREP_COMPLETE").is_file(),
                f"{pid}: missing preparation marker"
            )

            actual_hash = digest(path)
            require(
                actual_hash == expected_hash,
                f"{pid}: XYZ SHA256 mismatch"
            )

            metadata = json.loads(
                (path.parent / "metadata.json").read_text()
            )
            require(
                metadata["peptide_id"] == pid,
                f"{pid}: metadata ID mismatch"
            )
            require(
                int(metadata["charge"]) == int(row["charge"]),
                f"{pid}: charge mismatch"
            )

            if "xyz_sha256" in metadata:
                require(
                    metadata["xyz_sha256"] == actual_hash,
                    f"{pid}: metadata XYZ hash mismatch"
                )

            lines = path.read_text().splitlines()
            natoms = int(lines[0])
            require(
                natoms > 0 and len(lines) == natoms + 2,
                f"{pid}: incorrect XYZ atom count"
            )

            for line in lines[2:]:
                fields = line.split()
                require(
                    len(fields) == 4,
                    f"{pid}: malformed XYZ atom line"
                )
                for number in fields[1:]:
                    float(number)

            variant = "main"
            if pid == "dbaasps_24572":
                variant = path.parent.name
                require(
                    variant in {"R", "S"},
                    "Unexpected rimantadine stereoisomer"
                )

            tasks.append({
                "peptide_id": pid,
                "variant": variant,
                "sequence": row["sequence"],
                "gnn_split": row["gnn_split"],
                "charge": str(int(row["charge"])),
                "multiplicity": "1",
                "natoms": str(natoms),
                "input_xyz": relative,
                "input_sha256": actual_hash,
            })

    tasks.sort(key=lambda r: (r["peptide_id"], r["variant"]))

    require(len(tasks) == 36, "Expected exactly 36 tasks")
    require(
        len({
            (r["peptide_id"], r["variant"]) for r in tasks
        }) == 36,
        "Duplicate task identity"
    )
    require(
        {r["variant"] for r in tasks
         if r["peptide_id"] == "dbaasps_24572"}
        == {"R", "S"},
        "Missing rimantadine stereoisomer"
    )

    for index, task in enumerate(tasks):
        task["task_id"] = str(index)

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f, fieldnames=FIELDS, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(tasks)

    CHECKSUM.write_text(
        f"{digest(OUTPUT)}  {OUTPUT.name}\n"
    )

    print("EXOTIC_XTB36_PREFLIGHT_PASS")
    print("35 peptide IDs")
    print("36 geometry variants")
    print("36 individual 24h array tasks")
    print("Manifest:", OUTPUT)
    print("SHA256:", digest(OUTPUT))
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
