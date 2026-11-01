#!/usr/bin/env python3
"""Read-only audit of terminal geometry and nonbonded heavy-atom clashes."""

import argparse
import csv
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from openmm import unit
from openmm.app import PDBFile, PDBxFile

ROOT = Path(__file__).resolve().parents[4]

MANIFEST = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "full_msa_qm_prescreen_v1.csv"
)

PREP = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_prepared_v1"
)

FAILED_TASKS = {101, 649, 650, 657}


def atom_index(residue, name):
    hits = [
        atom.index for atom in residue.atoms()
        if atom.name == name
    ]
    if len(hits) != 1:
        raise ValueError(
            f"Missing or duplicate {name} in {residue.name}"
        )
    return hits[0]


def distance(x, a, b):
    return float(np.linalg.norm(x[a] - x[b]))


def inspect(task_id, row):
    pid = row["peptide_id"].upper()
    folder = PREP / pid.lower()

    if (folder / "_PREP_COMPLETE").is_file():
        path = folder / "input.pdb"
        model = PDBFile(str(path))
        origin = "PREPARED"
    else:
        path = Path(row["canonical_ibu_cif"])
        model = PDBxFile(str(path))
        origin = "AF3_SOURCE"

    top = model.topology
    atoms = list(top.atoms())
    residues = list(top.residues())

    x = np.asarray(
        model.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    if not np.isfinite(x).all():
        raise ValueError("Nonfinite atom coordinates")

    if len(list(top.chains())) != 1:
        raise ValueError("Expected one chain")

    if len(residues) != len(row["sequence"]):
        raise ValueError("Residue count mismatch")

    first = residues[0]
    last = residues[-1]

    first_n = atom_index(first, "N")
    last_c = atom_index(last, "C")
    last_oxt = atom_index(last, "OXT")

    n_c = distance(x, first_n, last_c)
    n_oxt = distance(x, first_n, last_oxt)
    c_oxt = distance(x, last_c, last_oxt)

    # Build covalent adjacency to exclude directly bonded
    # and 1-3 atom pairs from nonbonded clash screening.
    adjacency = {
        atom.index: set() for atom in atoms
    }

    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    heavy = [
        atom for atom in atoms
        if atom.element is not None
        and atom.element.symbol != "H"
    ]

    heavy_coords = np.asarray(
        [x[a.index] for a in heavy],
        dtype=float,
    )

    tree = cKDTree(heavy_coords)
    candidate_pairs = tree.query_pairs(r=2.0)

    clashes = []

    for i, j in candidate_pairs:
        a = heavy[i]
        b = heavy[j]

        # Exclude 1-2 and 1-3 covalent relationships.
        if b.index in adjacency[a.index]:
            continue

        if any(
            b.index in adjacency[neighbor]
            for neighbor in adjacency[a.index]
        ):
            continue

        d = distance(x, a.index, b.index)

        clashes.append((
            d,
            a.residue.index + 1,
            a.name,
            b.residue.index + 1,
            b.name,
        ))

    clashes.sort()

    severe = [
        item for item in clashes
        if item[0] < 1.6
    ]

    return {
        "task_id": task_id,
        "peptide_id": pid,
        "origin": origin,
        "atoms": len(atoms),
        "n_c": n_c,
        "n_oxt": n_oxt,
        "c_oxt": c_oxt,
        "min_nonbonded": (
            clashes[0][0] if clashes else None
        ),
        "nonbonded_below_2A": len(clashes),
        "severe_below_1_6A": len(severe),
        "worst_pair": clashes[0] if clashes else None,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mode",
        choices=("four", "all"),
        required=True,
    )
    args = parser.parse_args()

    with MANIFEST.open(
        newline="", encoding="utf-8"
    ) as f:
        rows = [
            r for r in csv.DictReader(f)
            if r["prescreen_status"] == "PREP_UNMODIFIED"
        ]

    assert len(rows) == 1022

    if args.mode == "four":
        jobs = [
            (i, rows[i])
            for i in sorted(FAILED_TASKS)
        ]
    else:
        jobs = list(enumerate(rows))

    results = []
    errors = []
    counts = Counter()

    for i, row in jobs:
        try:
            result = inspect(i, row)
            results.append(result)
            counts[result["origin"]] += 1

            if result["severe_below_1_6A"] > 0:
                counts["SEVERE_NONBONDED_CLASH"] += 1

            if result["nonbonded_below_2A"] > 0:
                counts["NONBONDED_BELOW_2A"] += 1

            if result["n_c"] < 1.8:
                counts["TERMINAL_N_C_BELOW_1_8A"] += 1

            if result["n_oxt"] < 1.8:
                counts["TERMINAL_N_OXT_BELOW_1_8A"] += 1

        except Exception as exc:
            errors.append((
                i,
                row["peptide_id"],
                str(exc),
            ))

    print("=== FULL-MSA NONBONDED CLASH AUDIT ===")
    print("Mode:", args.mode)
    print("Requested:", len(jobs))
    print("Inspected:", len(results))
    print("Errors:", len(errors))

    print("\nCOUNTS:")
    for key, value in sorted(counts.items()):
        print(f"  {key}: {value}")

    print("\nFOUR ORIGINAL FAILURES:")
    by_task = {
        r["task_id"]: r for r in results
    }

    for task in sorted(FAILED_TASKS):
        if task not in by_task:
            continue

        r = by_task[task]

        print(
            f"  {r['peptide_id']}: "
            f"N-C={r['n_c']:.3f} A "
            f"N-OXT={r['n_oxt']:.3f} A "
            f"C-OXT={r['c_oxt']:.3f} A "
            f"severe={r['severe_below_1_6A']}"
        )
        print("    Worst pair:", r["worst_pair"])

    ranked = sorted(
        [
            r for r in results
            if r["min_nonbonded"] is not None
        ],
        key=lambda r: r["min_nonbonded"],
    )

    print("\n30 WORST NONBONDED CONTACTS:")
    for r in ranked[:30]:
        print(
            f"  task={r['task_id']} "
            f"id={r['peptide_id']} "
            f"origin={r['origin']} "
            f"min={r['min_nonbonded']:.3f} A "
            f"severe_pairs={r['severe_below_1_6A']} "
            f"pair={r['worst_pair']}"
        )

    print("\nFIRST 20 ERRORS:")
    for item in errors[:20]:
        print(" ", item)

    print("\nCLASH_SCREEN_ONLY")
    print("NOT_FINAL_CHEMISTRY_QC")
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
