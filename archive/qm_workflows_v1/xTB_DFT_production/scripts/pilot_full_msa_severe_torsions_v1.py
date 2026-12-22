#!/usr/bin/env python3
"""Read-only disulfide-aware torsion feasibility pilot."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile
from scipy.spatial import cKDTree

import prepare_full_msa_unmodified_v1 as prep
from generate_amd_linear_recovery_conformers import (
    moving_side,
    rotate,
)

ROOT = Path(__file__).resolve().parents[4]

PLAN = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_severe_recovery_plan_v1.csv"
)

PLAN_SHA = (
    "0c16316d11379c23669f0fbe4c74e70bba65a32883bd255b9d36f9f0ad44b580"
)

PILOTS = {82, 658, 912}
ANGLES = (0, -60, 60, -120, 120, 180)


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def atom(residue, name):
    hits = [
        a for a in residue.atoms()
        if a.name == name
    ]

    need(
        len(hits) == 1,
        f"Expected one {name} in residue {residue.index+1}",
    )

    return hits[0].index


def nonbonded_min(x, heavy, adjacency):
    indices = np.asarray(heavy, dtype=np.int64)
    tree = cKDTree(x[indices])
    best = float("inf")

    for local_i, local_j in tree.query_pairs(r=3.0):
        i = int(indices[local_i])
        j = int(indices[local_j])

        if j in adjacency[i]:
            continue

        if any(
            j in adjacency[k]
            for k in adjacency[i]
        ):
            continue

        d = float(np.linalg.norm(x[i] - x[j]))
        best = min(best, d)

    return best


def run(task):
    need(
        task in PILOTS,
        "Only pilot tasks 82, 658, 912 are allowed",
    )

    need(
        digest(PLAN) == PLAN_SHA,
        "Frozen recovery plan SHA256 mismatch",
    )

    with PLAN.open(newline="", encoding="utf-8") as f:
        matches = [
            r for r in csv.DictReader(f)
            if int(r["task_id"]) == task
        ]

    need(len(matches) == 1, "Missing/duplicate plan task")
    plan = matches[0]

    need(
        plan["recovery_status"] == "NOT_STARTED",
        "Unexpected recovery state",
    )
    need(
        plan["structure_origin"] == "PREPARED",
        "Pilot requires a prepared input",
    )

    row = prep.read_manifest()[task]
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    need(
        plan["peptide_id"].upper() == pid,
        "Plan ID mismatch",
    )

    folder = prep.OUT / pid.lower()
    path = folder / "input.pdb"

    need(
        (folder / "_PREP_COMPLETE").is_file(),
        "Incomplete preparation",
    )

    meta = json.loads(
        (folder / "metadata.json").read_text()
    )

    need(
        digest(path)
        == meta["input_pdb_sha256"]
        == plan["source_sha256"],
        "Source PDB SHA256 mismatch",
    )

    raw = json.loads(
        (prep.RAW / f"{pid}.json").read_text()
    )

    expected = prep.disulfide_pairs(
        raw,
        sequence,
        int(row["disulfide_bond_count"]),
    )

    pdb = PDBFile(str(path))
    top = pdb.topology
    residues = prep.residues(top, sequence)
    atoms = list(top.atoms())
    sulfur = prep.sulfur_atoms(top, sequence)

    existing = prep.topology_ss_pairs(top, sequence)

    need(
        existing <= expected,
        "Unexpected disulfide topology",
    )

    # Include annotated disulfides in the molecular
    # graph even if the parser omitted an explicit bond.
    # Only the in-memory topology is updated.
    for a, b in sorted(expected):
        if (a, b) not in existing:
            top.addBond(sulfur[a], sulfur[b])

    need(
        prep.topology_ss_pairs(top, sequence) == expected,
        "Disulfide topology incomplete",
    )

    x0 = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    need(
        x0.shape == (len(atoms), 3)
        and np.isfinite(x0).all(),
        "Invalid coordinates",
    )

    adjacency = {
        a.index: set()
        for a in atoms
    }

    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    first_n = atom(residues[0], "N")
    last_c = atom(residues[-1], "C")
    last_o = atom(residues[-1], "O")
    last_oxt = atom(residues[-1], "OXT")

    need(
        last_c not in adjacency[first_n],
        "Unexpected head-tail covalent bond",
    )

    heavy = [
        a.index for a in atoms
        if a.element.symbol != "H"
    ]

    bonds = [
        (a.index, b.index)
        for a, b in top.bonds()
    ]

    bi = np.asarray(
        [a for a, b in bonds], dtype=int
    )
    bj = np.asarray(
        [b for a, b in bonds], dtype=int
    )

    baseline = np.linalg.norm(
        x0[bi] - x0[bj],
        axis=1,
    )

    ss_pairs = [
        (sulfur[a].index, sulfur[b].index)
        for a, b in sorted(expected)
    ]

    # Reverify every planned bridge-safe axis.
    allowed = []

    for desc in plan["bridge_axes"].split(";"):
        ri, names = desc.split(":")
        na, nb = names.split("-")

        a = atom(residues[int(ri)-1], na)
        b = atom(residues[int(ri)-1], nb)

        moving = moving_side(
            adjacency, a, b
        )

        need(
            last_oxt in moving
            and first_n not in moving,
            f"Invalid bridge axis: {desc}",
        )

        allowed.append(
            (desc, a, b, moving)
        )

    need(
        len(allowed) == int(plan["bridge_axis_count"]),
        "Bridge-axis count mismatch",
    )

    # First pilot: the three most terminal
    # bridge-safe axes, analogous to MSA-free.
    axes = allowed[-3:]

    need(
        len(axes) == 3,
        "Fewer than three safe pilot torsions",
    )

    valid = []
    rejected = Counter()

    for angles in product(ANGLES, repeat=3):
        if angles == (0, 0, 0):
            continue

        x = x0.copy()

        for (_, a, b, moving), angle in zip(
            axes, angles
        ):
            if angle:
                x = rotate(
                    x, a, b, moving, angle
                )

        nc = float(
            np.linalg.norm(
                x[first_n] - x[last_c]
            )
        )

        no = min(
            float(np.linalg.norm(
                x[first_n] - x[i]
            ))
            for i in (last_o, last_oxt)
        )

        if nc < 3.0 or no < 2.3:
            rejected["TERMINAL_OVERLAP"] += 1
            continue

        if cKDTree(x).query_pairs(r=0.55):
            rejected["ALL_ATOM_OVERLAP"] += 1
            continue

        bond_change = np.max(
            np.abs(
                np.linalg.norm(
                    x[bi] - x[bj],
                    axis=1,
                ) - baseline
            )
        )

        if bond_change > 0.02:
            rejected["BOND_LENGTH_CHANGED"] += 1
            continue

        if any(
            not 1.7 <= np.linalg.norm(x[a]-x[b]) <= 2.5
            for a, b in ss_pairs
        ):
            rejected["DISULFIDE_GEOMETRY"] += 1
            continue

        minimum = nonbonded_min(
            x, heavy, adjacency
        )

        if minimum < 1.6:
            rejected["SEVERE_HEAVY_CLASH"] += 1
            continue

        valid.append((
            sum(abs(v) for v in angles),
            angles,
            nc,
            no,
            minimum,
        ))

    valid.sort(
        key=lambda r: (
            r[0],
            -min(r[4], 3.0),
            -r[2],
        )
    )

    print(
        f"PILOT_TASK={task} PEPTIDE={pid}"
    )

    print(
        f"DISULFIDES={len(expected)} "
        f"AXES={[a[0] for a in axes]}"
    )

    print(
        "ORIGINAL_N_C_A="
        f"{np.linalg.norm(x0[first_n]-x0[last_c]):.4f}"
    )

    print(
        f"SEARCHED={len(ANGLES)**3-1} "
        f"SCREEN_PASS={len(valid)}"
    )

    print(
        "REJECTIONS="
        + json.dumps(
            dict(rejected), sort_keys=True
        )
    )

    for k, r in enumerate(valid[:5], 1):
        print(
            f"CANDIDATE_{k}: "
            f"angles={r[1]} "
            f"N_C={r[2]:.3f} "
            f"N_O_min={r[3]:.3f} "
            f"min_heavy={r[4]:.3f}"
        )

    print("PRELIMINARY_GEOMETRY_SCREEN_ONLY")
    print("NO_STRUCTURES_MODIFIED_OR_WRITTEN")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--task-id", type=int, required=True
    )
    args = parser.parse_args()
    run(args.task_id)
