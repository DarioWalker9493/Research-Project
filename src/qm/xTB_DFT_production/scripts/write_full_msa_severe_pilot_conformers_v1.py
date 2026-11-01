#!/usr/bin/env python3
"""Write immutable disulfide-aware Full-MSA pilot conformers.

No xTB or energy minimization. Source structures stay unchanged.
"""

import argparse
import csv
import hashlib
import json
import os
import tempfile
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from openmm import Vec3, unit
from openmm.app import PDBFile

import prepare_full_msa_unmodified_v1 as prep
import qc_full_msa_unmodified_prepared_v1 as qc
from generate_amd_linear_recovery_conformers import (
    angular_distance,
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
DEST = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_pilot_v1"
)
PILOTS = {82, 658, 912}
ANGLES = (0, -60, 60, -120, 120, 180)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def need(ok, message):
    if not ok:
        raise ValueError(message)


def atom(residue, name):
    hits = [
        a.index for a in residue.atoms()
        if a.name == name
    ]
    need(len(hits) == 1, f"Invalid atom {name}")
    return hits[0]


def min_heavy_distance(x, heavy, adjacency):
    tree = cKDTree(x[heavy])
    best = 3.0

    for i, j in tree.query_pairs(3.0):
        a, b = heavy[i], heavy[j]

        if b in adjacency[a]:
            continue

        if any(
            b in adjacency[k]
            for k in adjacency[a]
        ):
            continue

        best = min(
            best,
            float(np.linalg.norm(x[a] - x[b])),
        )

    return best


def run(task, write):
    need(task in PILOTS, "Unexpected pilot task")
    need(sha(PLAN) == PLAN_SHA, "Recovery plan changed")

    with PLAN.open(newline="", encoding="utf-8") as f:
        matches = [
            r for r in csv.DictReader(f)
            if int(r["task_id"]) == task
        ]

    need(len(matches) == 1, "Ambiguous recovery plan")
    plan = matches[0]
    row = prep.read_manifest()[task]

    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    need(plan["peptide_id"].upper() == pid, "ID mismatch")
    need(
        plan["structure_origin"] == "PREPARED"
        and plan["recovery_status"] == "NOT_STARTED"
        and plan["recovery_route"] == "TORSION_PILOT_CANDIDATE",
        "Unexpected recovery state",
    )

    folder = prep.OUT / pid.lower()
    source = folder / "input.pdb"

    need(
        (folder / "_PREP_COMPLETE").is_file(),
        "Incomplete original preparation",
    )

    meta = json.loads(
        (folder / "metadata.json").read_text()
    )

    need(
        meta["peptide_id"] == pid
        and meta["sequence"] == sequence
        and sha(source)
        == meta["input_pdb_sha256"]
        == plan["source_sha256"],
        "Original input integrity mismatch",
    )

    cif = Path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"

    need(
        sha(cif) == meta["source_cif_sha256"],
        "AF3 source changed",
    )
    need(
        sha(raw_path) == meta["raw_json_sha256"],
        "DBAASP source changed",
    )

    raw = json.loads(raw_path.read_text())

    expected = prep.disulfide_pairs(
        raw,
        sequence,
        int(row["disulfide_bond_count"]),
    )

    need(
        {tuple(pair) for pair in meta["disulfide_pairs_1based"]}
        == expected,
        "Disulfide annotation mismatch",
    )

    pdb = PDBFile(str(source))
    top = pdb.topology
    residues = prep.residues(top, sequence)
    atoms = list(top.atoms())
    sulfur = prep.sulfur_atoms(top, sequence)

    existing = prep.topology_ss_pairs(top, sequence)

    need(
        existing <= expected,
        "Unexpected S-S connectivity",
    )

    for a, b in sorted(expected - existing):
        top.addBond(sulfur[a], sulfur[b])

    need(
        prep.topology_ss_pairs(top, sequence) == expected,
        "S-S topology incomplete",
    )

    x0 = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    need(
        x0.shape == (len(atoms), 3)
        and np.isfinite(x0).all(),
        "Invalid input coordinates",
    )

    adjacency = {a.index: set() for a in atoms}

    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    first_n = atom(residues[0], "N")
    last_c = atom(residues[-1], "C")
    last_o = atom(residues[-1], "O")
    last_oxt = atom(residues[-1], "OXT")

    need(
        last_c not in adjacency[first_n],
        "Unexpected head-to-tail covalent bond",
    )

    allowed = []

    for desc in plan["bridge_axes"].split(";"):
        ri, labels = desc.split(":")
        left, right = labels.split("-")

        a = atom(residues[int(ri)-1], left)
        b = atom(residues[int(ri)-1], right)

        moving = moving_side(adjacency, a, b)

        need(
            last_oxt in moving
            and first_n not in moving,
            f"Unsafe axis: {desc}",
        )

        allowed.append((desc, a, b, moving))

    need(
        len(allowed) == int(plan["bridge_axis_count"]),
        "Torsion axis count mismatch",
    )

    axes = allowed[-3:]
    need(len(axes) == 3, "Three axes required")

    bonds = [
        (a.index, b.index)
        for a, b in top.bonds()
    ]

    bi = np.asarray([a for a, b in bonds], dtype=int)
    bj = np.asarray([b for a, b in bonds], dtype=int)

    baseline = np.linalg.norm(
        x0[bi] - x0[bj], axis=1
    )

    heavy = [
        a.index for a in atoms
        if a.element.symbol != "H"
    ]

    ss = [
        (sulfur[a].index, sulfur[b].index)
        for a, b in sorted(expected)
    ]

    # Reference chirality from the original AF3 CIF.
    reference = qc.cif_backbone(cif)
    stereo = []

    for i, aa in enumerate(sequence, 1):
        if aa == "G":
            continue

        original_volume = qc.volume(reference, i)

        names = {
            a.name: a.index
            for a in residues[i-1].atoms()
        }

        required = ("CA", "N", "C", "CB")

        if (
            original_volume is None
            or not all(k in names for k in required)
        ):
            continue

        need(
            abs(original_volume) > 0.20,
            f"Degenerate AF3 stereocenter {i}",
        )

        stereo.append((
            original_volume,
            tuple(names[k] for k in required),
        ))

    need(stereo, "No stereochemistry reference")

    passing = []
    rejected = Counter()

    for angles in product(ANGLES, repeat=3):
        if angles == (0, 0, 0):
            continue

        x = x0.copy()

        for (_, a, b, moving), angle in zip(
            axes, angles
        ):
            if angle:
                x = rotate(x, a, b, moving, angle)

        nc = float(np.linalg.norm(
            x[first_n] - x[last_c]
        ))

        no = min(
            float(np.linalg.norm(x[first_n] - x[o]))
            for o in (last_o, last_oxt)
        )

        if nc < 3.0 or no < 2.3:
            rejected["TERMINAL_OVERLAP"] += 1
            continue

        if cKDTree(x).query_pairs(0.55):
            rejected["ALL_ATOM_OVERLAP"] += 1
            continue

        bond_change = float(np.max(
            np.abs(
                np.linalg.norm(x[bi] - x[bj], axis=1)
                - baseline
            )
        ))

        if bond_change > 0.02:
            rejected["BOND_CHANGE"] += 1
            continue

        if any(
            not 1.7 <= np.linalg.norm(x[a]-x[b]) <= 2.5
            for a, b in ss
        ):
            rejected["SS_GEOMETRY"] += 1
            continue

        clearance = min_heavy_distance(
            x, heavy, adjacency
        )

        if clearance < 1.6:
            rejected["HEAVY_CLASH"] += 1
            continue

        stereo_ok = True

        for old_volume, indices in stereo:
            ca, n, c, cb = [
                x[j] for j in indices
            ]

            volume = float(np.linalg.det(
                np.stack((n-ca, c-ca, cb-ca))
            ))

            if (
                abs(volume) < 0.20
                or old_volume * volume <= 0
            ):
                stereo_ok = False
                break

        if not stereo_ok:
            rejected["STEREO"] += 1
            continue

        passing.append({
            "angles": angles,
            "coords": x,
            "nc": nc,
            "no": no,
            "clearance": clearance,
            "bond_change": bond_change,
        })

    passing.sort(key=lambda r: (
        sum(abs(v) for v in r["angles"]),
        -r["clearance"],
        -r["no"],
    ))

    selected = []

    for candidate in passing:
        if all(
            angular_distance(
                candidate["angles"], prev["angles"]
            ) >= 120
            for prev in selected
        ):
            selected.append(candidate)

        if len(selected) == 3:
            break

    print(f"PILOT={task} ID={pid}")
    print(f"DISULFIDES={len(expected)}")
    print("AXES=", [a[0] for a in axes])
    print(f"SCREEN_PASS={len(passing)}")
    print(f"SELECTED={len(selected)}")
    print("REJECTIONS=", dict(rejected))

    for i, candidate in enumerate(selected, 1):
        print(
            f"CANDIDATE_{i} "
            f"angles={candidate['angles']} "
            f"N_C={candidate['nc']:.3f} "
            f"N_O={candidate['no']:.3f} "
            f"min_heavy={candidate['clearance']:.3f}"
        )

    need(selected, "No suitable candidate")

    if write:
        dest = DEST / pid.lower()

        need(
            not dest.exists(),
            f"Output already exists: {dest}",
        )

        DEST.mkdir(parents=True, exist_ok=True)

        with tempfile.TemporaryDirectory(
            prefix=f".{pid.lower()}_",
            dir=DEST,
        ) as scratch:

            staging = Path(scratch)

            for i, candidate in enumerate(selected, 1):
                trial = staging / f"candidate_{i:02d}"
                trial.mkdir()

                x = candidate["coords"]
                xyz = trial / "input.xyz"
                pdb_path = trial / "input.pdb"

                prep.write_xyz(
                    xyz, top, x,
                    f"{pid} recovery candidate {i}; NOT RELAXED",
                )

                positions = [
                    Vec3(*map(float, point))
                    for point in x
                ] * unit.angstrom

                with pdb_path.open("x") as f:
                    PDBFile.writeFile(
                        top, positions, f, keepIds=True
                    )

                # Validate PDB round-trip.
                check_pdb = PDBFile(str(pdb_path))
                recovered = np.asarray(
                    check_pdb.positions.value_in_unit(
                        unit.angstrom
                    ),
                    dtype=float,
                )

                need(
                    recovered.shape == x.shape
                    and np.max(np.linalg.norm(
                        recovered-x, axis=1
                    )) < 0.003,
                    "PDB round-trip failed",
                )

                need(
                    prep.topology_ss_pairs(
                        check_pdb.topology, sequence
                    ) == expected,
                    "Disulfide connectivity lost in PDB",
                )

                record = {
                    "peptide_id": pid,
                    "task_id": task,
                    "candidate_rank": i,
                    "method": "bridge_safe_torsion_pilot_v1",
                    "angles_degrees": list(candidate["angles"]),
                    "axes": [a[0] for a in axes],
                    "disulfide_pairs": sorted(expected),
                    "source_pdb_sha256": sha(source),
                    "source_af3_sha256": sha(cif),
                    "recovery_plan_sha256": PLAN_SHA,
                    "input_xyz_sha256": sha(xyz),
                    "input_pdb_sha256": sha(pdb_path),
                    "terminal_nc_A": candidate["nc"],
                    "terminal_no_A": candidate["no"],
                    "minimum_nonbonded_heavy_A_capped_at_3": (
                        candidate["clearance"]
                    ),
                    "max_bond_change_A": (
                        candidate["bond_change"]
                    ),
                    "stereo_checked": len(stereo),
                    "status": "PRELIMINARY_GEOMETRY_SCREEN_PASS",
                    "relaxation": "PENDING",
                    "independent_chemistry_qc": "PENDING",
                    "xtb_release": False,
                }

                (trial / "metadata.json").write_text(
                    json.dumps(record, indent=2) + "\n"
                )

            # Publish all candidate files together.
            os.rename(staging, dest)

        print("RECOVERY_CANDIDATES_WRITTEN:", dest)
    else:
        print("PREVIEW_ONLY")

    print("ORIGINAL_FILES_UNCHANGED")
    print("NO_XTB_EXECUTED")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--task-id", type=int, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    run(args.task_id, args.write)


if __name__ == "__main__":
    main()
