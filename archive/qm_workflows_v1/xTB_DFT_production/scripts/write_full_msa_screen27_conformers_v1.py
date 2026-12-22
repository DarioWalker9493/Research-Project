#!/usr/bin/env python3
"""Reconstruct frozen Full-MSA torsion-screen conformers.

Disulfide-aware, provenance checked, immutable outputs.
No minimization and no xTB.
"""

import argparse
import csv
import hashlib
import json
import os
import tempfile
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from openmm import Vec3, unit
from openmm.app import PDBFile

import prepare_full_msa_unmodified_v1 as prep
import qc_full_msa_unmodified_prepared_v1 as qc

from generate_amd_linear_recovery_conformers import (
    moving_side,
    rotate,
)

from write_full_msa_severe_pilot_conformers_v1 import (
    min_heavy_distance,
)


ROOT = Path(__file__).resolve().parents[4]
BASE = ROOT / "artifacts/qm_full_msa"

PLAN = BASE / "full_msa_severe_recovery_plan_v1.csv"
SCREEN = BASE / "full_msa_remaining32_torsion_screen_v1.csv"

PLAN_SHA = (
    "0c16316d11379c23669f0fbe4c74e70bba65a32883bd255b9d36f9f0ad44b580"
)
SCREEN_SHA = (
    "2920da7e11cceb5b452606c3a9f343526815d88521a8a933680eb509f4d6a61f"
)

DEST = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_screen27_v1"
)

PILOT = {82, 658, 912}


def need(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def atom_idx(residue, name):
    found = [
        a.index for a in residue.atoms()
        if a.name == name
    ]
    need(len(found) == 1, f"Missing/duplicate {name}")
    return found[0]


def stereo_volume(x, residue, center, neighbours):
    c = atom_idx(residue, center)
    a, b, d = [
        atom_idx(residue, name)
        for name in neighbours
    ]
    return float(np.linalg.det(np.stack((
        x[a] - x[c],
        x[b] - x[c],
        x[d] - x[c],
    ))))


def cohort():
    need(digest(PLAN) == PLAN_SHA, "Plan SHA256 mismatch")
    need(digest(SCREEN) == SCREEN_SHA, "Screen SHA256 mismatch")

    plans = read_csv(PLAN)
    screens = read_csv(SCREEN)

    need(
        len(plans) == 38 and len(screens) == 32,
        "Cohort size mismatch",
    )

    pmap = {int(p["task_id"]): p for p in plans}
    smap = {int(s["task_id"]): s for s in screens}

    need(
        len(pmap) == 38 and len(smap) == 32,
        "Duplicate task IDs",
    )

    expected = {
        i for i, p in pmap.items()
        if p["structure_origin"] == "PREPARED"
    } - PILOT

    need(set(smap) == expected, "Task coverage mismatch")

    chosen = [
        i for i in sorted(smap)
        if smap[i]["status"] == "SCREEN_CANDIDATES_FOUND"
    ]

    missing = [
        i for i in smap
        if smap[i]["status"] == "NO_CANDIDATES_IN_TESTED_GRID"
    ]

    need(
        len(chosen) == 27 and len(missing) == 5,
        "Screen counts mismatch",
    )

    return chosen, pmap, smap


def evaluate(task, plan, report, rows):
    row = rows[task]
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    need(
        plan["peptide_id"].upper()
        == report["peptide_id"].upper()
        == pid,
        "Peptide identity mismatch",
    )

    need(
        plan["recovery_status"] == "NOT_STARTED"
        and plan["structure_origin"] == "PREPARED"
        and report["recovery_plan_sha256"] == PLAN_SHA,
        "Recovery state mismatch",
    )

    source = prep.OUT / pid.lower()
    pdb_path = source / "input.pdb"
    xyz_path = source / "input.xyz"

    need(
        (source / "_PREP_COMPLETE").is_file(),
        "Preparation marker missing",
    )

    meta = json.loads(
        (source / "metadata.json").read_text()
    )

    cif = Path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"

    need(
        meta["peptide_id"] == pid
        and meta["sequence"] == sequence
        and meta["status"] == "PREPARATION_QC_PASS",
        "Preparation metadata mismatch",
    )

    need(
        digest(pdb_path)
        == meta["input_pdb_sha256"]
        == report["source_pdb_sha256"]
        == plan["source_sha256"],
        "Prepared PDB SHA256 mismatch",
    )

    need(
        digest(xyz_path) == meta["input_xyz_sha256"]
        and digest(cif) == meta["source_cif_sha256"]
        and digest(raw_path) == meta["raw_json_sha256"],
        "Original source SHA256 mismatch",
    )

    raw = json.loads(raw_path.read_text())

    expected_ss = prep.disulfide_pairs(
        raw,
        sequence,
        int(row["disulfide_bond_count"]),
    )

    need(
        set(map(tuple, meta["disulfide_pairs_1based"]))
        == expected_ss,
        "Disulfide annotation mismatch",
    )

    pdb = PDBFile(str(pdb_path))
    top = pdb.topology

    residues = prep.residues(top, sequence)
    atoms = list(top.atoms())

    need(
        prep.topology_ss_pairs(top, sequence) == expected_ss,
        "Disulfide topology mismatch",
    )

    x0 = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    elements, xyz = qc.read_xyz(xyz_path)

    need(
        elements == [
            a.element.symbol.upper() for a in atoms
        ]
        and x0.shape == xyz.shape
        and np.isfinite(x0).all()
        and np.max(np.linalg.norm(
            x0 - xyz, axis=1
        )) < 0.003,
        "Original PDB/XYZ mismatch",
    )

    adjacency = {a.index: set() for a in atoms}
    bonds = list(top.bonds())

    for a, b in bonds:
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    first_n = atom_idx(residues[0], "N")
    last_c = atom_idx(residues[-1], "C")
    last_o = atom_idx(residues[-1], "O")
    last_oxt = atom_idx(residues[-1], "OXT")

    need(
        first_n not in adjacency[last_c],
        "Unexpected head-to-tail covalent bond",
    )

    need(
        report["safe_axes"] == plan["bridge_axes"],
        "Torsion axis provenance mismatch",
    )

    axes = []

    for spec in report["safe_axes"].split(";"):
        residue_number, labels = spec.split(":")
        left, right = labels.split("-")

        residue = residues[int(residue_number)-1]

        a = atom_idx(residue, left)
        b = atom_idx(residue, right)

        moving = moving_side(adjacency, a, b)

        need(
            last_oxt in moving
            and first_n not in moving,
            f"Unsafe disulfide-ring axis: {spec}",
        )

        axes.append((spec, a, b, moving))

    need(
        len(axes) == int(report["safe_axis_count"])
        == int(plan["bridge_axis_count"]),
        "Torsion axis count mismatch",
    )

    bi = np.asarray(
        [a.index for a, b in bonds],
        dtype=int,
    )
    bj = np.asarray(
        [b.index for a, b in bonds],
        dtype=int,
    )

    original_lengths = np.linalg.norm(
        x0[bi] - x0[bj], axis=1
    )

    sulfur = prep.sulfur_atoms(top, sequence)

    ss_indices = [
        (sulfur[a].index, sulfur[b].index)
        for a, b in sorted(expected_ss)
    ]

    heavy = [
        a.index for a in atoms
        if a.element.symbol != "H"
    ]

    af3_reference = qc.cif_backbone(cif)

    selected = json.loads(report["selected_candidates"])

    need(
        len(selected)
        == int(report["selected_count"])
        == 3,
        "Expected three frozen candidates",
    )

    output = []
    seen = set()

    for rank, entry in enumerate(selected, 1):
        angles = tuple(
            int(angle) for angle in entry["angles"]
        )

        need(
            len(angles) == len(axes)
            and angles not in seen
            and any(angles)
            and all(
                a in (0, -60, 60, -120, 120, 180)
                for a in angles
            ),
            "Invalid torsion tuple",
        )

        seen.add(angles)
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
            float(np.linalg.norm(x[first_n] - x[j]))
            for j in (last_o, last_oxt)
        )

        minimum = min_heavy_distance(
            x, heavy, adjacency
        )

        need(
            nc >= 3.0
            and no >= 2.3
            and minimum >= 1.6,
            "Reconstructed geometry failed screen",
        )

        need(
            not cKDTree(x).query_pairs(r=0.55),
            "All-atom overlap",
        )

        bond_error = float(np.max(np.abs(
            np.linalg.norm(x[bi]-x[bj], axis=1)
            - original_lengths
        )))

        need(
            bond_error < 0.02,
            "Covalent bond length changed",
        )

        need(
            all(
                1.7 <= np.linalg.norm(x[a]-x[b]) <= 2.5
                for a, b in ss_indices
            ),
            "Disulfide geometry changed",
        )

        for i, aa in enumerate(sequence, 1):
            residue = residues[i-1]

            if aa != "G":
                old = qc.volume(af3_reference, i)

                if old is not None:
                    new = stereo_volume(
                        x, residue, "CA",
                        ("N", "C", "CB"),
                    )

                    need(
                        abs(old) > 0.2
                        and abs(new) > 0.2
                        and old * new > 0,
                        f"C-alpha chirality mismatch: {i}",
                    )

            if aa in ("I", "T"):
                names = (
                    ("CA", "CG1", "CG2")
                    if aa == "I"
                    else ("CA", "OG1", "CG2")
                )

                old = stereo_volume(
                    x0, residue, "CB", names
                )
                new = stereo_volume(
                    x, residue, "CB", names
                )

                need(
                    abs(old) > 0.2
                    and abs(new) > 0.2
                    and old * new > 0,
                    f"Sidechain chirality mismatch: {i}",
                )

        # Verify that we reproduced the values
        # from the frozen screening manifest.
        for key, value in (
            ("nc_A", nc),
            ("no_A", no),
            ("min_heavy_A_capped_3", minimum),
        ):
            need(
                abs(value - float(entry[key])) <= 0.002,
                f"Frozen screening mismatch: {pid} "
                f"candidate {rank}, {key}",
            )

        output.append((
            rank, entry, x, nc, no, minimum
        ))

    return (
        pid, sequence, top, expected_ss,
        source, cif, axes, output
    )


def run(index, do_write, selected, plans, screens, rows):
    need(
        0 <= index < len(selected),
        "Array index out of range",
    )

    task = selected[index]

    (
        pid, sequence, top, expected_ss,
        source, cif, axes, output
    ) = evaluate(
        task, plans[task], screens[task], rows
    )

    print(
        f"CHECK_OK index={index} "
        f"task={task} id={pid} "
        f"SS={len(expected_ss)} "
        f"selected={len(output)}",
        flush=True,
    )

    if not do_write:
        return

    DEST.mkdir(parents=True, exist_ok=True)
    destination = DEST / pid.lower()

    need(
        not destination.exists(),
        f"Refusing overwrite: {destination}",
    )

    with tempfile.TemporaryDirectory(
        dir=DEST,
        prefix=f".{pid.lower()}_",
    ) as scratch:

        staging = Path(scratch)

        for rank, entry, x, nc, no, minimum in output:
            folder = staging / f"candidate_{rank:02d}"
            folder.mkdir()

            xyz_path = folder / "input.xyz"
            pdb_path = folder / "input.pdb"

            prep.write_xyz(
                xyz_path, top, x,
                f"{pid} screen27 recovery {rank}; not relaxed",
            )

            positions = [
                Vec3(*map(float, point))
                for point in x
            ] * unit.angstrom

            with pdb_path.open("x") as stream:
                PDBFile.writeFile(
                    top, positions, stream, keepIds=True
                )

            reread = PDBFile(str(pdb_path))

            xr = np.asarray(
                reread.positions.value_in_unit(
                    unit.angstrom
                ),
                dtype=float,
            )

            need(
                xr.shape == x.shape
                and np.max(np.linalg.norm(
                    xr - x, axis=1
                )) < 0.003,
                "Candidate PDB round-trip mismatch",
            )

            need(
                prep.topology_ss_pairs(
                    reread.topology, sequence
                ) == expected_ss,
                "PDB round-trip disulfide mismatch",
            )

            record = {
                "peptide_id": pid,
                "task_id": task,
                "candidate_rank": rank,
                "method": "frozen_screen27_bridge_safe_torsions_v1",
                "angles_degrees": list(entry["angles"]),
                "axes": [a[0] for a in axes],
                "disulfide_pairs": sorted(expected_ss),
                "source_pdb_sha256": digest(
                    source / "input.pdb"
                ),
                "source_af3_sha256": digest(cif),
                "recovery_plan_sha256": PLAN_SHA,
                "torsion_screen_sha256": SCREEN_SHA,
                "input_xyz_sha256": digest(xyz_path),
                "input_pdb_sha256": digest(pdb_path),
                "terminal_nc_A": nc,
                "terminal_no_A": no,
                "minimum_nonbonded_heavy_A_capped_at_3": minimum,
                "status": "PRELIMINARY_GEOMETRY_SCREEN_PASS",
                "relaxation": "PENDING",
                "independent_chemistry_qc": "PENDING",
                "xtb_release": False,
            }

            (folder / "metadata.json").write_text(
                json.dumps(record, indent=2) + "\n"
            )

        os.rename(staging, destination)

    print(
        f"CANDIDATES_WRITTEN={destination}",
        flush=True,
    )
    print("ORIGINAL_STRUCTURES_UNCHANGED")
    print("INDEPENDENT_QC_PENDING")
    print("XTB_RELEASE_NO")


def main():
    parser = argparse.ArgumentParser()

    mode = parser.add_mutually_exclusive_group(
        required=True
    )
    mode.add_argument("--check-all", action="store_true")
    mode.add_argument("--index", type=int)

    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    need(
        not (args.check_all and args.write),
        "--write requires --index",
    )

    selected, plans, screens = cohort()
    rows = prep.read_manifest()

    if args.check_all:
        for index in range(len(selected)):
            run(
                index, False,
                selected, plans, screens, rows
            )

        print("ALL_27_RECONSTRUCTIONS_VERIFIED")
        print("NO_FILES_MODIFIED")
    else:
        run(
            args.index, args.write,
            selected, plans, screens, rows
        )


if __name__ == "__main__":
    main()
