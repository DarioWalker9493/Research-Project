#!/usr/bin/env python3
"""Read-only torsion screening of three AF3-source Full-MSA peptides."""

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
from openmm.app import PDBxFile, PDBFile
from pdbfixer import PDBFixer

import prepare_full_msa_unmodified_v1 as prep
from generate_amd_linear_recovery_conformers import (
    angular_distance, moving_side, rotate,
)
from write_full_msa_severe_pilot_conformers_v1 import (
    min_heavy_distance,
)

ROOT = Path(__file__).resolve().parents[4]
PLAN = ROOT / "artifacts/qm_full_msa/full_msa_severe_recovery_plan_v1.csv"
PLAN_SHA = "0c16316d11379c23669f0fbe4c74e70bba65a32883bd255b9d36f9f0ad44b580"

TASKS = (101, 649, 650)
SCREEN_SCRIPT = ROOT / (
    "src/qm/xTB_DFT_production/scripts/"
    "screen_full_msa_af3_terminal3_v1.py"
)
SCREEN_SCRIPT_SHA = "e184b351effcc0ab370444268e310eb40ab9ef8f086599aea1a23e6af009e9bd"
DEST = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_af3_terminal3_v1"
)
ANGLES = (0, -60, 60, -120, 120, 180)


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def atom(res, label):
    matches = [a.index for a in res.atoms() if a.name == label]
    need(len(matches) == 1, f"Missing/duplicate atom {label}")
    return matches[0]


def chirality(x, residue, center, labels):
    p = atom(residue, center)
    ids = [atom(residue, label) for label in labels]
    return float(np.linalg.det(np.stack([
        x[i] - x[p] for i in ids
    ])))



def write_candidates(task, pid, sequence, cif, raw_path,
                     pairs, top, residues, atoms, x0,
                     axes, selected):

    destination = DEST / pid.lower()

    need(
        not destination.exists(),
        f"Output already exists: {destination}",
    )

    # Complete explicitly annotated disulfide topology.
    observed = prep.topology_ss_pairs(top, sequence)
    need(observed <= pairs, "Unexpected S-S connectivity")

    sulfur = prep.sulfur_atoms(top, sequence)

    for i, j in sorted(pairs - observed):
        top.addBond(sulfur[i], sulfur[j])

    need(
        prep.topology_ss_pairs(top, sequence) == pairs,
        "Disulfide topology incomplete",
    )

    source_heavy = [
        (a.residue.index, a.name, a.element.symbol)
        for a in atoms
    ]

    DEST.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        dir=DEST, prefix=f".{pid.lower()}_"
    ) as tmp:

        staging = Path(tmp)

        for rank, (minimum, nc, no, angles) in enumerate(
            selected, 1
        ):
            name = f"candidate_{rank:02d}"
            folder = staging / name
            folder.mkdir()

            x = x0.copy()

            for (_, a, b, moving), angle in zip(axes, angles):
                if angle:
                    x = rotate(x, a, b, moving, angle)

            positions = [
                Vec3(*map(float, point))
                for point in x
            ] * unit.angstrom

            heavy_pdb = folder / "input_heavy.pdb"

            with heavy_pdb.open("x") as stream:
                PDBFile.writeFile(
                    top, positions, stream, keepIds=True
                )

            # Use the established preparation method
            # on a separate candidate copy.
            fixer = PDBFixer(filename=str(heavy_pdb))

            prep.residues(fixer.topology, sequence)

            fixer.findMissingResidues()
            need(
                not fixer.missingResidues,
                "Unexpected missing residues",
            )
            fixer.missingResidues = {}

            fixer.findNonstandardResidues()
            need(
                not fixer.nonstandardResidues,
                "Unexpected nonstandard residues",
            )

            fixer.removeHeterogens(False)
            fixer.findMissingAtoms()

            need(
                not fixer.missingAtoms
                and not fixer.missingTerminals,
                "Unexpected missing heavy atoms",
            )

            fixer.addMissingAtoms()
            prep.ensure_disulfides(fixer, sequence, pairs)
            fixer.addMissingHydrogens(prep.PH)

            prepared_top = fixer.topology
            prepared_atoms = list(prepared_top.atoms())
            prepared_xyz = np.asarray(
                prep.positions_angstrom(fixer),
                dtype=float,
            )

            prep.validate_hydrogens(
                prepared_top, sequence, pairs
            )

            need(
                np.isfinite(prepared_xyz).all(),
                "Nonfinite prepared coordinates",
            )

            fixed_heavy = [
                a for a in prepared_atoms
                if a.element.symbol != "H"
            ]

            fixed_signature = [
                (a.residue.index, a.name, a.element.symbol)
                for a in fixed_heavy
            ]

            need(
                fixed_signature == source_heavy,
                "Heavy-atom order or identity changed",
            )

            heavy_xyz = prepared_xyz[
                [a.index for a in fixed_heavy]
            ]

            need(
                np.max(np.linalg.norm(
                    heavy_xyz - x, axis=1
                )) < 0.005,
                "Heavy-atom coordinates changed unexpectedly",
            )

            first_n = atom(
                prep.residues(prepared_top, sequence)[0],
                "N",
            )
            final_res = prep.residues(
                prepared_top, sequence
            )[-1]

            last_c = atom(final_res, "C")
            last_o = atom(final_res, "O")
            last_oxt = atom(final_res, "OXT")

            def dist(a, b):
                return float(np.linalg.norm(
                    prepared_xyz[a] - prepared_xyz[b]
                ))

            nc_final = dist(first_n, last_c)
            no_final = min(
                dist(first_n, last_o),
                dist(first_n, last_oxt),
            )
            coxt = dist(last_c, last_oxt)
            ooxt = dist(last_o, last_oxt)

            need(
                nc_final >= 3.0 and no_final >= 2.3,
                "Terminal overlap after hydrogenation",
            )

            need(
                1.05 <= coxt <= 1.60
                and 1.8 <= ooxt <= 2.8,
                "Terminal bond requires separate review",
            )

            pdb_path = folder / "input.pdb"
            xyz_path = folder / "input.xyz"

            with pdb_path.open("x") as stream:
                PDBFile.writeFile(
                    prepared_top,
                    fixer.positions,
                    stream,
                    keepIds=True,
                )

            prep.write_xyz(
                xyz_path,
                prepared_top,
                prepared_xyz,
                f"{pid} {name} provisional AF3 recovery",
            )

            reread = PDBFile(str(pdb_path))
            reread_xyz = np.asarray(
                reread.positions.value_in_unit(
                    unit.angstrom
                ),
                dtype=float,
            )

            need(
                reread_xyz.shape == prepared_xyz.shape
                and np.max(np.linalg.norm(
                    reread_xyz - prepared_xyz, axis=1
                )) < 0.003,
                "PDB coordinate roundtrip mismatch",
            )

            need(
                prep.topology_ss_pairs(
                    reread.topology, sequence
                ) == pairs,
                "PDB disulfide roundtrip mismatch",
            )

            charge = prep.nominal_charge(sequence)

            (folder / "charge.txt").write_text(
                f"{charge}\n"
            )
            (folder / "multiplicity.txt").write_text(
                "1\n"
            )

            metadata = {
                "peptide_id": pid,
                "task_id": task,
                "candidate_rank": rank,
                "method": "af3_source_bridge_safe_torsions_v1",
                "sequence": sequence,
                "source_af3_sha256": sha(cif),
                "raw_json_sha256": sha(raw_path),
                "recovery_plan_sha256": PLAN_SHA,
                "screen_script_sha256": SCREEN_SCRIPT_SHA,
                "angles_degrees": list(angles),
                "axes": [item[0] for item in axes],
                "disulfide_pairs": sorted(pairs),
                "charge": charge,
                "multiplicity": 1,
                "ph": prep.PH,
                "initial_c_oxt_A": coxt,
                "initial_o_oxt_A": ooxt,
                "initial_n_c_A": nc_final,
                "initial_n_o_A": no_final,
                "preliminary_min_heavy_A": minimum,
                "input_heavy_pdb_sha256": sha(heavy_pdb),
                "input_pdb_sha256": sha(pdb_path),
                "input_xyz_sha256": sha(xyz_path),
                "status": "PROVISIONAL_AWAITING_OPENMM_QC",
                "independent_chemistry_qc": "PENDING",
                "xtb_release": False,
            }

            (folder / "metadata.json").write_text(
                json.dumps(metadata, indent=2) + "\n"
            )

            print(
                f"PREPARED_PROVISIONAL {pid} {name} "
                f"atoms={len(prepared_atoms)} "
                f"charge={charge:+d} "
                f"COXT={coxt:.4f}",
                flush=True,
            )

        os.rename(staging, destination)

    print("WRITTEN:", destination, flush=True)
    print("ORIGINAL_AF3_UNCHANGED")
    print("INDEPENDENT_QC_PENDING")
    print("XTB_RELEASE_NO")


def check(task, row, plan, write=False):
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    need(plan["peptide_id"].upper() == pid, "Plan identity mismatch")
    need(plan["structure_origin"] == "AF3_SOURCE", "Expected AF3 source")
    need(plan["recovery_status"] == "NOT_STARTED", "Recovery status mismatch")

    cif = Path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"

    need(sha(cif) == plan["source_sha256"], "AF3 source changed")

    raw = json.loads(raw_path.read_text())
    need(
        str(raw["sequence"]).strip().upper() == sequence,
        "Sequence mismatch",
    )

    pairs = prep.disulfide_pairs(
        raw, sequence, int(row["disulfide_bond_count"])
    )

    model = PDBxFile(str(cif))
    top = model.topology
    residues = prep.residues(top, sequence)
    atoms = list(top.atoms())

    x0 = np.asarray(
        model.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    need(
        x0.shape == (len(atoms), 3) and np.isfinite(x0).all(),
        "Invalid AF3 coordinates",
    )

    adj = {a.index: set() for a in atoms}
    bonds = list(top.bonds())

    for a, b in bonds:
        adj[a.index].add(b.index)
        adj[b.index].add(a.index)

    sulfur = prep.sulfur_atoms(top, sequence)

    need(
        prep.topology_ss_pairs(top, sequence) <= pairs,
        "Unexpected disulfide topology",
    )

    ss = []

    for i, j in sorted(pairs):
        a, b = sulfur[i].index, sulfur[j].index
        need(
            1.70 <= np.linalg.norm(x0[a] - x0[b]) <= 2.50,
            "Invalid original disulfide geometry",
        )
        adj[a].add(b)
        adj[b].add(a)
        ss.append((a, b))

    first_n = atom(residues[0], "N")
    last_c = atom(residues[-1], "C")
    last_o = atom(residues[-1], "O")
    last_oxt = atom(residues[-1], "OXT")

    need(
        first_n not in adj[last_c],
        "Unexpected head-tail covalent bond",
    )

    axes = []

    for spec in plan["bridge_axes"].split(";"):
        index, labels = spec.split(":")
        left, right = labels.split("-")

        residue = residues[int(index) - 1]
        a = atom(residue, left)
        b = atom(residue, right)

        moving = moving_side(adj, a, b)

        need(
            last_oxt in moving and first_n not in moving,
            f"Unsafe disulfide-ring torsion: {spec}",
        )

        axes.append((spec, a, b, moving))

    need(
        len(axes) == int(plan["bridge_axis_count"]) > 0,
        "Safe-axis count mismatch",
    )

    initial_bonds = np.asarray([
        np.linalg.norm(x0[a.index] - x0[b.index])
        for a, b in bonds
    ])

    stereo = []

    for residue, aa in zip(residues, sequence):
        if aa != "G":
            v = chirality(x0, residue, "CA", ("N", "C", "CB"))
            need(abs(v) > 0.20, "Degenerate original CA stereocenter")
            stereo.append((residue, "CA", ("N", "C", "CB"), v))

        if aa in ("I", "T"):
            labels = (
                ("CA", "CG1", "CG2")
                if aa == "I"
                else ("CA", "OG1", "CG2")
            )
            v = chirality(x0, residue, "CB", labels)
            need(abs(v) > 0.20, "Degenerate sidechain stereocenter")
            stereo.append((residue, "CB", labels, v))

    heavy = [a.index for a in atoms if a.element.symbol != "H"]

    windows = (
        [tuple(range(len(axes)))]
        if len(axes) <= 3
        else [
            tuple(range(i, i + 3))
            for i in range(len(axes) - 2)
        ]
    )

    seen = set()
    passing = []
    rejected = Counter()

    for window in windows:
        for values in product(ANGLES, repeat=len(window)):
            if not any(values):
                continue

            angles = [0] * len(axes)

            for i, angle in zip(window, values):
                angles[i] = angle

            key = tuple(angles)

            if key in seen:
                continue

            seen.add(key)
            x = x0.copy()

            for (_, a, b, moving), angle in zip(axes, key):
                if angle:
                    x = rotate(x, a, b, moving, angle)

            nc = float(np.linalg.norm(x[first_n] - x[last_c]))
            no = float(min(
                np.linalg.norm(x[first_n] - x[i])
                for i in (last_o, last_oxt)
            ))

            if nc < 3.0 or no < 2.3:
                rejected["TERMINAL_OVERLAP"] += 1
                continue

            if cKDTree(x).query_pairs(r=0.55):
                rejected["ALL_ATOM_OVERLAP"] += 1
                continue

            lengths = np.asarray([
                np.linalg.norm(x[a.index] - x[b.index])
                for a, b in bonds
            ])

            if np.max(np.abs(lengths - initial_bonds)) > 0.02:
                rejected["BOND_CHANGE"] += 1
                continue

            if any(
                not 1.70 <= np.linalg.norm(x[a] - x[b]) <= 2.50
                for a, b in ss
            ):
                rejected["DISULFIDE_GEOMETRY"] += 1
                continue

            if any(
                abs(chirality(x, r, center, labels)) <= 0.20
                or chirality(x, r, center, labels) * old <= 0
                for r, center, labels, old in stereo
            ):
                rejected["STEREOCHEMISTRY"] += 1
                continue

            minimum = min_heavy_distance(x, heavy, adj)

            if minimum < 1.60:
                rejected["SEVERE_HEAVY_CLASH"] += 1
                continue

            passing.append((minimum, nc, no, key))

    passing.sort(
        key=lambda p: (
            -p[0],
            -p[2],
            sum(abs(a) for a in p[3]),
        )
    )

    selected = []

    for candidate in passing:
        if all(
            angular_distance(candidate[3], previous[3]) >= 120
            for previous in selected
        ):
            selected.append(candidate)

        if len(selected) == 3:
            break

    print(f"\n=== {pid} TASK={task} ===")
    print(
        "ORIGINAL_C_OXT_A="
        f"{np.linalg.norm(x0[last_c] - x0[last_oxt]):.4f}"
    )
    print(
        "ORIGINAL_N_OXT_A="
        f"{np.linalg.norm(x0[first_n] - x0[last_oxt]):.4f}"
    )
    print(
        f"SAFE_AXES={len(axes)} "
        f"TESTED={len(seen)} "
        f"PASSING={len(passing)} "
        f"SELECTED={len(selected)}"
    )
    print("REJECTIONS=" + json.dumps(dict(rejected), sort_keys=True))

    for rank, (minimum, nc, no, angles) in enumerate(selected, 1):
        print(
            f"CANDIDATE_{rank:02d} "
            f"angles={angles} "
            f"NC={nc:.3f} "
            f"NO={no:.3f} "
            f"MIN_HEAVY={minimum:.3f}"
        )

    print("PRELIMINARY_GEOMETRY_SCREEN_ONLY")
    print("C_OXT_FINAL_QC_NOT_WAIVED")

    if write:
        need(len(selected) == 3, "Expected three candidates")
        write_candidates(
            task, pid, sequence, cif, raw_path,
            pairs, top, residues, atoms, x0,
            axes, selected,
        )

    return len(selected)


def main():
    need(sha(PLAN) == PLAN_SHA, "Frozen recovery plan changed")

    with PLAN.open(newline="", encoding="utf-8") as f:
        plans = {
            int(r["task_id"]): r
            for r in csv.DictReader(f)
        }

    rows = prep.read_manifest()

    selected = [
        check(task, rows[task], plans[task])
        for task in TASKS
    ]

    print("\n=== AF3 TERMINAL RECOVERY SCREEN ===")
    print("TOTAL_PEPTIDES_WITH_3_CANDIDATES:", sum(n == 3 for n in selected))
    print("ORIGINAL_FILES_UNCHANGED")
    print("NO_FILES_WRITTEN")
    print("NO_RELAXATION")
    print("NO_XTB_EXECUTED")
    print("XTB_RELEASE_NO")


def writer_main():
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--index", type=int, required=True
    )
    parser.add_argument(
        "--write", action="store_true"
    )
    args = parser.parse_args()

    need(
        sha(SCREEN_SCRIPT) == SCREEN_SCRIPT_SHA,
        "Screen script changed",
    )
    need(
        sha(PLAN) == PLAN_SHA,
        "Recovery plan changed",
    )
    need(
        0 <= args.index < 3,
        "Index must be 0..2",
    )

    with PLAN.open(newline="", encoding="utf-8") as f:
        plans = {
            int(r["task_id"]): r
            for r in csv.DictReader(f)
        }

    rows = prep.read_manifest()
    task = TASKS[args.index]

    check(
        task, rows[task], plans[task],
        write=args.write,
    )

    if not args.write:
        print("PREFLIGHT_ONLY")
        print("NO_FILES_MODIFIED")


if __name__ == "__main__":
    writer_main()
