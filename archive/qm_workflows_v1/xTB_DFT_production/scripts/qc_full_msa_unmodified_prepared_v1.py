#!/usr/bin/env python3
"""Independent read-only QC of prepared Full-MSA disulfide peptides."""

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from openmm.app import PDBxFile
from openmm import NonbondedForce, unit
from openmm.app import ForceField, NoCutoff, PDBFile

ROOT = Path(__file__).resolve().parents[4]
MANIFEST = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "full_msa_qm_prescreen_v1.csv"
)
RAW = ROOT / "data/raw/dbaasp/peptides"
OUT = ROOT / "data/qm/full_msa/unmodified_disulfide_prepared_v1"

AA1 = "ACDEFGHIKLMNPQRSTVWY"
AA3 = (
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU "
    "MET ASN PRO GLN ARG SER THR VAL TRP TYR"
).split()
TO_ONE = dict(zip(AA3, AA1))


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_rows():
    with MANIFEST.open(newline="") as f:
        rows = [
            row for row in csv.DictReader(f)
            if row["prescreen_status"] == "PREP_UNMODIFIED"
        ]
    need(len(rows) == 1022, "Expected 1022 unmodified peptides")
    return rows


def read_xyz(path):
    lines = path.read_text().splitlines()
    n = int(lines[0].strip())
    need(len(lines) == n + 2, "XYZ line count mismatch")

    elements = []
    coords = []

    for line in lines[2:]:
        fields = line.split()
        need(len(fields) == 4, "Invalid XYZ atom record")
        elements.append(fields[0].upper())
        coords.append([float(v) for v in fields[1:]])

    coords = np.asarray(coords, dtype=float)

    need(np.isfinite(coords).all(), "Nonfinite XYZ coordinates")
    return elements, coords


def raw_pairs(pid, sequence):
    data = json.loads((RAW / f"{pid}.json").read_text())

    bonds = data.get("intrachainBonds") or []
    pairs = set()

    for bond in bonds:
        kind = bond.get("type", "")
        if isinstance(kind, dict):
            kind = kind.get("name", "")

        need(str(kind).upper() == "DSB", "Unexpected chemistry")

        a = int(bond["position1"])
        b = int(bond["position2"])
        need(
            1 <= a < b <= len(sequence)
            and sequence[a - 1] == "C"
            and sequence[b - 1] == "C",
            "Invalid DBAASP disulfide"
        )
        need((a, b) not in pairs, "Duplicate disulfide")
        pairs.add((a, b))

    return pairs


def cif_backbone(path):
    """Read original AF3 backbone directly with OpenMM."""

    pdbx = PDBxFile(str(path))

    chains = list(pdbx.topology.chains())
    need(len(chains) == 1, "AF3 must have one chain")

    residues = list(chains[0].residues())

    positions = np.asarray(
        pdbx.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    need(
        np.isfinite(positions).all(),
        "Nonfinite AF3 coordinates",
    )

    coords = {}

    for i, residue in enumerate(residues, 1):
        for atom in residue.atoms():
            if atom.name not in ("N", "CA", "C", "CB"):
                continue

            key = (i, atom.name)

            need(
                key not in coords,
                f"Duplicate AF3 atom: {key}",
            )

            coords[key] = positions[atom.index].copy()

    need(bool(coords), "No AF3 backbone coordinates")

    return coords


def volume(coords, residue):
    names = ["CA", "N", "C", "CB"]
    keys = [(residue, name) for name in names]

    if not all(key in coords for key in keys):
        return None

    ca, n, c, cb = (coords[key] for key in keys)

    return float(np.linalg.det(
        np.stack([n - ca, c - ca, cb - ca])
    ))


def check(task_id, row, forcefield):
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()
    folder = OUT / pid.lower()

    need((folder / "_PREP_COMPLETE").is_file(), "Missing PREP marker")

    xyzpath = folder / "input.xyz"
    pdbpath = folder / "input.pdb"
    metapath = folder / "metadata.json"

    meta = json.loads(metapath.read_text())

    need(meta["peptide_id"] == pid, "Metadata peptide mismatch")
    need(meta["prepare_task_id"] == task_id, "Task ID mismatch")
    need(meta["sequence"] == sequence, "Sequence mismatch")
    need(meta["status"] == "PREPARATION_QC_PASS", "Preparation not passed")
    need(meta["chemistry_qc"] == "STILL_PENDING", "Unexpected metadata state")

    need(
        sha(xyzpath) == meta["input_xyz_sha256"],
        "XYZ SHA256 mismatch",
    )
    need(
        sha(pdbpath) == meta["input_pdb_sha256"],
        "PDB SHA256 mismatch",
    )

    cif = Path(row["canonical_ibu_cif"])
    raw = RAW / f"{pid}.json"

    need(sha(cif) == meta["source_cif_sha256"], "AF3 SHA256 mismatch")
    need(sha(raw) == meta["raw_json_sha256"], "DBAASP SHA256 mismatch")

    expected = raw_pairs(pid, sequence)
    need(
        len(expected) == int(row["disulfide_bond_count"]),
        "DBAASP disulfide count mismatch",
    )
    need(
        {tuple(pair) for pair in meta["disulfide_pairs_1based"]}
        == expected,
        "Metadata disulfides mismatch",
    )

    xyz_elements, xyz_coords = read_xyz(xyzpath)
    pdb = PDBFile(str(pdbpath))
    top = pdb.topology
    atoms = list(top.atoms())
    positions = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    need(len(atoms) == len(xyz_elements), "PDB/XYZ atom count mismatch")
    need(len(atoms) == int(meta["atom_count"]), "Metadata atom count mismatch")

    need(
        [a.element.symbol.upper() for a in atoms] == xyz_elements,
        "PDB/XYZ element order mismatch",
    )
    need(
        np.max(np.linalg.norm(positions - xyz_coords, axis=1)) < 0.003,
        "PDB/XYZ coordinates inconsistent",
    )

    residues = list(top.residues())
    need(len(list(top.chains())) == 1, "Multiple protein chains")
    need(
        "".join(TO_ONE.get(r.name, "?") for r in residues)
        == sequence,
        "Prepared PDB sequence mismatch",
    )

    sulfur = {}
    residue_coords = {}

    for i, residue in enumerate(residues, 1):
        for atom in residue.atoms():
            residue_coords[(i, atom.name)] = positions[atom.index]

        if residue.name == "CYS":
            sg = [a for a in residue.atoms() if a.name == "SG"]
            need(len(sg) == 1, f"Cys {i}: SG mismatch")
            sulfur[sg[0].index] = i

    actual = set()
    bonds = list(top.bonds())
    sulfur_hydrogens = []

    for a, b in bonds:
        if a.index in sulfur and b.index in sulfur:
            actual.add(tuple(sorted((sulfur[a.index], sulfur[b.index]))))

        if a.index in sulfur and b.element.symbol == "H":
            sulfur_hydrogens.append(sulfur[a.index])
        if b.index in sulfur and a.element.symbol == "H":
            sulfur_hydrogens.append(sulfur[b.index])

        dist = float(np.linalg.norm(positions[a.index] - positions[b.index]))

        if a.element.symbol == "H" or b.element.symbol == "H":
            low, high = 0.65, 1.40
        elif a.element.symbol == b.element.symbol == "S":
            low, high = 1.70, 2.50
        else:
            low, high = 0.90, 2.25

        need(
            low <= dist <= high,
            f"Bond distance {a.name}-{b.name}: {dist:.3f} A",
        )

    need(actual == expected, f"Disulfide topology: {actual} != {expected}")
    need(
        not set(sulfur_hydrogens).intersection(
            i for pair in expected for i in pair
        ),
        "Disulfide-linked sulfur carries hydrogen",
    )

    reference = cif_backbone(cif)
    stereo_checked = 0

    for i, aa in enumerate(sequence, 1):
        if aa == "G":
            continue

        old = volume(reference, i)
        new = volume(residue_coords, i)

        if old is None or new is None:
            continue

        need(
            abs(old) > 0.20 and abs(new) > 0.20,
            f"C-alpha geometry degenerate: residue {i}",
        )
        need(
            old * new > 0,
            f"C-alpha chirality inverted: residue {i}",
        )
        stereo_checked += 1

    need(stereo_checked > 0, "No C-alpha stereocenters compared")

    system = forcefield.createSystem(
        top,
        nonbondedMethod=NoCutoff,
        constraints=None,
    )

    forces = [
        f for f in system.getForces()
        if isinstance(f, NonbondedForce)
    ]
    need(len(forces) == 1, "AMBER nonbonded force missing")

    nonbonded = forces[0]
    charge = sum(
        nonbonded.getParticleParameters(i)[0].value_in_unit(
            unit.elementary_charge
        )
        for i in range(len(atoms))
    )

    need(
        abs(charge - int(meta["charge"])) < 0.01,
        f"Charge mismatch: {charge} vs {meta['charge']}",
    )
    need(
        int((folder / "charge.txt").read_text()) == int(meta["charge"]),
        "charge.txt mismatch",
    )
    need(
        int((folder / "multiplicity.txt").read_text()) == 1,
        "multiplicity.txt mismatch",
    )

    return (
        f"QC_PASS task={task_id} id={pid} "
        f"atoms={len(atoms)} "
        f"SS={len(actual)} "
        f"stereo_checked={stereo_checked} "
        f"charge={charge:.3f}"
    )


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--pilot", type=int)
    mode.add_argument("--all", action="store_true")
    args = parser.parse_args()

    rows = load_rows()

    if args.all:
        jobs = list(enumerate(rows))
    else:
        need(1 <= args.pilot <= 10, "Pilot size out of range")
        jobs = sorted(
            enumerate(rows),
            key=lambda x: (
                len(x[1]["sequence"]),
                x[1]["peptide_id"],
            ),
        )[:args.pilot]

    ff = ForceField("amber14-all.xml", "implicit/gbn2.xml")

    counts = Counter()
    failures = []

    for task_id, row in jobs:
        try:
            print(check(task_id, row, ff), flush=True)
            counts["PASS"] += 1
        except Exception as exc:
            pid = row["peptide_id"]
            print(f"QC_REVIEW task={task_id} id={pid}: {exc}", flush=True)
            failures.append((task_id, pid, str(exc)))
            counts["REVIEW"] += 1

    print("\n=== FULL-MSA INDEPENDENT PREPARATION QC ===")
    print("Total checked:", len(jobs))
    print("PASS:", counts["PASS"])
    print("REVIEW:", counts["REVIEW"])
    print("NO_XTB_EXECUTED")
    print("NO_FILES_MODIFIED")

    if failures:
        raise SystemExit(1)

    print("ALL_CHECKED_PASS")


if __name__ == "__main__":
    main()
