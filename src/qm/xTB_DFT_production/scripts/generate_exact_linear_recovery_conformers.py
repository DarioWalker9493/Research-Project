#!/usr/bin/env python3
"""Generate five clash-screened conformers of standard linear peptides.

Recovery cohort:
    14 unmodified MSA-free peptides with severe AF3 terminal N-C overlap.

Chemistry:
    Free N terminus and free C-terminal carboxyl group.
    No amidation, artificial covalent bonds or residue modifications.

The original AF3 structure is never modified.
Existing output directories are never overwritten.
"""

import argparse
import csv
import hashlib
import json
import math
from itertools import product
from pathlib import Path

import numpy as np
from openmm import Vec3, unit
from openmm.app import PDBFile
from openmm.app.internal.pdbx.reader.PdbxReader import PdbxReader
from pdbfixer import PDBFixer

from generate_amd_linear_recovery_conformers import (
    moving_side,
    rotate,
    angular_distance,
)


PROJECT = Path("/data/users/dwalker/Research-Project")

BATCH = PROJECT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exact_terminal_overlap_batch_v1_manifest.csv"
)

EXACT = PROJECT / (
    "src/qm/xTB_DFT_production/manifests/"
    "msa_free_exact_manifest.csv"
)

RAW = PROJECT / "data/raw/dbaasp/peptides"

OUT_ROOT = PROJECT / "data/qm/msa_free/exact_linear_recovery"

ONE_LETTER = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
    "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def get_row(path, pid):
    with path.open(newline="", encoding="utf-8") as handle:
        rows = [
            row for row in csv.DictReader(handle)
            if row["peptide_id"] == pid
        ]

    if len(rows) != 1:
        raise ValueError(
            f"Expected one record for {pid} in {path}; got {len(rows)}"
        )

    return rows[0]


def validate_chemistry(pid, batch):
    """Require standard, explicitly non-cyclized source chemistry."""

    exact = get_row(EXACT, pid)

    if exact["af3_group"] != "simple_backbone_unmodified":
        raise ValueError("Peptide belongs to another AF3 chemistry group")

    if exact["chemistry_exact"] != "True":
        raise ValueError("Chemistry not classified as exact")

    if exact["qm_eligible"] != "True":
        raise ValueError("Peptide not QM eligible")

    if exact["af3_input_modifications"] != "[]":
        raise ValueError("Unexpected AF3 modifications")

    if (
        exact["sequence"] != batch["sequence"]
        or exact["length"] != batch["length"]
        or exact["charge"] != batch["charge"]
        or exact["af3_model_cif"] != batch["af3_model_cif"]
    ):
        raise ValueError("Original and batch manifest metadata differ")

    raw_path = RAW / f"{pid.upper()}.json"

    if not raw_path.is_file():
        raise FileNotFoundError(raw_path)

    with raw_path.open(encoding="utf-8") as handle:
        raw = json.load(handle)

    for field in (
        "unusualAminoAcids",
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
    ):
        if raw.get(field) != []:
            raise ValueError(f"Nonstandard DBAASP chemistry: {field}")

    if (
        raw.get("nTerminus") is not None
        or raw.get("cTerminus") is not None
    ):
        raise ValueError("Nonstandard terminal chemistry")

    cif = Path(batch["af3_model_cif"])

    if not cif.is_absolute():
        cif = PROJECT / cif

    if not cif.is_file():
        raise FileNotFoundError(cif)

    if digest(cif) != batch["original_af3_sha256"]:
        raise ValueError("Original AF3 checksum mismatch")

    blocks = []
    with cif.open(encoding="utf-8") as handle:
        PdbxReader(handle).read(blocks)

    if len(blocks) != 1:
        raise ValueError("Expected exactly one AF3 CIF data block")

    connections = blocks[0].getObj("struct_conn")

    if connections is not None and connections.getRowCount() != 0:
        raise ValueError("Explicit AF3 covalent connections present")

    return cif, raw_path


def run(pid, candidates):
    batch = get_row(BATCH, pid)
    cif, raw_path = validate_chemistry(pid, batch)

    dest = OUT_ROOT / pid / "linear_v1"

    if dest.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing recovery: {dest}"
        )

    fixer = PDBFixer(filename=str(cif))

    fixer.findMissingResidues()
    fixer.missingResidues = {}

    fixer.findNonstandardResidues()

    if fixer.nonstandardResidues:
        raise ValueError("Nonstandard residues detected")

    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    top = fixer.topology

    atoms = list(top.atoms())
    residues = list(top.residues())
    chains = list(top.chains())

    sequence = "".join(
        ONE_LETTER.get(res.name, "?")
        for res in residues
    )

    if len(chains) != 1 or sequence != batch["sequence"]:
        raise ValueError("Backbone sequence or chain mismatch")

    if len(residues) != int(batch["length"]):
        raise ValueError("Residue count mismatch")

    if len(residues) < 4:
        raise ValueError("At least four residues required")

    def atom_index(res_index, name):
        hits = [
            a.index
            for a in residues[res_index].atoms()
            if a.name == name
        ]

        if len(hits) != 1:
            raise ValueError(
                f"Expected one {name} in residue {res_index}"
            )

        return hits[0]

    first_n = atom_index(0, "N")
    last_c = atom_index(-1, "C")
    last_o = atom_index(-1, "O")
    last_oxt = atom_index(-1, "OXT")

    adjacency = {a.index: set() for a in atoms}

    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    if last_c in adjacency[first_n]:
        raise ValueError("Unexpected head-to-tail covalent bond")

    # The two terminal oxygen atoms must both remain in the topology.
    for oxygen in (last_o, last_oxt):
        if oxygen not in adjacency[last_c]:
            raise ValueError("Terminal carboxyl topology inconsistent")

    original = np.asarray(
        fixer.positions.value_in_unit(unit.nanometer),
        dtype=float,
    )

    if (
        original.shape != (len(atoms), 3)
        or not np.isfinite(original).all()
    ):
        raise ValueError("Invalid starting geometry")

    original_nc = float(
        np.linalg.norm(original[first_n] - original[last_c]) * 10
    )

    expected_nc = float(batch["input_terminal_nc_angstrom"])

    if abs(original_nc - expected_nc) > 0.1:
        raise ValueError(
            f"AF3 geometry changed unexpectedly: "
            f"{original_nc:.3f} vs {expected_nc:.3f} Å"
        )

    if original_nc >= 1.6:
        raise ValueError("Input is not a terminal-overlap candidate")

    n = len(residues)

    # Rotate three terminal backbone torsions, preserving connectivity.
    axis_spec = [
        (n - 3, "CA", "C"),
        (n - 2, "CA", "C"),
        (n - 1, "N", "CA"),
    ]

    axes = [
        (atom_index(i, a), atom_index(i, b))
        for i, a, b in axis_spec
    ]

    moving = [
        moving_side(adjacency, a, b)
        for a, b in axes
    ]

    # Exclude bonded and 1-3 heavy-atom pairs.
    heavy = [
        a.index
        for a in atoms
        if a.element.symbol != "H"
    ]

    pairs = []

    for k, i in enumerate(heavy):
        excluded = {i} | adjacency[i]

        for neighbor in adjacency[i]:
            excluded.update(adjacency[neighbor])

        for j in heavy[k + 1:]:
            if j not in excluded:
                pairs.append((i, j))

    if not pairs:
        raise ValueError("No nonlocal heavy-atom pairs")

    pi = np.array([i for i, j in pairs], dtype=int)
    pj = np.array([j for i, j in pairs], dtype=int)

    valid = []
    angles = (-120, -60, 0, 60, 120, 180)

    for offsets in product(angles, repeat=3):
        if offsets == (0, 0, 0):
            continue

        x = original.copy()

        for (a, b), indices, degrees in zip(
            axes, moving, offsets
        ):
            x = rotate(x, a, b, indices, degrees)

        nc = float(
            np.linalg.norm(x[first_n] - x[last_c]) * 10
        )

        terminal_oxygen_n = min(
            float(np.linalg.norm(x[first_n] - x[o]) * 10)
            for o in (last_o, last_oxt)
        )

        min_heavy = float(
            np.linalg.norm(x[pi] - x[pj], axis=1).min() * 10
        )

        if not all(
            math.isfinite(v)
            for v in (nc, terminal_oxygen_n, min_heavy)
        ):
            continue

        # Conservative initial steric screen.
        if (
            nc >= 3.0
            and terminal_oxygen_n >= 2.3
            and min_heavy >= 1.35
        ):
            valid.append((
                offsets,
                nc,
                terminal_oxygen_n,
                min_heavy,
                x,
            ))

    valid.sort(
        key=lambda r: (
            -min(r[3], 3.0),
            -min(r[2], 3.0),
            sum(abs(v) for v in r[0]),
        )
    )

    selected = []

    for candidate in valid:
        if all(
            angular_distance(candidate[0], other[0]) >= 120
            for other in selected
        ):
            selected.append(candidate)

        if len(selected) == candidates:
            break

    print(f"Peptide: {pid}; sequence: {sequence}")
    print(f"Original N-C: {original_nc:.3f} Å")
    print(f"Torsion combinations screened: {len(angles)**3-1}")
    print(f"Passing steric screen: {len(valid)}")
    print(f"Distinct candidates: {len(selected)}/{candidates}")

    if len(selected) != candidates:
        raise RuntimeError(
            "Insufficient acceptable conformers; no output written"
        )

    dest.mkdir(parents=True, exist_ok=False)

    fields = [
        "peptide_id",
        "candidate",
        "psi_n_minus_2_delta",
        "psi_n_minus_1_delta",
        "phi_last_delta",
        "terminal_nc_angstrom",
        "terminal_oxygen_n_min_angstrom",
        "minimum_nonbonded_heavy_angstrom",
        "source_af3_sha256",
        "source_dbaasp_sha256",
        "candidate_pdb_sha256",
    ]

    rows = []

    for number, (offsets, nc, oxygen_n, minimum, x) in enumerate(
        selected, 1
    ):
        name = f"candidate_{number:02d}"
        folder = dest / name
        folder.mkdir(exist_ok=False)

        positions = unit.Quantity(
            [Vec3(*map(float, point)) for point in x],
            unit.nanometer,
        )

        pdb_path = folder / "linear.pdb"

        with pdb_path.open("x") as handle:
            PDBFile.writeFile(
                top, positions, handle, keepIds=True
            )

        xyz_path = folder / "linear.xyz"

        with xyz_path.open("x") as handle:
            handle.write(
                f"{len(atoms)}\n"
                f"{pid} exact linear recovery {name}\n"
            )

            for atom, coord in zip(atoms, x * 10):
                handle.write(
                    f"{atom.element.symbol} "
                    f"{coord[0]:.8f} "
                    f"{coord[1]:.8f} "
                    f"{coord[2]:.8f}\n"
                )

        rows.append(dict(zip(
            fields,
            [
                pid,
                name,
                *offsets,
                f"{nc:.4f}",
                f"{oxygen_n:.4f}",
                f"{minimum:.4f}",
                digest(cif),
                digest(raw_path),
                digest(pdb_path),
            ],
        )))

        print(
            f"{name}: rotations={offsets}; "
            f"N-C={nc:.2f} Å; "
            f"min terminal O-N={oxygen_n:.2f} Å; "
            f"min heavy={minimum:.2f} Å"
        )

    with (dest / "manifest.csv").open("x", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nEXACT CONFORMER GENERATION PASS: {dest}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--peptide-id", required=True)
    parser.add_argument("--candidates", type=int, default=5)
    args = parser.parse_args()

    if not 1 <= args.candidates <= 5:
        parser.error("--candidates must be between 1 and 5")

    run(args.peptide_id, args.candidates)
