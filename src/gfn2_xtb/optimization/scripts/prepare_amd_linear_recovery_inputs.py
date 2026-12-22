#!/usr/bin/env python3
"""Prepare and validate terminal-amidated xTB inputs from accepted OpenMM conformers.

Usage (on IBU, from repository root):
  python src/qm/xTB_DFT_production/scripts/prepare_amd_linear_recovery_inputs.py \
      --peptide-id dbaasps_11379

This is intentionally a preparation-only step: no xTB or ORCA processes are run.
Existing outputs are never overwritten. All five candidates are validated before
an output directory is published.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import math
import os
from pathlib import Path
import tempfile

import numpy as np
from scipy.spatial import cKDTree
from openmm import unit
from openmm.app import PDBFile


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def read_xyz_elements(path: Path) -> list[str]:
    with path.open() as stream:
        count = int(stream.readline().strip())
        stream.readline()
        elements = []
        for i in range(count):
            parts = stream.readline().split()
            if len(parts) < 4:
                raise ValueError(f"Invalid XYZ atom record {i + 1}: {path}")
            elements.append(parts[0].capitalize())
            if not all(math.isfinite(float(v)) for v in parts[1:4]):
                raise ValueError(f"Non-finite XYZ coordinates: {path}")
        if stream.read().strip():
            raise ValueError(f"Unexpected trailing XYZ content: {path}")
    return elements


def signature(topology):
    return [(a.name, a.element.symbol, a.residue.index) for a in topology.atoms()]


def bond_signature(topology):
    return {tuple(sorted((a.index, b.index))) for a, b in topology.bonds()}


def validate(top, positions, original_elements: list[str], expected_residues: int):
    atoms = list(top.atoms())
    residues = list(top.residues())
    if len(residues) != expected_residues:
        raise ValueError(f"Wrong residue count: {len(residues)} != {expected_residues}")

    elems = [atom.element.symbol for atom in atoms]
    if elems != original_elements:
        mismatches = [(i, a, b) for i, (a, b) in enumerate(zip(elems, original_elements)) if a != b]
        raise ValueError(
            f"Mismatch vs original xTB element order: "
            f"new={len(elems)} original={len(original_elements)} "
            f"first_mismatches={mismatches[:5]}"
        )

    x = np.asarray(positions.value_in_unit(unit.angstrom), dtype=float)
    if x.shape != (len(atoms), 3) or not np.isfinite(x).all():
        raise ValueError("Invalid coordinate array")

    first = residues[0]
    last = residues[-1]
    names = {a.name: a for a in last.atoms()}
    for name in ("C", "O", "NT", "HT1", "HT2"):
        if name not in names:
            raise ValueError(f"Missing C-terminal amidation atom: {name}")
    if "OXT" in names:
        raise ValueError("OXT remains in amidated residue")
    first_n = next((a for a in first.atoms() if a.name == "N"), None)
    if first_n is None:
        raise ValueError("Missing first backbone N")

    covalent = bond_signature(top)
    for a, b in ((names["C"], names["NT"]),
                 (names["NT"], names["HT1"]),
                 (names["NT"], names["HT2"])):
        if tuple(sorted((a.index, b.index))) not in covalent:
            raise ValueError(f"Missing amide bond {a.name}-{b.name}")
    if tuple(sorted((first_n.index, names["C"].index))) in covalent:
        raise ValueError("Unexpected head-to-tail covalent bond")

    def distance(a, b):
        return float(np.linalg.norm(x[a.index] - x[b.index]))

    c_n = distance(names["C"], names["NT"])
    n_h1 = distance(names["NT"], names["HT1"])
    n_h2 = distance(names["NT"], names["HT2"])
    n_first_n_amide = distance(first_n, names["NT"])
    backbone_nc = distance(first_n, names["C"])

    if not 1.20 <= c_n <= 1.45:
        raise ValueError(f"Invalid C-terminal amide C-N bond: {c_n:.3f} A")
    if not (0.90 <= n_h1 <= 1.15 and 0.90 <= n_h2 <= 1.15):
        raise ValueError(f"Invalid C-terminal amide N-H bonds: {n_h1:.3f}, {n_h2:.3f} A")
    if n_first_n_amide < 1.60:
        raise ValueError(f"Original terminal N-N overlap persists: {n_first_n_amide:.3f} A")
    if backbone_nc < 3.0:
        raise ValueError(f"Backbone termini too close: {backbone_nc:.3f} A")

    # Local bonded pairs are not clashes: exclude pairs <=2 bonds apart.
    adjacency = {a.index: set() for a in atoms}
    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    heavy_indices = [a.index for a in atoms if a.element.symbol != "H"]
    heavy_xyz = x[heavy_indices]
    short_pairs = cKDTree(heavy_xyz).query_pairs(r=1.35)
    for local_i, local_j in short_pairs:
        i, j = heavy_indices[local_i], heavy_indices[local_j]
        nearby = {i} | adjacency[i]
        for neighbor in adjacency[i]:
            nearby.update(adjacency[neighbor])
        if j not in nearby:
            raise ValueError(
                f"Unphysical nonlocal heavy clash: "
                f"{atoms[i].name}{i + 1}-{atoms[j].name}{j + 1} "
                f"{np.linalg.norm(x[i] - x[j]):.3f} A"
            )

    if cKDTree(x).query_pairs(r=0.55):
        raise ValueError("Unphysical all-atom overlap below 0.55 A")

    # Explicitly check the new amide N against nonbonded heavy atoms.
    remote = [i for i in heavy_indices if i not in (
        names["C"].index, names["NT"].index)]
    clearance = min(float(np.linalg.norm(x[i] - x[names["NT"].index])) for i in remote)
    if clearance < 1.60:
        raise ValueError(f"Amide-N heavy clearance too small: {clearance:.3f} A")

    return {
        "atoms": len(atoms),
        "terminal_nc_angstrom": f"{backbone_nc:.4f}",
        "amide_c_n_angstrom": f"{c_n:.4f}",
        "amide_n_h1_angstrom": f"{n_h1:.4f}",
        "amide_n_h2_angstrom": f"{n_h2:.4f}",
        "amide_n_first_n_angstrom": f"{n_first_n_amide:.4f}",
        "amide_n_heavy_clearance_angstrom": f"{clearance:.4f}",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--peptide-id", required=True)
    args = parser.parse_args()

    project = Path(__file__).resolve().parents[4]
    if not (project / "src/qm/xTB_DFT_production/manifests").is_dir():
        raise RuntimeError(f"Cannot locate project root: {project}")

    peptide_id = args.peptide_id
    group_manifest = project / "src/qm/xTB_DFT_production/manifests/terminal_amd_only_manifest.csv"
    matches = [r for r in read_csv(group_manifest) if r["peptide_id"] == peptide_id]
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one AMD-only manifest row for {peptide_id}; got {len(matches)}")
    sequence = matches[0]["sequence"]

    base = project / "data/qm/msa_free/conformer_recovery" / peptide_id
    source = base / "linear_relaxed_v1"
    dest = base / "amidated_v1"
    if dest.exists():
        raise FileExistsError(f"Refusing to overwrite: {dest}")

    relaxed_manifest = source / "relaxation_manifest.csv"
    if not relaxed_manifest.is_file():
        raise FileNotFoundError(relaxed_manifest)
    rows = read_csv(relaxed_manifest)
    expected_candidates = [f"candidate_{i:02d}" for i in range(1, 6)]
    if len(rows) != 5 or [r["candidate"] for r in rows] != expected_candidates:
        raise ValueError("Expected five candidate rows in order")

    reference_xyz = project / "data/qm/msa_free/xtb/gfn2_alpb_water" / peptide_id / "input.xyz"
    if not reference_xyz.is_file():
        raise FileNotFoundError(reference_xyz)
    original_elements = read_xyz_elements(reference_xyz)
    original_sha = sha256(reference_xyz)

    legacy = project / "src/qm/xTB_DFT_production/scripts/prepare_one_terminal_amd.py"
    spec = importlib.util.spec_from_file_location("legacy_prepare_one_terminal_amd", legacy)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load amidation helper: {legacy}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    amidate = module.amidate_c_terminus

    aa3_to_1 = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
        "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
        "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
        "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    }

    result_rows = []
    final_sigs = set()
    final_bonds = set()

    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent, prefix=".amidated_v1_staging_") as tmp:
        staging = Path(tmp) / "amidated_v1"
        staging.mkdir()

        for row in rows:
            candidate = row["candidate"]
            if row["accepted"].strip().lower() != "true":
                raise ValueError(f"Unaccepted candidate: {candidate}")

            pdb_path = source / candidate / "linear_relaxed.pdb"
            if not pdb_path.is_file():
                raise FileNotFoundError(pdb_path)
            if sha256(pdb_path) != row["relaxed_pdb_sha256"]:
                raise ValueError(f"SHA mismatch: {pdb_path}")

            pdb = PDBFile(str(pdb_path))
            observed_sequence = "".join(
                aa3_to_1.get(res.name.upper(), "?")
                for res in pdb.topology.residues()
            )
            if observed_sequence != sequence:
                raise ValueError(
                    f"Sequence mismatch: {candidate}: "
                    f"observed={observed_sequence} expected={sequence}"
                )

            linear_atoms = list(pdb.topology.atoms())
            if any(a.name == "NT" for a in linear_atoms):
                raise ValueError(f"Input already amidated: {candidate}")

            new_top, new_pos = amidate(pdb.topology, pdb.positions)
            final_sigs.add(tuple(signature(new_top)))
            final_bonds.add(tuple(sorted(bond_signature(new_top))))
            metrics = validate(new_top, new_pos, original_elements, len(sequence))

            output_dir = staging / candidate
            output_dir.mkdir()
            out_xyz = output_dir / "input.xyz"
            x = np.asarray(new_pos.value_in_unit(unit.angstrom), dtype=float)
            with out_xyz.open("x") as stream:
                stream.write(f"{len(list(new_top.atoms()))}\n")
                stream.write(f"{peptide_id} {candidate} AMD linear recovery\n")
                for atom, point in zip(new_top.atoms(), x):
                    stream.write(f"{atom.element.symbol} "
                                 f"{point[0]:.8f} {point[1]:.8f} {point[2]:.8f}\n")

            result_rows.append({
                "peptide_id": peptide_id,
                "sequence": sequence,
                "candidate": candidate,
                "charge_source": "original_xtb_input_not_charge_verified",
                "source_relaxed_pdb_sha256": row["relaxed_pdb_sha256"],
                "original_xtb_input_sha256": original_sha,
                "amidated_input_sha256": sha256(out_xyz),
                **metrics,
                "accepted": "True",
            })
            print(f"{peptide_id} {candidate}: PASS {metrics}", flush=True)

        if len(final_sigs) != 1 or len(final_bonds) != 1:
            raise ValueError("Candidates have inconsistent atom or bond topology")

        with (staging / "manifest.csv").open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(result_rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(result_rows)

        # Atomic publication after all candidates pass.
        if dest.exists():
            raise FileExistsError(f"Output appeared during staging: {dest}")
        os.rename(staging, dest)

    print(f"AMIDATION VALIDATION PASS: {len(result_rows)}/5 candidates", flush=True)
    print(f"Output: {dest}", flush=True)
    print("NOTE: xTB and ORCA have NOT been run.", flush=True)


if __name__ == "__main__":
    main()
