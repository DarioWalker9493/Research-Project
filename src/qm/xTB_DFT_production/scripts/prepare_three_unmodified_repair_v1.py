#!/usr/bin/env python3
"""Prepare three linear-peptide recovery inputs from original AF3 structures.

12823: remove AF3 terminal collision by torsion rotations.
17078/17151: rebuild hydrogens rather than reuse clashing xTB hydrogens.
No original file is modified and no existing output is overwritten.
"""

import argparse
import csv
import hashlib
import json
import math
from itertools import product
from pathlib import Path

import numpy as np
from openmm import Vec3, NonbondedForce, unit
from openmm.app import ForceField, NoCutoff, PDBFile
from openmm.app.internal.pdbx.reader.PdbxReader import PdbxReader
from pdbfixer import PDBFixer

from generate_amd_linear_recovery_conformers import (
    moving_side,
    rotate,
    angular_distance,
)
from relax_exact_linear_recovery_conformers import (
    AA3,
    make_geometry_checker,
    topology_signature,
)

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

EXACT = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "msa_free_exact_manifest.csv"
)
REMAINING = ART / "msa_free_remaining_recovery_v1.csv"
RAW = ROOT / "data/raw/dbaasp/peptides"
XTB = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"
DESTROOT = ROOT / "data/qm/msa_free/three_unmodified_repair_v1"

IDS = (
    "dbaasps_12823",
    "dbaasps_17078",
    "dbaasps_17151",
)

EXPECTED = {
    "dbaasps_12823": ("RWRRFWRR", 5, 1.970),
    "dbaasps_17078": ("FKRISQRIKDFLR", 4, 21.248),
    "dbaasps_17151": ("AGKETIFQRLKKKIQEKGKRAWIAW", 6, 40.046),
}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def lookup(path, pid):
    with path.open(newline="", encoding="utf-8") as f:
        rows = [
            r for r in csv.DictReader(f)
            if r["peptide_id"] == pid
        ]
    if len(rows) != 1:
        raise ValueError(
            f"Expected exactly one {pid} in {path}; got {len(rows)}"
        )
    return rows[0]


def check_geometry(topology, x_nm):
    atoms = list(topology.atoms())

    if (
        len(x_nm) != len(atoms)
        or not np.isfinite(x_nm).all()
    ):
        raise ValueError("Invalid coordinate array")

    nc, on, heavy, co, passed = (
        make_geometry_checker(topology)(x_nm)
    )

    # Additional all-atom screen, including hydrogen collisions.
    delta = x_nm[:, None, :] - x_nm[None, :, :]
    distances = np.linalg.norm(delta, axis=2)
    np.fill_diagonal(distances, np.inf)

    closest = float(distances.min()) * 10

    if closest < 0.55 or not passed:
        raise ValueError(
            f"Geometry QC: N-C={nc:.3f}, "
            f"N-O={on:.3f}, "
            f"nonlocal-heavy={heavy:.3f}, "
            f"C-O={co}, "
            f"all-pair={closest:.3f} Å"
        )

    # Covalent bonds must remain physically plausible.
    for a, b in topology.bonds():
        d = float(
            np.linalg.norm(
                x_nm[a.index] - x_nm[b.index]
            ) * 10
        )

        if "H" in (a.element.symbol, b.element.symbol):
            low, high = 0.68, 1.32
        else:
            low, high = 0.92, 1.95

        if not low <= d <= high:
            raise ValueError(
                f"Invalid bond {a.name}-{b.name}: {d:.3f} Å"
            )

    return {
        "terminal_nc_angstrom": round(nc, 5),
        "terminal_n_o_min_angstrom": round(on, 5),
        "min_nonlocal_heavy_angstrom": round(heavy, 5),
        "min_all_atom_angstrom": round(closest, 5),
        "terminal_co_angstrom": [
            round(v, 5) for v in co
        ],
    }


def prepare(pid):
    remaining = lookup(REMAINING, pid)
    exact = lookup(EXACT, pid)

    expected_seq, expected_q, expected_nc = EXPECTED[pid]

    if (
        remaining["group"] != "unmodified"
        or remaining["sequence"] != expected_seq
        or int(remaining["charge"]) != expected_q
        or exact["af3_group"] != "simple_backbone_unmodified"
        or exact["chemistry_exact"] != "True"
        or exact["qm_eligible"] != "True"
        or exact["af3_input_modifications"] != "[]"
        or exact["sequence"] != expected_seq
        or int(exact["charge"]) != expected_q
        or exact["af3_model_cif"] != remaining["af3_model_cif"]
    ):
        raise ValueError(
            f"Unexpected cohort or chemistry metadata: {pid}"
        )

    raw_path = RAW / f"{pid.upper()}.json"
    raw = json.loads(raw_path.read_text())

    for key in (
        "unusualAminoAcids",
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
    ):
        if raw.get(key) != []:
            raise ValueError(
                f"Unexpected DBAASP chemistry {key}: {pid}"
            )

    if (
        raw.get("nTerminus") is not None
        or raw.get("cTerminus") is not None
    ):
        raise ValueError(f"Modified peptide termini: {pid}")

    cif = Path(exact["af3_model_cif"])

    if not cif.is_absolute():
        cif = ROOT / cif

    blocks = []

    with cif.open(encoding="utf-8") as f:
        PdbxReader(f).read(blocks)

    if len(blocks) != 1:
        raise ValueError("Expected exactly one AF3 CIF block")

    connections = blocks[0].getObj("struct_conn")

    if connections is not None and connections.getRowCount():
        raise ValueError("Unexpected AF3 covalent connections")

    if (XTB / pid / "_XTB_COMPLETE").exists():
        raise ValueError(f"Already xTB complete: {pid}")

    dest = DESTROOT / pid / "prepared_v1"
    staging = dest.with_name(dest.name + ".inprogress")

    if dest.exists() or staging.exists():
        raise FileExistsError(
            f"Refusing overwrite: {dest} or {staging}"
        )

    # Rebuild from original AF3, never from the erroneous xTB input.
    fixer = PDBFixer(filename=str(cif))

    fixer.findMissingResidues()
    fixer.missingResidues = {}

    fixer.findNonstandardResidues()

    if fixer.nonstandardResidues:
        raise ValueError("Nonstandard AF3 residues")

    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    top = fixer.topology
    residues = list(top.residues())
    atoms = list(top.atoms())

    sequence = "".join(
        AA3[r.name] for r in residues
    )

    if (
        len(list(top.chains())) != 1
        or sequence != expected_seq
        or len(residues) != len(expected_seq)
    ):
        raise ValueError("Sequence or topology mismatch")

    def atom_index(ri, name):
        matches = [
            a.index for a in residues[ri].atoms()
            if a.name == name
        ]
        if len(matches) != 1:
            raise ValueError(
                f"Missing/duplicate {name} in residue {ri}"
            )
        return matches[0]

    first_n = atom_index(0, "N")
    last_c = atom_index(-1, "C")
    last_o = atom_index(-1, "O")
    last_oxt = atom_index(-1, "OXT")

    adjacency = {
        a.index: set() for a in atoms
    }

    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    if (
        last_c in adjacency[first_n]
        or last_o not in adjacency[last_c]
        or last_oxt not in adjacency[last_c]
    ):
        raise ValueError(
            "Linear topology or C-terminal carboxyl group invalid"
        )

    x0 = np.asarray(
        fixer.positions.value_in_unit(unit.nanometer),
        dtype=float,
    )

    original_nc = float(
        np.linalg.norm(
            x0[first_n] - x0[last_c]
        ) * 10
    )

    if abs(original_nc - expected_nc) > 0.1:
        raise ValueError(
            f"AF3 N-C changed: {original_nc:.3f} "
            f"vs {expected_nc:.3f} Å"
        )

    # Verify actual Amber force-field charge.
    ff = ForceField(
        "amber14-all.xml",
        "implicit/gbn2.xml",
    )

    system = ff.createSystem(
        top,
        nonbondedMethod=NoCutoff,
        constraints=None,
    )

    nonbonded = [
        f for f in system.getForces()
        if isinstance(f, NonbondedForce)
    ]

    if (
        len(nonbonded) != 1
        or nonbonded[0].getNumParticles() != len(atoms)
    ):
        raise ValueError("Nonbonded force mismatch")

    ff_charge = sum(
        nonbonded[0].getParticleParameters(i)[0]
        .value_in_unit(unit.elementary_charge)
        for i in range(len(atoms))
    )

    if abs(ff_charge - expected_q) > 0.01:
        raise ValueError(
            f"AMBER charge mismatch: "
            f"{ff_charge} vs {expected_q}"
        )

    candidates = []

    if pid == "dbaasps_12823":
        # Rotate the three established C-terminal torsions.
        n = len(residues)

        axes = [
            (atom_index(i, a), atom_index(i, b))
            for i, a, b in (
                (n - 3, "CA", "C"),
                (n - 2, "CA", "C"),
                (n - 1, "N", "CA"),
            )
        ]

        moving = [
            moving_side(adjacency, a, b)
            for a, b in axes
        ]

        passing = []

        for offsets in product(
            (-120, -60, 0, 60, 120, 180),
            repeat=3,
        ):
            if offsets == (0, 0, 0):
                continue

            x = x0.copy()

            for (a, b), group, degrees in zip(
                axes, moving, offsets
            ):
                x = rotate(
                    x, a, b, group, degrees
                )

            try:
                qc = check_geometry(top, x)
            except ValueError:
                continue

            passing.append((offsets, x, qc))

        passing.sort(
            key=lambda v: (
                -min(
                    v[2]["min_nonlocal_heavy_angstrom"],
                    3.0,
                ),
                -min(
                    v[2]["terminal_n_o_min_angstrom"],
                    3.0,
                ),
                sum(abs(d) for d in v[0]),
            )
        )

        for offsets, x, qc in passing:
            if all(
                angular_distance(
                    offsets, other[0]
                ) >= 120
                for other in candidates
            ):
                candidates.append((offsets, x, qc))

            if len(candidates) == 5:
                break

        if not candidates:
            raise RuntimeError(
                "No terminal-torsion geometry passed QC"
            )

        print(
            f"{pid}: {len(passing)} passing torsions; "
            f"{len(candidates)} selected",
            flush=True,
        )

    else:
        # The problematic original xTB hydrogens are discarded.
        # Fresh AF3/PDBFixer hydrogen coordinates must pass QC.
        qc = check_geometry(top, x0)

        candidates.append(
            ((0, 0, 0), x0, qc)
        )

        print(
            f"{pid}: rebuilt hydrogen geometry PASS",
            flush=True,
        )

    # Outputs are written only after chemistry and geometry checks.
    staging.mkdir(parents=True, exist_ok=False)

    rows = []

    for number, (angles, x, qc) in enumerate(
        candidates, 1
    ):
        name = f"candidate_{number:02d}"
        folder = staging / name
        folder.mkdir(exist_ok=False)

        pdb_path = folder / "linear.pdb"
        xyz_path = folder / "linear.xyz"

        positions = unit.Quantity(
            [
                Vec3(*map(float, point))
                for point in x
            ],
            unit.nanometer,
        )

        with pdb_path.open("x") as f:
            PDBFile.writeFile(
                top,
                positions,
                f,
                keepIds=True,
            )

        # Verify PDB round-trip chemistry and atom ordering.
        written = PDBFile(str(pdb_path))

        if (
            topology_signature(written.topology)
            != topology_signature(top)
        ):
            raise ValueError(
                f"PDB topology changed: {pid}/{name}"
            )

        with xyz_path.open("x") as f:
            f.write(
                f"{len(atoms)}\n"
                f"{pid} {name} repaired standard linear peptide\n"
            )

            for atom, point in zip(atoms, x * 10):
                f.write(
                    f"{atom.element.symbol} "
                    f"{point[0]:.8f} "
                    f"{point[1]:.8f} "
                    f"{point[2]:.8f}\n"
                )

        rows.append({
            "peptide_id": pid,
            "candidate": name,
            "method": (
                "terminal_torsions"
                if pid == "dbaasps_12823"
                else "fresh_af3_hydrogens"
            ),
            "sequence": sequence,
            "charge": expected_q,
            "multiplicity": 1,
            "natoms": len(atoms),
            "angles_degrees": json.dumps(angles),
            "af3_cif": str(cif),
            "af3_sha256": sha(cif),
            "dbaasp_json_sha256": sha(raw_path),
            "original_xtb_input_sha256": sha(
                XTB / pid / "input.xyz"
            ),
            "linear_pdb_sha256": sha(pdb_path),
            "linear_xyz_sha256": sha(xyz_path),
            **qc,
        })

        print(
            f"{pid}/{name}: "
            f"N-C={qc['terminal_nc_angstrom']:.2f} Å, "
            f"N-O={qc['terminal_n_o_min_angstrom']:.2f} Å, "
            f"min-all={qc['min_all_atom_angstrom']:.2f} Å",
            flush=True,
        )

    with (
        staging / "manifest.csv"
    ).open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(rows[0]),
        )
        writer.writeheader()
        writer.writerows(rows)

    staging.rename(dest)

    print(
        f"PREPARATION PASS: {pid}: "
        f"{len(rows)} candidates -> {dest}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--index", type=int, required=True
    )

    args = parser.parse_args()

    if args.index not in range(len(IDS)):
        parser.error("--index must be 0, 1 or 2")

    prepare(IDS[args.index])
