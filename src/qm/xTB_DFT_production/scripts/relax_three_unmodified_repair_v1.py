#!/usr/bin/env python3
"""OpenMM relaxation of the three standard linear peptide repair cases."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

from openmm import (
    Context,
    LocalEnergyMinimizer,
    NonbondedForce,
    Platform,
    VerletIntegrator,
    unit,
)
from openmm.app import ForceField, NoCutoff, PDBFile

from relax_exact_linear_recovery_conformers import (
    AA3,
    make_geometry_checker,
    topology_signature,
)

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"
BASE = ROOT / "data/qm/msa_free/three_unmodified_repair_v1"

REMAINING = ART / "msa_free_remaining_recovery_v1.csv"

IDS = (
    "dbaasps_12823",
    "dbaasps_17078",
    "dbaasps_17151",
)

EXPECTED = {
    "dbaasps_12823": ("RWRRFWRR", 5, 5),
    "dbaasps_17078": ("FKRISQRIKDFLR", 4, 1),
    "dbaasps_17151": ("AGKETIFQRLKKKIQEKGKRAWIAW", 6, 1),
}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def read_xyz(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Incomplete XYZ: {path}")

    n = int(lines[0])
    if n <= 0 or len(lines) != n + 2:
        raise ValueError(f"Invalid XYZ atom count: {path}")

    elements, positions = [], []

    for line in lines[2:]:
        parts = line.split()
        if len(parts) < 4:
            raise ValueError(f"Malformed XYZ: {path}")

        point = [float(v) for v in parts[1:4]]
        if not all(math.isfinite(v) for v in point):
            raise ValueError(f"Nonfinite coordinates: {path}")

        elements.append(parts[0].capitalize())
        positions.append(point)

    return elements, np.asarray(positions)


def all_atom_minimum(x_nm):
    delta = x_nm[:, None, :] - x_nm[None, :, :]
    distances = np.linalg.norm(delta, axis=2)
    np.fill_diagonal(distances, np.inf)
    return float(distances.min() * 10)


def bond_check(topology, x_nm):
    lengths = []

    for a, b in topology.bonds():
        d = float(
            np.linalg.norm(
                x_nm[a.index] - x_nm[b.index]
            ) * 10
        )

        if "H" in (a.element.symbol, b.element.symbol):
            lower, upper = 0.68, 1.32
        else:
            lower, upper = 0.92, 1.95

        if not lower <= d <= upper:
            return False, (
                f"{a.residue.index}:{a.name}-"
                f"{b.residue.index}:{b.name}={d:.3f} Å"
            )

        lengths.append(d)

    if not lengths:
        return False, "No covalent bonds"

    return True, ""


def run(pid):
    sequence, charge, expected_count = EXPECTED[pid]

    remaining = [
        r for r in read_csv(REMAINING)
        if r["peptide_id"] == pid
    ]

    if (
        len(remaining) != 1
        or remaining[0]["group"] != "unmodified"
        or remaining[0]["sequence"] != sequence
        or int(remaining[0]["charge"]) != charge
    ):
        raise ValueError(f"Remaining manifest mismatch: {pid}")

    source = BASE / pid / "prepared_v1"
    output = BASE / pid / "relaxed_v1"

    if output.exists():
        raise FileExistsError(
            f"Refusing overwrite: {output}"
        )

    records = read_csv(source / "manifest.csv")

    expected_names = [
        f"candidate_{i:02d}"
        for i in range(1, expected_count + 1)
    ]

    if (
        len(records) != expected_count
        or [r["candidate"] for r in records] != expected_names
    ):
        raise ValueError(
            f"Candidate manifest mismatch: {pid}"
        )

    inputs = []
    signature = None

    # Validate every input before doing any calculations.
    for record in records:
        name = record["candidate"]

        path = source / name / "linear.pdb"
        xyz_path = source / name / "linear.xyz"

        if (
            record["peptide_id"] != pid
            or record["sequence"] != sequence
            or int(record["charge"]) != charge
            or int(record["multiplicity"]) != 1
            or sha(path) != record["linear_pdb_sha256"]
            or sha(xyz_path) != record["linear_xyz_sha256"]
        ):
            raise ValueError(
                f"Input provenance mismatch: {pid}/{name}"
            )

        pdb = PDBFile(str(path))
        topology = pdb.topology

        current_signature = topology_signature(topology)

        if signature is None:
            signature = current_signature
        elif current_signature != signature:
            raise ValueError(
                f"Topology differs: {pid}/{name}"
            )

        residues = list(topology.residues())
        atoms = list(topology.atoms())

        actual_sequence = "".join(
            AA3[r.name] for r in residues
        )

        if (
            len(list(topology.chains())) != 1
            or actual_sequence != sequence
            or len(residues) != len(sequence)
            or len(atoms) != int(record["natoms"])
        ):
            raise ValueError(
                f"Sequence/atom mismatch: {pid}/{name}"
            )

        elements, xyz_positions = read_xyz(xyz_path)

        if elements != [
            a.element.symbol for a in atoms
        ]:
            raise ValueError(
                f"XYZ atom order mismatch: {pid}/{name}"
            )

        pdb_positions = np.asarray(
            pdb.positions.value_in_unit(unit.angstrom),
            dtype=float,
        )

        if float(
            np.linalg.norm(
                xyz_positions - pdb_positions,
                axis=1,
            ).max()
        ) > 0.015:
            raise ValueError(
                f"PDB/XYZ geometry differs: {pid}/{name}"
            )

        checker = make_geometry_checker(topology)

        start_nm = pdb_positions / 10.0
        geometry = checker(start_nm)

        if not geometry[-1]:
            raise ValueError(
                f"Initial geometry QC failed: {pid}/{name}"
            )

        if all_atom_minimum(start_nm) < 0.55:
            raise ValueError(
                f"Initial atomic overlap: {pid}/{name}"
            )

        bonded_ok, reason = bond_check(
            topology, start_nm
        )

        if not bonded_ok:
            raise ValueError(
                f"Initial bond QC failed: {pid}/{name}: {reason}"
            )

        inputs.append((name, path, pdb))

    topology = inputs[0][2].topology
    atoms = list(topology.atoms())
    geometry_checker = make_geometry_checker(topology)

    forcefield = ForceField(
        "amber14-all.xml",
        "implicit/gbn2.xml",
    )

    system = forcefield.createSystem(
        topology,
        nonbondedMethod=NoCutoff,
        constraints=None,
    )

    nb = [
        force for force in system.getForces()
        if isinstance(force, NonbondedForce)
    ]

    if (
        len(nb) != 1
        or nb[0].getNumParticles() != len(atoms)
    ):
        raise ValueError("Unexpected AMBER NonbondedForce")

    ff_charge = sum(
        nb[0].getParticleParameters(i)[0].value_in_unit(
            unit.elementary_charge
        )
        for i in range(len(atoms))
    )

    if abs(ff_charge - charge) > 0.01:
        raise ValueError(
            f"Force-field charge mismatch: "
            f"{ff_charge:.4f} versus {charge}"
        )

    print(f"PEPTIDE {pid}", flush=True)
    print(f"Sequence: {sequence}", flush=True)
    print(f"Candidates: {expected_count}", flush=True)
    print(f"Atoms: {len(atoms)}", flush=True)
    print(f"AMBER charge: {ff_charge:.4f}", flush=True)
    print(
        "Force field: amber14-all + implicit/gbn2",
        flush=True,
    )

    # All inputs validated; begin the new calculation.
    output.mkdir(parents=True, exist_ok=False)

    integrator = VerletIntegrator(
        0.001 * unit.picoseconds
    )

    context = Context(
        system,
        integrator,
        Platform.getPlatformByName("CPU"),
        {"Threads": "2"},
    )

    results = []

    try:
        for name, path, pdb in inputs:
            print(
                f"\n===== {pid}/{name} =====",
                flush=True,
            )

            row = {
                "peptide_id": pid,
                "candidate": name,
                "source_pdb_sha256": sha(path),
                "relaxed_pdb_sha256": "",
                "relaxed_xyz_sha256": "",
                "initial_energy_kjmol": "",
                "final_energy_kjmol": "",
                "rms_force_kjmol_nm": "",
                "terminal_nc_angstrom": "",
                "terminal_oxygen_n_min_angstrom": "",
                "minimum_nonbonded_heavy_angstrom": "",
                "min_all_atom_angstrom": "",
                "terminal_co_min_angstrom": "",
                "terminal_co_max_angstrom": "",
                "ff_total_charge": f"{ff_charge:.4f}",
                "geometry_pass": "False",
                "force_pass": "False",
                "bond_pass": "False",
                "accepted": "False",
                "error": "",
            }

            folder = output / name
            folder.mkdir(exist_ok=False)

            try:
                context.setPositions(pdb.positions)

                start = context.getState(getEnergy=True)

                e0 = float(
                    start.getPotentialEnergy().value_in_unit(
                        unit.kilojoule_per_mole
                    )
                )

                LocalEnergyMinimizer.minimize(
                    context,
                    tolerance=10.0,
                    maxIterations=3000,
                )

                state = context.getState(
                    getPositions=True,
                    getEnergy=True,
                    getForces=True,
                )

                e1 = float(
                    state.getPotentialEnergy().value_in_unit(
                        unit.kilojoule_per_mole
                    )
                )

                x = np.asarray(
                    state.getPositions(
                        asNumpy=True
                    ).value_in_unit(unit.nanometer),
                    dtype=float,
                )

                forces = np.asarray(
                    state.getForces(
                        asNumpy=True
                    ).value_in_unit(
                        unit.kilojoule_per_mole
                        / unit.nanometer
                    ),
                    dtype=float,
                )

                rms_force = float(
                    np.sqrt(
                        np.mean(
                            np.sum(forces ** 2, axis=1)
                        )
                    )
                )

                if (
                    not np.isfinite(x).all()
                    or not all(
                        math.isfinite(v)
                        for v in (e0, e1, rms_force)
                    )
                ):
                    raise ValueError(
                        "Non-finite OpenMM result"
                    )

                nc, oxygen_n, minimum, co_lengths, geometry_ok = (
                    geometry_checker(x)
                )

                all_min = all_atom_minimum(x)
                bonded_ok, bond_reason = bond_check(
                    topology, x
                )

                geometry_ok = (
                    geometry_ok and all_min >= 0.55
                )

                force_ok = rms_force <= 10.0

                accepted = (
                    geometry_ok
                    and force_ok
                    and bonded_ok
                )

                relaxed_pdb = folder / "linear_relaxed.pdb"
                relaxed_xyz = folder / "linear_relaxed.xyz"

                with relaxed_pdb.open("x") as f:
                    PDBFile.writeFile(
                        topology,
                        state.getPositions(),
                        f,
                        keepIds=True,
                    )

                with relaxed_xyz.open("x") as f:
                    f.write(
                        f"{len(atoms)}\n"
                        f"{pid} {name} OpenMM relaxed\n"
                    )

                    for atom, point in zip(atoms, x * 10):
                        f.write(
                            f"{atom.element.symbol} "
                            f"{point[0]:.8f} "
                            f"{point[1]:.8f} "
                            f"{point[2]:.8f}\n"
                        )

                row.update({
                    "relaxed_pdb_sha256": sha(relaxed_pdb),
                    "relaxed_xyz_sha256": sha(relaxed_xyz),
                    "initial_energy_kjmol": f"{e0:.6f}",
                    "final_energy_kjmol": f"{e1:.6f}",
                    "rms_force_kjmol_nm": f"{rms_force:.6f}",
                    "terminal_nc_angstrom": f"{nc:.4f}",
                    "terminal_oxygen_n_min_angstrom":
                        f"{oxygen_n:.4f}",
                    "minimum_nonbonded_heavy_angstrom":
                        f"{minimum:.4f}",
                    "min_all_atom_angstrom": f"{all_min:.4f}",
                    "terminal_co_min_angstrom":
                        f"{min(co_lengths):.4f}",
                    "terminal_co_max_angstrom":
                        f"{max(co_lengths):.4f}",
                    "geometry_pass": str(geometry_ok),
                    "force_pass": str(force_ok),
                    "bond_pass": str(bonded_ok),
                    "accepted": str(accepted),
                    "error": (
                        bond_reason if not bonded_ok else ""
                    ),
                })

                print(
                    f"Energy: {e0:.2f} -> {e1:.2f} kJ/mol",
                    flush=True,
                )
                print(
                    f"RMS force: {rms_force:.3f} kJ/mol/nm",
                    flush=True,
                )
                print(
                    f"N-C={nc:.3f} Å; "
                    f"N-O={oxygen_n:.3f} Å; "
                    f"min-heavy={minimum:.3f} Å",
                    flush=True,
                )
                print(
                    f"ACCEPTED: {accepted}",
                    flush=True,
                )

            except Exception as exc:
                row["error"] = str(exc)

                (folder / "FAILED_REASON.txt").write_text(
                    str(exc) + "\n"
                )

                print(
                    f"FAILED {name}: {exc}",
                    flush=True,
                )

            results.append(row)

    finally:
        del context
        del integrator

    manifest = output / "relaxation_manifest.csv"

    with manifest.open(
        "x", newline="", encoding="utf-8"
    ) as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(results[0]),
        )
        writer.writeheader()
        writer.writerows(results)

    accepted_count = sum(
        r["accepted"] == "True"
        for r in results
    )

    print("\n===== OPENMM SUMMARY =====")
    print(f"Peptide: {pid}")
    print(f"Accepted: {accepted_count}/{len(results)}")
    print(f"Manifest: {manifest}")
    print(f"SHA256: {sha(manifest)}")

    if accepted_count == 0:
        raise RuntimeError(
            f"No acceptable relaxed conformers: {pid}"
        )

    (output / "OPENMM_ACCEPTED").touch()

    print(f"OPENMM RELAXATION PASS: {pid}")

    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--index", required=True, type=int)
    args = parser.parse_args()

    if args.index not in range(3):
        parser.error("--index must be 0, 1 or 2")

    sys.exit(run(IDS[args.index]))
