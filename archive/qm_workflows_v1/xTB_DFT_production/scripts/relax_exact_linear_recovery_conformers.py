#!/usr/bin/env python3
"""OpenMM relaxation of standard linear terminal-overlap recovery conformers.

Preserves unmodified N/C termini, including O and OXT.
Does not modify original conformers or overwrite existing output.
"""

import argparse
import csv
import hashlib
import math
from pathlib import Path

import numpy as np

from openmm import (
    Context, LocalEnergyMinimizer, NonbondedForce,
    Platform, VerletIntegrator, unit,
)
from openmm.app import ForceField, NoCutoff, PDBFile


ROOT = Path("/data/users/dwalker/Research-Project")

BATCH = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exact_terminal_overlap_batch_v1_manifest.csv"
)

DATA_ROOT = ROOT / "data/qm/msa_free/exact_linear_recovery"

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
    "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def topology_signature(topology):
    atoms = tuple(
        (a.index, a.name, a.element.symbol, a.residue.index)
        for a in topology.atoms()
    )

    bonds = frozenset(
        tuple(sorted((a.index, b.index)))
        for a, b in topology.bonds()
    )

    residues = tuple(
        (r.index, r.name) for r in topology.residues()
    )

    return atoms, bonds, residues


def make_geometry_checker(topology):
    atoms = list(topology.atoms())
    residues = list(topology.residues())

    def index(residue_number, name):
        hits = [
            atom.index
            for atom in residues[residue_number].atoms()
            if atom.name == name
        ]
        if len(hits) != 1:
            raise ValueError(
                f"Expected one {name} in residue {residue_number}"
            )
        return hits[0]

    first_n = index(0, "N")
    last_c = index(-1, "C")
    last_o = index(-1, "O")
    last_oxt = index(-1, "OXT")

    adjacency = {a.index: set() for a in atoms}

    for a, b in topology.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    if first_n in adjacency[last_c]:
        raise ValueError("Unexpected head-to-tail bond")

    for oxygen in (last_o, last_oxt):
        if oxygen not in adjacency[last_c]:
            raise ValueError("C-terminal carboxyl connectivity invalid")

    heavy = [
        a.index for a in atoms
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

    def check(x):
        nc = float(
            np.linalg.norm(x[first_n] - x[last_c]) * 10
        )

        oxygen_n = min(
            float(np.linalg.norm(x[first_n] - x[o]) * 10)
            for o in (last_o, last_oxt)
        )

        min_heavy = float(
            np.linalg.norm(x[pi] - x[pj], axis=1).min() * 10
        )

        co_lengths = [
            float(np.linalg.norm(x[last_c] - x[o]) * 10)
            for o in (last_o, last_oxt)
        ]

        geometry_pass = (
            nc >= 3.0
            and oxygen_n >= 2.3
            and min_heavy >= 1.35
            and all(1.10 <= d <= 1.55 for d in co_lengths)
        )

        return nc, oxygen_n, min_heavy, co_lengths, geometry_pass

    return check


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--peptide-id", required=True)
    args = parser.parse_args()

    pid = args.peptide_id

    cohort = read_rows(BATCH)
    matches = [row for row in cohort if row["peptide_id"] == pid]

    if len(cohort) != 14 or len(matches) != 1:
        raise ValueError("Invalid recovery cohort or peptide ID")

    metadata = matches[0]

    source = DATA_ROOT / pid / "linear_v1"
    output = DATA_ROOT / pid / "linear_relaxed_v1"

    if output.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing output: {output}"
        )

    entries = read_rows(source / "manifest.csv")

    expected_count = 3 if pid == "dbaasps_9329" else 5

    names = [
        f"candidate_{i:02d}"
        for i in range(1, expected_count + 1)
    ]

    if (
        len(entries) != expected_count
        or [r["candidate"] for r in entries] != names
        or any(r["peptide_id"] != pid for r in entries)
    ):
        raise ValueError("Candidate manifest mismatch")

    cif = Path(metadata["af3_model_cif"])

    if not cif.is_absolute():
        cif = ROOT / cif

    expected_af3_sha = metadata["original_af3_sha256"]

    if digest(cif) != expected_af3_sha:
        raise ValueError("Original AF3 SHA-256 mismatch")

    inputs = []

    for row in entries:
        if row["source_af3_sha256"] != expected_af3_sha:
            raise ValueError("Candidate AF3 provenance mismatch")

        candidate = row["candidate"]
        path = source / candidate / "linear.pdb"

        if digest(path) != row["candidate_pdb_sha256"]:
            raise ValueError(
                f"Candidate PDB checksum mismatch: {candidate}"
            )

        inputs.append((candidate, path, PDBFile(str(path))))

    reference = inputs[0][2]
    top = reference.topology
    signature = topology_signature(top)

    for candidate, path, pdb in inputs[1:]:
        if topology_signature(pdb.topology) != signature:
            raise ValueError(
                f"Topology mismatch: {candidate}"
            )

    residues = list(top.residues())
    atoms = list(top.atoms())

    sequence = "".join(AA3[r.name] for r in residues)

    if (
        sequence != metadata["sequence"]
        or len(residues) != int(metadata["length"])
    ):
        raise ValueError("Peptide sequence or length mismatch")

    geometry_check = make_geometry_checker(top)

    ff = ForceField(
        "amber14-all.xml",
        "implicit/gbn2.xml",
    )

    system = ff.createSystem(
        top,
        nonbondedMethod=NoCutoff,
        constraints=None,
    )

    # Validate actual force-field charge, not just the input label.
    nb_forces = [
        force for force in system.getForces()
        if isinstance(force, NonbondedForce)
    ]

    if len(nb_forces) != 1:
        raise RuntimeError("Expected exactly one NonbondedForce")

    nb = nb_forces[0]

    if nb.getNumParticles() != len(atoms):
        raise RuntimeError("Force-field particle count mismatch")

    ff_charge = sum(
        nb.getParticleParameters(i)[0].value_in_unit(
            unit.elementary_charge
        )
        for i in range(nb.getNumParticles())
    )

    expected_charge = int(metadata["charge"])

    if abs(ff_charge - expected_charge) > 0.01:
        raise RuntimeError(
            f"Formal charge mismatch: AMBER={ff_charge:.4f}, "
            f"manifest={expected_charge}"
        )

    platform = Platform.getPlatformByName("CPU")
    integrator = VerletIntegrator(0.001 * unit.picoseconds)

    context = Context(
        system,
        integrator,
        platform,
        {"Threads": "2"},
    )

    print(f"Peptide: {pid}", flush=True)
    print(f"Sequence: {sequence}", flush=True)
    print(f"Candidates: {len(inputs)}", flush=True)
    print(f"Atoms: {len(atoms)}", flush=True)
    print(f"AMBER charge: {ff_charge:.4f}", flush=True)
    print("Force field: amber14-all + implicit/gbn2", flush=True)

    results = []

    # All inputs have passed validation before output creation.
    output.mkdir(parents=True, exist_ok=False)

    for candidate, source_pdb, pdb in inputs:
        print(f"\n===== {candidate} =====", flush=True)

        context.setPositions(pdb.positions)

        initial_state = context.getState(getEnergy=True)

        e0 = float(
            initial_state.getPotentialEnergy().value_in_unit(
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
            state.getPositions(asNumpy=True).value_in_unit(
                unit.nanometer
            ),
            dtype=float,
        )

        forces = np.asarray(
            state.getForces(asNumpy=True).value_in_unit(
                unit.kilojoule_per_mole / unit.nanometer
            ),
            dtype=float,
        )

        rms_force = float(
            np.sqrt(np.mean(np.sum(forces ** 2, axis=1)))
        )

        if (
            not np.isfinite(x).all()
            or not all(
                math.isfinite(v)
                for v in (e0, e1, rms_force)
            )
        ):
            raise RuntimeError(
                f"Non-finite relaxation result: {candidate}"
            )

        nc, oxygen_n, min_heavy, co_lengths, geometry_pass = (
            geometry_check(x)
        )

        force_pass = rms_force <= 10.0
        accepted = geometry_pass and force_pass

        folder = output / candidate
        folder.mkdir(exist_ok=False)

        relaxed_pdb = folder / "linear_relaxed.pdb"

        with relaxed_pdb.open("x") as handle:
            PDBFile.writeFile(
                top,
                state.getPositions(),
                handle,
                keepIds=True,
            )

        relaxed_xyz = folder / "linear_relaxed.xyz"

        with relaxed_xyz.open("x") as handle:
            handle.write(
                f"{len(atoms)}\n"
                f"{pid} {candidate} OpenMM relaxed\n"
            )

            for atom, point in zip(atoms, x * 10):
                handle.write(
                    f"{atom.element.symbol} "
                    f"{point[0]:.8f} "
                    f"{point[1]:.8f} "
                    f"{point[2]:.8f}\n"
                )

        results.append({
            "peptide_id": pid,
            "candidate": candidate,
            "source_pdb_sha256": digest(source_pdb),
            "relaxed_pdb_sha256": digest(relaxed_pdb),
            "relaxed_xyz_sha256": digest(relaxed_xyz),
            "initial_energy_kjmol": f"{e0:.6f}",
            "final_energy_kjmol": f"{e1:.6f}",
            "rms_force_kjmol_nm": f"{rms_force:.6f}",
            "terminal_nc_angstrom": f"{nc:.4f}",
            "terminal_oxygen_n_min_angstrom": f"{oxygen_n:.4f}",
            "minimum_nonbonded_heavy_angstrom": f"{min_heavy:.4f}",
            "terminal_co_min_angstrom": f"{min(co_lengths):.4f}",
            "terminal_co_max_angstrom": f"{max(co_lengths):.4f}",
            "ff_total_charge": f"{ff_charge:.4f}",
            "geometry_pass": str(geometry_pass),
            "force_pass": str(force_pass),
            "accepted": str(accepted),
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
            f"O-N={oxygen_n:.3f} Å; "
            f"min-heavy={min_heavy:.3f} Å",
            flush=True,
        )

        print(f"ACCEPTED: {accepted}", flush=True)

    manifest = output / "relaxation_manifest.csv"

    with manifest.open("x", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(results[0]),
        )
        writer.writeheader()
        writer.writerows(results)

    accepted_count = sum(
        row["accepted"] == "True"
        for row in results
    )

    print("\n===== RELAXATION FINISHED =====", flush=True)
    print(
        f"Accepted: {accepted_count}/{len(results)}",
        flush=True,
    )
    print(f"Output: {output}", flush=True)

    if accepted_count == 0:
        raise RuntimeError(
            "No geometries passed QC; inspect relaxation manifest"
        )


if __name__ == "__main__":
    main()
