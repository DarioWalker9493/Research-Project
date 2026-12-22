#!/usr/bin/env python3
"""Relax five linear dbaasps_21078 conformers before terminal amidation."""

import csv
import hashlib
import math
from pathlib import Path

import numpy as np
from openmm import Context, LocalEnergyMinimizer, Platform, VerletIntegrator, unit
from openmm.app import ForceField, NoCutoff, PDBFile

PROJECT = Path("/data/users/dwalker/Research-Project")
BASE = PROJECT / "data/qm/msa_free/conformer_recovery/dbaasps_21078"
SOURCE = BASE / "linear_v1"
OUTPUT = BASE / "linear_relaxed_v1"

names = [f"candidate_{i:02d}" for i in range(1, 6)]

if OUTPUT.exists():
    raise FileExistsError(f"Refusing to overwrite: {OUTPUT}")

if not (SOURCE / "manifest.csv").is_file():
    raise FileNotFoundError("Source manifest missing")

source_data = []
for name in names:
    path = SOURCE / name / "linear.pdb"
    if not path.is_file():
        raise FileNotFoundError(path)
    source_data.append((name, path, PDBFile(str(path))))

reference = source_data[0][2]
top = reference.topology
atoms = list(top.atoms())
residues = list(top.residues())

assert len(residues) == 16
assert len(atoms) == 305

def signature(pdb):
    return [
        (a.name, a.element.symbol, a.residue.index)
        for a in pdb.topology.atoms()
    ]

def bonds(pdb):
    return {
        tuple(sorted((a.index, b.index)))
        for a, b in pdb.topology.bonds()
    }

for name, _, pdb in source_data:
    assert signature(pdb) == signature(reference), name
    assert bonds(pdb) == bonds(reference), name

def atom_index(residue, name):
    return next(
        a.index for a in residues[residue].atoms()
        if a.name == name
    )

first_n = atom_index(0, "N")
last_c = atom_index(15, "C")
last_oxt = atom_index(15, "OXT")

bond_set = bonds(reference)
assert tuple(sorted((first_n, last_c))) not in bond_set

adj = {a.index: set() for a in atoms}
for a, b in top.bonds():
    adj[a.index].add(b.index)
    adj[b.index].add(a.index)

heavy = [
    a.index for a in atoms
    if a.element.symbol != "H"
]

pairs = []
for k, i in enumerate(heavy):
    excluded = {i} | adj[i]
    for j in adj[i]:
        excluded.update(adj[j])
    for j in heavy[k+1:]:
        if j not in excluded:
            pairs.append((i, j))

pi = np.array([i for i, j in pairs])
pj = np.array([j for i, j in pairs])

other_heavy = np.array([
    i for i in heavy
    if i not in (last_c, last_oxt)
])

def geometry(x):
    terminal_nc = np.linalg.norm(
        x[first_n] - x[last_c]
    ) * 10

    direction = x[last_oxt] - x[last_c]
    norm = np.linalg.norm(direction)
    assert norm > 0
    direction /= norm

    proposed_n = x[last_c] + 0.133 * direction

    clearance = np.linalg.norm(
        x[other_heavy] - proposed_n,
        axis=1
    ).min() * 10

    min_heavy = np.linalg.norm(
        x[pi] - x[pj],
        axis=1
    ).min() * 10

    return terminal_nc, clearance, min_heavy

ff = ForceField("amber14-all.xml", "implicit/gbn2.xml")
system = ff.createSystem(
    top,
    nonbondedMethod=NoCutoff,
    constraints=None
)

platform = Platform.getPlatformByName("CPU")
integrator = VerletIntegrator(0.001 * unit.picoseconds)
context = Context(
    system, integrator, platform, {"Threads": "2"}
)

print("===== OPENMM RELAXATION =====", flush=True)
print("Peptide: dbaasps_21078", flush=True)
print("Atoms:", len(atoms), flush=True)
print("Platform:", platform.getName(), flush=True)

OUTPUT.mkdir(parents=True, exist_ok=False)

results = []

for name, path, pdb in source_data:
    print(f"\n===== {name} =====", flush=True)

    context.setPositions(pdb.positions)

    initial = context.getState(getEnergy=True)
    e0 = initial.getPotentialEnergy().value_in_unit(
        unit.kilojoule_per_mole
    )

    LocalEnergyMinimizer.minimize(
        context,
        tolerance=10.0,
        maxIterations=3000
    )

    state = context.getState(
        getPositions=True,
        getEnergy=True,
        getForces=True
    )

    e1 = state.getPotentialEnergy().value_in_unit(
        unit.kilojoule_per_mole
    )

    x = np.array(
        state.getPositions(asNumpy=True).value_in_unit(
            unit.nanometer
        )
    )

    forces = np.array(
        state.getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole / unit.nanometer
        )
    )

    rms_force = float(np.sqrt(np.mean(np.sum(forces**2, axis=1))))
    nc, clearance, min_heavy = geometry(x)

    assert np.isfinite(x).all()
    assert all(math.isfinite(v) for v in
               (e0, e1, rms_force, nc, clearance, min_heavy))

    geom_pass = (
        nc >= 3.0
        and clearance >= 1.6
        and min_heavy >= 1.35
    )

    force_pass = rms_force <= 10.0
    accepted = geom_pass and force_pass

    folder = OUTPUT / name
    folder.mkdir()

    with (folder / "linear_relaxed.pdb").open("x") as f:
        PDBFile.writeFile(
            top, state.getPositions(), f, keepIds=True
        )

    with (folder / "linear_relaxed.xyz").open("x") as f:
        f.write(f"{len(atoms)}\n")
        f.write(f"dbaasps_21078 {name} OpenMM-relaxed linear\n")

        for atom, coord in zip(atoms, x * 10):
            f.write(
                f"{atom.element.symbol} "
                f"{coord[0]:.8f} "
                f"{coord[1]:.8f} "
                f"{coord[2]:.8f}\n"
            )

    results.append({
        "candidate": name,
        "source_pdb_sha256": hashlib.sha256(
            path.read_bytes()
        ).hexdigest(),
        "initial_energy_kjmol": f"{e0:.6f}",
        "final_energy_kjmol": f"{e1:.6f}",
        "rms_force_kjmol_nm": f"{rms_force:.4f}",
        "terminal_nc_angstrom": f"{nc:.4f}",
        "amide_n_clearance_angstrom": f"{clearance:.4f}",
        "min_nonbonded_heavy_angstrom": f"{min_heavy:.4f}",
        "geometry_pass": geom_pass,
        "force_pass": force_pass,
        "accepted": accepted,
    })

    print(f"Energy: {e0:.2f} -> {e1:.2f} kJ/mol", flush=True)
    print(f"RMS force: {rms_force:.3f} kJ/mol/nm", flush=True)
    print(f"Terminal N-C: {nc:.3f} Å", flush=True)
    print(f"Proposed AMD-N clearance: {clearance:.3f} Å", flush=True)
    print(f"Min nonbonded heavy: {min_heavy:.3f} Å", flush=True)
    print(f"ACCEPTED: {accepted}", flush=True)

with (OUTPUT / "relaxation_manifest.csv").open("x", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=list(results[0]),
        lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(results)

print("\n===== RELAXATION FINISHED =====", flush=True)
print("Accepted:", sum(r["accepted"] for r in results), "/5", flush=True)
print("Output:", OUTPUT, flush=True)
