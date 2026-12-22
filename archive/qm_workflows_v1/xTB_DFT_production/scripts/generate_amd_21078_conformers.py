#!/usr/bin/env python3
"""Generate five clash-screened linear conformers for dbaasps_21078."""

import csv
import hashlib
from itertools import product
from pathlib import Path

import numpy as np
from pdbfixer import PDBFixer
from openmm import Vec3, unit
from openmm.app import PDBFile

PROJECT = Path("/data/users/dwalker/Research-Project")
SOURCE = Path(
    "/data/users/dwalker/alphafold3/output/"
    "msa_free_batches/batch_0050/dbaasps_21078/"
    "dbaasps_21078_model.cif"
)
OUT = PROJECT / (
    "data/qm/msa_free/conformer_recovery/"
    "dbaasps_21078/linear_v1"
)

if OUT.exists():
    raise FileExistsError(f"Refusing to overwrite: {OUT}")

fixer = PDBFixer(filename=str(SOURCE))
fixer.findMissingResidues()
fixer.missingResidues = {}
fixer.findNonstandardResidues()

if fixer.nonstandardResidues:
    raise RuntimeError("Unexpected nonstandard residues")

fixer.removeHeterogens(False)
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens(7.4)

top = fixer.topology
atoms = list(top.atoms())
residues = list(top.residues())
original = np.array(
    fixer.positions.value_in_unit(unit.nanometer),
    dtype=float,
)

assert len(residues) == 16
assert len(atoms) == 305

def atom_index(residue_number, name):
    return next(
        a.index for a in residues[residue_number].atoms()
        if a.name == name
    )

adj = {a.index: set() for a in atoms}
for a, b in top.bonds():
    adj[a.index].add(b.index)
    adj[b.index].add(a.index)

first_n = atom_index(0, "N")
last_c = atom_index(15, "C")
last_oxt = atom_index(15, "OXT")

assert last_c not in adj[first_n], "Unexpected terminal bond"

def moving_side(a, b):
    """Find downstream atoms after cutting a noncyclic bond."""
    assert b in adj[a]
    seen = {b}
    stack = [b]

    while stack:
        u = stack.pop()
        for v in adj[u]:
            if {u, v} == {a, b}:
                continue
            if v not in seen:
                seen.add(v)
                stack.append(v)

    if a in seen:
        raise RuntimeError("Rotation would break a ring")

    return np.array(sorted(seen), dtype=int)

# Psi(Trp14), Psi(Val15), Phi(Arg16).
axes = [
    (atom_index(13, "CA"), atom_index(13, "C")),
    (atom_index(14, "CA"), atom_index(14, "C")),
    (atom_index(15, "N"), atom_index(15, "CA")),
]
moving = [moving_side(a, b) for a, b in axes]

def rotate(x, a, b, indices, degrees):
    out = x.copy()
    origin = out[a].copy()
    direction = out[b] - origin
    direction /= np.linalg.norm(direction)

    theta = np.deg2rad(degrees)
    v = out[indices] - origin

    out[indices] = origin + (
        v * np.cos(theta)
        + np.cross(direction, v) * np.sin(theta)
        + np.outer(v @ direction, direction)
        * (1 - np.cos(theta))
    )
    return out

# Only evaluate heavy-atom pairs separated by >2 bonds.
heavy = [
    a.index for a in atoms
    if a.element.symbol != "H"
]

pairs = []
for k, i in enumerate(heavy):
    excluded = {i} | adj[i]
    for neighbor in adj[i]:
        excluded.update(adj[neighbor])
    for j in heavy[k + 1:]:
        if j not in excluded:
            pairs.append((i, j))

pi = np.array([p[0] for p in pairs], dtype=int)
pj = np.array([p[1] for p in pairs], dtype=int)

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

    terminal_distance = (
        np.linalg.norm(x[first_n] - x[last_c]) * 10
    )

    # Approximate location where the AMD nitrogen would go.
    direction = x[last_oxt] - x[last_c]
    direction /= np.linalg.norm(direction)
    proposed_amide_n = x[last_c] + 0.133 * direction

    other_heavy = [i for i in heavy if i not in (last_c, last_oxt)]
    amide_clearance = (
        np.linalg.norm(
            x[other_heavy] - proposed_amide_n,
            axis=1
        ).min() * 10
    )

    min_nonbonded = (
        np.linalg.norm(x[pi] - x[pj], axis=1).min() * 10
    )

    if (
        terminal_distance >= 3.0
        and amide_clearance >= 1.6
        and min_nonbonded >= 1.35
    ):
        valid.append((
            offsets,
            terminal_distance,
            amide_clearance,
            min_nonbonded,
            x,
        ))

# Prefer good clearance while retaining different torsions.
valid.sort(
    key=lambda r: (
        -min(r[3], 3.0),
        -min(r[2], 3.0),
        sum(abs(a) for a in r[0]),
    )
)

chosen = []

def angular_distance(a, b):
    return sum(
        abs((x - y + 180) % 360 - 180)
        for x, y in zip(a, b)
    )

for candidate in valid:
    if all(
        angular_distance(candidate[0], c[0]) >= 120
        for c in chosen
    ):
        chosen.append(candidate)
    if len(chosen) == 5:
        break

print("Screened torsion combinations:", len(angles) ** 3 - 1)
print("Passing initial geometry screen:", len(valid))

if len(chosen) != 5:
    raise RuntimeError(
        "Could not find five sufficiently distinct candidates; "
        "no output written."
    )

OUT.mkdir(parents=True, exist_ok=False)

with (OUT / "manifest.csv").open(
    "x", newline=""
) as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow([
        "candidate", "psi_trp14_delta", "psi_val15_delta",
        "phi_arg16_delta", "terminal_nc_angstrom",
        "proposed_amide_n_clearance_angstrom",
        "minimum_nonbonded_heavy_angstrom",
        "source_af3_sha256",
    ])

    source_hash = hashlib.sha256(
        SOURCE.read_bytes()
    ).hexdigest()

    for number, (offsets, dnc, clearance, mind, x) in enumerate(
        chosen, 1
    ):
        name = f"candidate_{number:02d}"
        folder = OUT / name
        folder.mkdir()

        positions = unit.Quantity(
            [Vec3(*map(float, point)) for point in x],
            unit.nanometer,
        )

        with (folder / "linear.pdb").open("x") as pdb:
            PDBFile.writeFile(
                top, positions, pdb, keepIds=True
            )

        with (folder / "linear.xyz").open("x") as xyz:
            xyz.write(f"{len(atoms)}\n")
            xyz.write(
                f"dbaasps_21078 linear precursor {name}\n"
            )
            for atom, point in zip(atoms, x * 10):
                xyz.write(
                    f"{atom.element.symbol} "
                    f"{point[0]:.8f} "
                    f"{point[1]:.8f} "
                    f"{point[2]:.8f}\n"
                )

        writer.writerow([
            name, *offsets,
            f"{dnc:.4f}",
            f"{clearance:.4f}",
            f"{mind:.4f}",
            source_hash,
        ])

        print(
            f"{name}: torsions={offsets} "
            f"N-C={dnc:.2f} Å "
            f"AMD-clearance={clearance:.2f} Å "
            f"min-heavy={mind:.2f} Å"
        )

print("\nCONFORMER GENERATION PASS")
print("Output:", OUT)
