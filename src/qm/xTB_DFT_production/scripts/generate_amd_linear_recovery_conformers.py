#!/usr/bin/env python3
"""Generate clash-screened linear AF3 conformers for AMD-only peptides.

Do not run on a login node. Uses the original AF3 model, never other samples.
Each output version is immutable; no existing results are overwritten.
"""

import argparse
import csv
import hashlib
from itertools import product
from pathlib import Path

import numpy as np
from pdbfixer import PDBFixer
from openmm import Vec3, unit
from openmm.app import PDBFile

PROJECT = Path('/data/users/dwalker/Research-Project')
MANIFEST = PROJECT / 'src/qm/xTB_DFT_production/manifests/terminal_amd_only_manifest.csv'
OUT_ROOT = PROJECT / 'data/qm/msa_free/conformer_recovery'

ONE_LETTER = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
}


def get_metadata(peptide_id):
    with MANIFEST.open(newline='') as handle:
        matches = [r for r in csv.DictReader(handle)
                   if r['peptide_id'] == peptide_id]
    if len(matches) != 1:
        raise ValueError(f'Expected one AMD-only manifest row for {peptide_id}; got {len(matches)}')
    return matches[0]


def moving_side(adjacency, a, b):
    """Atoms downstream of a->b after virtually cutting an acyclic bond."""
    if b not in adjacency[a]:
        raise ValueError(f'Rotation axis {a}-{b} is not a bond')
    visited = {b}
    stack = [b]
    while stack:
        u = stack.pop()
        for v in adjacency[u]:
            if {u, v} == {a, b}:
                continue
            if v not in visited:
                visited.add(v)
                stack.append(v)
    if a in visited:
        raise ValueError('Rotation axis belongs to a ring; cannot use linear torsion recovery')
    return np.array(sorted(visited), dtype=int)


def rotate(x, a, b, indices, degrees):
    out = x.copy()
    origin = out[a].copy()
    direction = out[b] - origin
    norm = np.linalg.norm(direction)
    if norm < 1e-8:
        raise ValueError('Degenerate torsion axis')
    direction /= norm
    theta = np.deg2rad(degrees)
    v = out[indices] - origin
    out[indices] = origin + (
        v * np.cos(theta)
        + np.cross(direction, v) * np.sin(theta)
        + np.outer(v @ direction, direction) * (1 - np.cos(theta))
    )
    return out


def angular_distance(first, second):
    return sum(abs((a-b+180) % 360 - 180) for a, b in zip(first, second))


def run(peptide_id, version, n_candidates):
    metadata = get_metadata(peptide_id)
    cif = Path(metadata['af3_model_cif'])
    if not cif.is_absolute():
        cif = PROJECT / cif
    if not cif.is_file():
        raise FileNotFoundError(cif)

    dest = OUT_ROOT / peptide_id / version
    if dest.exists():
        raise FileExistsError(f'Refusing to overwrite existing output: {dest}')

    fixer = PDBFixer(filename=str(cif))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    if fixer.nonstandardResidues:
        raise ValueError('Nonstandard residues require separate chemistry workflow')
    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    topology = fixer.topology
    atoms = list(topology.atoms())
    residues = list(topology.residues())
    chains = list(topology.chains())
    sequence = ''.join(ONE_LETTER.get(r.name, '?') for r in residues)
    if len(chains) != 1 or sequence != metadata['sequence']:
        raise ValueError(f'Backbone identity mismatch: chains={len(chains)}, sequence={sequence}')
    if len(residues) != int(metadata['length']) or len(residues) < 4:
        raise ValueError('Invalid residue count for three-torsion recovery')

    original = np.asarray(fixer.positions.value_in_unit(unit.nanometer), dtype=float)
    if original.shape != (len(atoms), 3) or not np.isfinite(original).all():
        raise ValueError('Invalid atomic coordinates')

    def atom_index(residue_index, name):
        matches = [a.index for a in residues[residue_index].atoms() if a.name == name]
        if len(matches) != 1:
            raise ValueError(f'Expected unique {name} at residue {residue_index+1}')
        return matches[0]

    first_n = atom_index(0, 'N')
    last_c = atom_index(-1, 'C')
    last_oxt = atom_index(-1, 'OXT')
    adjacency = {a.index: set() for a in atoms}
    for a, b in topology.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)
    if last_c in adjacency[first_n]:
        raise ValueError('Explicit N-terminal to C-terminal covalent bond: not a linear peptide')

    n = len(residues)
    axis_spec = [
        (n-3, 'CA', 'C'),  # psi of residue n-2 (one-based)
        (n-2, 'CA', 'C'),  # psi of residue n-1
        (n-1, 'N', 'CA'), # phi of last residue
    ]
    axes = [(atom_index(i, an), atom_index(i, bn)) for i, an, bn in axis_spec]
    moving = [moving_side(adjacency, a, b) for a, b in axes]

    heavy = [a.index for a in atoms if a.element.symbol != 'H']
    pairs = []
    for k, i in enumerate(heavy):
        excluded = {i} | adjacency[i]
        for neighbor in adjacency[i]:
            excluded.update(adjacency[neighbor])
        for j in heavy[k+1:]:
            if j not in excluded:
                pairs.append((i, j))
    if not pairs:
        raise ValueError('No nonbonded heavy-atom pairs')
    pi = np.array([p[0] for p in pairs], dtype=int)
    pj = np.array([p[1] for p in pairs], dtype=int)
    other_heavy = np.array([i for i in heavy if i not in (last_c, last_oxt)], dtype=int)

    valid = []
    angles = (-120, -60, 0, 60, 120, 180)
    for offsets in product(angles, repeat=3):
        if offsets == (0, 0, 0):
            continue
        x = original.copy()
        for (a, b), indices, degrees in zip(axes, moving, offsets):
            x = rotate(x, a, b, indices, degrees)
        terminal_nc = float(np.linalg.norm(x[first_n] - x[last_c]) * 10)
        direction = x[last_oxt] - x[last_c]
        direction /= np.linalg.norm(direction)
        proposed_amide_n = x[last_c] + 0.133 * direction
        clearance = float(np.linalg.norm(x[other_heavy] - proposed_amide_n, axis=1).min() * 10)
        min_heavy = float(np.linalg.norm(x[pi] - x[pj], axis=1).min() * 10)
        if terminal_nc >= 3.0 and clearance >= 1.6 and min_heavy >= 1.35:
            valid.append((offsets, terminal_nc, clearance, min_heavy, x))

    valid.sort(key=lambda r: (-min(r[3], 3.0), -min(r[2], 3.0),
                              sum(abs(a) for a in r[0])))
    selected = []
    for candidate in valid:
        if all(angular_distance(candidate[0], other[0]) >= 120
               for other in selected):
            selected.append(candidate)
        if len(selected) == n_candidates:
            break

    print(f'Peptide: {peptide_id}; sequence: {sequence}')
    print(f'Original AF3 N-C: {np.linalg.norm(original[first_n]-original[last_c])*10:.3f} Å')
    print(f'Torsions (1-based residue, first atom, second atom): {[(i+1, a, b) for i,a,b in axis_spec]}')
    print(f'Combinations screened: {len(angles)**3-1}; passing: {len(valid)}')
    if len(selected) != n_candidates:
        raise RuntimeError(f'Only {len(selected)}/{n_candidates} distinct passing candidates; no output written')

    dest.mkdir(parents=True, exist_ok=False)
    fields = ['peptide_id', 'candidate', 'psi_n_minus_2_delta',
              'psi_n_minus_1_delta', 'phi_last_delta',
              'terminal_nc_angstrom', 'proposed_amide_n_clearance_angstrom',
              'minimum_nonbonded_heavy_angstrom', 'source_af3_sha256',
              'candidate_pdb_sha256']
    rows = []
    source_hash = hashlib.sha256(cif.read_bytes()).hexdigest()
    for number, (offsets, nc, clearance, minimum, x) in enumerate(selected, 1):
        name = f'candidate_{number:02d}'
        folder = dest / name
        folder.mkdir(exist_ok=False)
        positions = unit.Quantity([Vec3(*map(float, point)) for point in x], unit.nanometer)
        pdb_path = folder / 'linear.pdb'
        with pdb_path.open('x') as handle:
            PDBFile.writeFile(topology, positions, handle, keepIds=True)
        with (folder / 'linear.xyz').open('x') as handle:
            handle.write(f'{len(atoms)}\n{peptide_id} original AF3 linear precursor {name}\n')
            for atom, coord in zip(atoms, x*10):
                handle.write(f'{atom.element.symbol} {coord[0]:.8f} {coord[1]:.8f} {coord[2]:.8f}\n')
        rows.append(dict(zip(fields, [peptide_id, name, *offsets,
                                      f'{nc:.4f}', f'{clearance:.4f}',
                                      f'{minimum:.4f}', source_hash,
                                      hashlib.sha256(pdb_path.read_bytes()).hexdigest()])))
        print(f'{name}: rotations={offsets}, N-C={nc:.2f} Å, '
              f'AMD-N clearance={clearance:.2f} Å, min-heavy={minimum:.2f} Å')
    with (dest / 'manifest.csv').open('x', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(f'CONFORMER GENERATION PASS: {dest}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--peptide-id', required=True)
    parser.add_argument('--version', default='linear_v1')
    parser.add_argument('--candidates', type=int, default=5)
    args = parser.parse_args()
    if not 1 <= args.candidates <= 5:
        parser.error('--candidates must be between 1 and 5')
    run(args.peptide_id, args.version, args.candidates)
