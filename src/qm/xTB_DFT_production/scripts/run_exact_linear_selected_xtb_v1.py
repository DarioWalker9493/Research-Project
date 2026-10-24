#!/usr/bin/env python3
"""Recover one QC-passing GFN2-xTB structure per standard linear peptide.

Candidates ranked by OpenMM energy; later candidates are fallbacks.
Original AF3/DBAASP inputs and previous QM results are never modified.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile

from relax_exact_linear_recovery_conformers import (
    AA3,
    make_geometry_checker,
    topology_signature,
)

ROOT = Path('/data/users/dwalker/Research-Project')
ART = ROOT / 'artifacts/qm_xtb_recovery_20261009'
BATCH = ART / 'exact_terminal_overlap_batch_v1_manifest.csv'
PRIORITY = ART / 'exact_linear_xtb_candidate_priority_v1.csv'
REMAINING = ART / 'msa_free_remaining_recovery_v1.csv'
SOURCE = ROOT / 'data/qm/msa_free/exact_linear_recovery'
DEST = ROOT / 'data/qm/msa_free/xtb_recovery/exact_linear_selected_v1'
XTB = Path('/data/users/dwalker/conda-envs/research-project/bin/xtb')

MAX_SECONDS_PER_CANDIDATE = 90 * 60


def table(path: Path) -> list[dict[str, str]]:
    with path.open(newline='', encoding='utf-8') as fh:
        return list(csv.DictReader(fh))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def xyz(path: Path) -> tuple[list[str], np.ndarray]:
    """Read XYZ while enforcing valid atom count, order and coordinates."""
    lines = path.read_text(encoding='utf-8').splitlines()

    if len(lines) < 2:
        raise ValueError(f'Incomplete XYZ: {path}')

    natoms = int(lines[0].strip())
    atoms = lines[2:2 + natoms]

    if (
        natoms <= 0
        or len(atoms) != natoms
        or any(t.strip() for t in lines[2 + natoms:])
    ):
        raise ValueError(f'Unexpected XYZ atom count: {path}')

    elements, coords = [], []

    for line in atoms:
        cols = line.split()

        if len(cols) < 4:
            raise ValueError(f'Bad XYZ atom record: {path}')

        point = [float(t) for t in cols[1:4]]

        if not all(math.isfinite(v) for v in point):
            raise ValueError(f'Non-finite XYZ coordinates: {path}')

        elements.append(cols[0].capitalize())
        coords.append(point)

    return elements, np.asarray(coords, dtype=float)


def check_bond_lengths(
    topology,
    starting: np.ndarray,
    final: np.ndarray,
) -> dict:
    """Reject broken or rearranged bonds relative to input topology."""
    final_distances, shifts = [], []

    for a, b in topology.bonds():
        old = float(
            np.linalg.norm(starting[a.index] - starting[b.index])
        )
        new = float(
            np.linalg.norm(final[a.index] - final[b.index])
        )

        if not all(math.isfinite(v) for v in (old, new)):
            raise ValueError('Non-finite covalent bond length')

        if not 0.60 <= new <= 2.20 or abs(new - old) > 0.35:
            raise ValueError(
                f'Bond geometry changed: '
                f'{a.residue.index}:{a.name}-'
                f'{b.residue.index}:{b.name} '
                f'{old:.3f}->{new:.3f} Å'
            )

        final_distances.append(new)
        shifts.append(abs(new - old))

    if not shifts:
        raise ValueError('No bonds in peptide topology')

    return {
        'bond_count': len(shifts),
        'max_bond_length_change_angstrom': max(shifts),
        'final_min_bond_length_angstrom': min(final_distances),
        'final_max_bond_length_angstrom': max(final_distances),
    }


def validated_candidates(pid: str, metadata: dict) -> list[dict]:
    """Validate all candidate files before starting any QM calculation."""
    all_priority = table(PRIORITY)

    if len(all_priority) != 68:
        raise ValueError('Expected exactly 68 priority records')

    keys = [
        (r['peptide_id'], r['candidate'])
        for r in all_priority
    ]

    if len(set(keys)) != 68:
        raise ValueError('Duplicate candidate in priority inventory')

    expected_count = 3 if pid == 'dbaasps_9329' else 5

    priority = sorted(
        (r for r in all_priority if r['peptide_id'] == pid),
        key=lambda r: int(r['priority_rank']),
    )

    if (
        len(priority) != expected_count
        or [int(r['priority_rank']) for r in priority]
           != list(range(1, expected_count + 1))
    ):
        raise ValueError(f'Invalid candidate priorities: {pid}')

    relax_rows = table(
        SOURCE / pid / 'linear_relaxed_v1'
        / 'relaxation_manifest.csv'
    )

    relax = {r['candidate']: r for r in relax_rows}

    if (
        len(relax_rows) != expected_count
        or len(relax) != expected_count
    ):
        raise ValueError(f'Invalid relaxation manifest: {pid}')

    first_signature = None
    validated = []

    for item in priority:
        name = item['candidate']
        row = relax[name]

        source_dir = (
            SOURCE / pid / 'linear_relaxed_v1' / name
        )

        source_xyz = source_dir / 'linear_relaxed.xyz'
        source_pdb = source_dir / 'linear_relaxed.pdb'

        # Provenance and charge checks.
        if (
            row['peptide_id'] != pid
            or row['accepted'] != 'True'
            or row['geometry_pass'] != 'True'
            or row['force_pass'] != 'True'
            or item['xtb_status'] != 'NOT_STARTED'
            or int(item['charge']) != int(metadata['charge'])
            or int(item['multiplicity'])
               != int(metadata['multiplicity'])
            or abs(
                float(row['ff_total_charge'])
                - int(metadata['charge'])
            ) > 0.01
            or sha(source_xyz) != row['relaxed_xyz_sha256']
            or sha(source_xyz) != item['start_sha256']
            or sha(source_pdb) != row['relaxed_pdb_sha256']
            or source_xyz.resolve()
               != Path(item['start_xyz']).resolve()
            or abs(
                float(row['final_energy_kjmol'])
                - float(item['openmm_energy_kjmol'])
            ) > 1e-5
        ):
            raise ValueError(
                f'Provenance/chemistry mismatch: {pid}/{name}'
            )

        pdb = PDBFile(str(source_pdb))
        topo = pdb.topology
        signature = topology_signature(topo)

        if first_signature is None:
            first_signature = signature
        elif signature != first_signature:
            raise ValueError(
                f'Chemical topology differs: {pid}/{name}'
            )

        residues = list(topo.residues())

        sequence = ''.join(
            AA3[r.name] for r in residues
        )

        if (
            len(list(topo.chains())) != 1
            or sequence != metadata['sequence']
            or len(residues) != int(metadata['length'])
        ):
            raise ValueError(
                f'Sequence/length mismatch: {pid}/{name}'
            )

        elements, coords = xyz(source_xyz)

        if (
            len(elements) != int(item['natoms'])
            or elements != [
                a.element.symbol for a in topo.atoms()
            ]
        ):
            raise ValueError(
                f'XYZ elements/order mismatch: {pid}/{name}'
            )

        pdb_coords = np.asarray(
            pdb.positions.value_in_unit(unit.angstrom),
            dtype=float,
        )

        if float(
            np.linalg.norm(
                coords - pdb_coords, axis=1
            ).max()
        ) > 0.015:
            raise ValueError(
                f'PDB/XYZ coordinate mismatch: {pid}/{name}'
            )

        checker = make_geometry_checker(topo)

        if not checker(coords / 10)[-1]:
            raise ValueError(
                f'Starting geometry failed QC: {pid}/{name}'
            )

        validated.append({
            'priority_rank': int(item['priority_rank']),
            'candidate': name,
            'energy': float(item['openmm_energy_kjmol']),
            'source_xyz': source_xyz,
            'source_sha256': item['start_sha256'],
            'topology': topo,
            'elements': elements,
            'coords': coords,
            'checker': checker,
        })

    return validated


def main() -> int:
    if len(sys.argv) != 2:
        raise ValueError(
            'Usage: run_exact_linear_selected_xtb_v1.py ARRAY_INDEX'
        )

    index = int(sys.argv[1])
    cohort = table(BATCH)

    if (
        len(cohort) != 14
        or [int(r['array_index']) for r in cohort]
           != list(range(14))
        or len({r['peptide_id'] for r in cohort}) != 14
        or not 0 <= index < 14
    ):
        raise ValueError('Invalid 14-peptide cohort or array index')

    metadata = cohort[index]
    pid = metadata['peptide_id']

    missing = table(REMAINING)

    relevant = [
        r for r in missing
        if r['peptide_id'] == pid
    ]

    if (
        len(relevant) != 1
        or relevant[0]['group'] != 'unmodified'
    ):
        raise ValueError(
            f'Peptide not in remaining unmodified cohort: {pid}'
        )

    if int(metadata['multiplicity']) != 1:
        raise ValueError(
            f'Unexpected spin multiplicity: {pid}'
        )

    candidates = validated_candidates(pid, metadata)

    if not XTB.is_file():
        raise FileNotFoundError(XTB)

    # Unique output directory; never overwrite previous results.
    out = DEST / pid
    out.parent.mkdir(parents=True, exist_ok=True)
    out.mkdir(exist_ok=False)

    charge = int(metadata['charge'])
    mult = int(metadata['multiplicity'])

    print(
        f'PEPTIDE {pid}: charge={charge:+d}, '
        f'multiplicity={mult}',
        flush=True,
    )

    print(
        'OpenMM priority:',
        [(r['candidate'], r['energy']) for r in candidates],
        flush=True,
    )

    env = os.environ.copy()
    env['OMP_NUM_THREADS'] = str(
        int(env.get('SLURM_CPUS_PER_TASK', '4'))
    )
    env['MKL_NUM_THREADS'] = '1'
    env['OPENBLAS_NUM_THREADS'] = '1'

    records = []

    for item in candidates:
        candidate = item['candidate']
        attempt = out / candidate
        attempt.mkdir(exist_ok=False)

        copied = attempt / 'input.xyz'
        shutil.copyfile(item['source_xyz'], copied)

        if sha(copied) != item['source_sha256']:
            raise RuntimeError(
                f'Input checksum mismatch: {candidate}'
            )

        record = {
            'candidate': candidate,
            'priority_rank': item['priority_rank'],
            'openmm_energy_kjmol': item['energy'],
            'input_sha256': sha(copied),
        }

        print(
            f'RUN {candidate}: '
            f'OpenMM={item["energy"]:.4f} kJ/mol',
            flush=True,
        )

        cmd = [
            str(XTB),
            'input.xyz',
            '--gfn', '2',
            '--chrg', str(charge),
            '--uhf', str(mult - 1),
            '--alpb', 'water',
            '--opt', 'tight',
            '--parallel', env['OMP_NUM_THREADS'],
        ]

        try:
            with (
                (attempt / 'xtb_opt.out').open('x') as so,
                (attempt / 'xtb_opt.err').open('x') as se,
            ):
                result = subprocess.run(
                    cmd,
                    cwd=attempt,
                    env=env,
                    stdout=so,
                    stderr=se,
                    timeout=MAX_SECONDS_PER_CANDIDATE,
                    check=False,
                )

            record['exit_code'] = result.returncode

            if result.returncode != 0:
                raise RuntimeError(
                    f'xTB exit code {result.returncode}'
                )

            stdout = (
                attempt / 'xtb_opt.out'
            ).read_text(errors='replace')

            stderr = (
                attempt / 'xtb_opt.err'
            ).read_text(errors='replace')

            combined = stdout + '\n' + stderr

            converged = re.search(
                r'GEOMETRY\s+OPTIMIZATION\s+CONVERGED',
                stdout,
                re.I,
            ) is not None

            terminated = re.search(
                r'^\s*normal termination of xtb\s*$',
                combined,
                re.I | re.M,
            ) is not None

            failed = re.search(
                r'geometry optimization did not converge'
                r'|abnormal termination of xtb',
                combined,
                re.I,
            ) is not None

            if not converged or not terminated or failed:
                raise RuntimeError(
                    'xTB convergence/normal termination '
                    'not confirmed'
                )

            optimized = attempt / 'xtbopt.xyz'

            out_elements, out_coords = xyz(optimized)

            if out_elements != item['elements']:
                raise RuntimeError(
                    'Atom composition/order changed after xTB'
                )

            # Reuse the exact linear geometry checker.
            nc, o_n, minimum, co_lengths, geometry_ok = (
                item['checker'](out_coords / 10)
            )

            if not geometry_ok:
                raise RuntimeError(
                    f'Optimized geometry QC failed: '
                    f'N-C={nc:.3f}, O-N={o_n:.3f}, '
                    f'min-heavy={minimum:.3f}, '
                    f'C-O={co_lengths}'
                )

            bond_metrics = check_bond_lengths(
                item['topology'],
                item['coords'],
                out_coords,
            )

            record.update({
                'status': 'PASS',
                'xtbopt_sha256': sha(optimized),
                'geometry_qc': {
                    'terminal_nc_angstrom': nc,
                    'terminal_o_n_min_angstrom': o_n,
                    'min_nonbonded_heavy_angstrom': minimum,
                    'terminal_co_lengths_angstrom': co_lengths,
                    **bond_metrics,
                },
            })

            records.append(record)

            (
                attempt / 'XTB_CONVERGED_GEOMETRY_QC_PASS'
            ).touch()

            selection = {
                'peptide_id': pid,
                'sequence': metadata['sequence'],
                'charge': charge,
                'multiplicity': mult,
                'selection_policy':
                    'lowest OpenMM energy first; '
                    'fallback on xTB/QC failure',
                'selected_candidate': candidate,
                'attempts': records,
            }

            with (
                out / 'selection.json'
            ).open('x', encoding='utf-8') as fh:
                json.dump(selection, fh, indent=2)
                fh.write('\n')

            (out / 'SELECTED_XTB_COMPLETE').touch()

            print(
                f'SELECTED {pid}/{candidate}; '
                'xTB and geometry QC PASS',
                flush=True,
            )

            return 0

        except (
            OSError,
            ValueError,
            RuntimeError,
            subprocess.TimeoutExpired,
        ) as exc:
            record.update({
                'status': 'FAIL',
                'reason': str(exc),
            })

            records.append(record)

            (
                attempt / 'FAILED_REASON.txt'
            ).write_text(str(exc) + '\n')

            print(
                f'FAILED {pid}/{candidate}: {exc}',
                flush=True,
            )

    with (
        out / 'selection.json'
    ).open('x', encoding='utf-8') as fh:
        json.dump({
            'peptide_id': pid,
            'selected_candidate': None,
            'attempts': records,
        }, fh, indent=2)
        fh.write('\n')

    print(
        f'NO VALID xTB RESULT: {pid}',
        file=sys.stderr,
        flush=True,
    )

    return 2


if __name__ == '__main__':
    sys.exit(main())
