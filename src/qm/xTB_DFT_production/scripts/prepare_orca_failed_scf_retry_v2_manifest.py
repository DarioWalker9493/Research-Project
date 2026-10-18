#!/usr/bin/env python3
"""Read-only preflight for the four ORCA native xTB SCF failures of FAILED retry v1.

Only original recovery IDs 778, 835, 837, 863 are selected. The ongoing
original recovery ID 227 / v1 array index 0 is intentionally excluded.

The v1 manifest is the immutable authority for geometry, charge and atom count.
Refuses to use v1 outputs as restart guesses, to modify original files, or to
overwrite an existing v2 output directory or nonmatching manifest.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import math
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[4]
ARTIFACT = Path('artifacts/qm_xtb_recovery_20261009')
RETRY = Path('data/qm/msa_free/xtb_orca_native/crash_recovery_retries_20261017')
EXPECTED = {
    1: (778, 'dbaasps_21078', 307, 7),
    2: (835, 'dbaasps_6755', 173, 4),
    3: (837, 'dbaasps_7635', 182, 1),
    4: (863, 'dbaasps_9302', 87, 1),
}
COLUMNS = (
    'array_index', 'recovery_id', 'peptide_id', 'group', 'source_task_id',
    'natoms', 'charge', 'start_xyz', 'start_sha256', 'previous_failed_dir',
    'output_dir', 'scf_settings',
)


def hash_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def validate_xyz(path: Path, n: int) -> None:
    with path.open(encoding='utf-8') as handle:
        if handle.readline().strip() != str(n):
            raise ValueError(f'{path}: atom-count header != {n}')
        if not handle.readline():
            raise ValueError(f'{path}: missing XYZ comment')
        for i in range(n):
            parts = handle.readline().split()
            if len(parts) != 4 or not parts[0].isalpha():
                raise ValueError(f'{path}: invalid atom line {i+1}')
            try:
                coords = list(map(float, parts[1:]))
            except ValueError as err:
                raise ValueError(f'{path}: invalid numeric coordinates, atom {i+1}') from err
            if not all(map(math.isfinite, coords)):
                raise ValueError(f'{path}: non-finite XYZ coordinates at atom {i+1}')
        if handle.read().strip():
            raise ValueError(f'{path}: unexpected extra XYZ lines')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, default=PROJECT)
    args = parser.parse_args()
    project = args.project.resolve()
    manifest_path = project / ARTIFACT / 'failed_retries_24h_v1_manifest.csv'
    if not manifest_path.is_file():
        raise FileNotFoundError(f'Missing original five-task FAILED retry manifest: {manifest_path}')

    with manifest_path.open(newline='', encoding='utf-8') as handle:
        original = list(csv.DictReader(handle))
    if len(original) != 5:
        raise ValueError(f'Expected five v1 FAILED manifest entries; received {len(original)}')
    by_index = {int(row['array_index']): row for row in original}
    if set(by_index) != set(range(5)):
        raise ValueError(f'Unexpected array indices in original manifest: {sorted(by_index)}')

    records = []
    for index, (rid, peptide, natoms, charge) in EXPECTED.items():
        old = by_index[index]
        for field, expected in [('recovery_id', str(rid)),
                                ('peptide_id', peptide), ('natoms', str(natoms)),
                                ('charge', str(charge))]:
            if old[field] != expected:
                raise ValueError(f'{peptide}: v1 manifest {field}={old[field]!r}, expected {expected!r}')
        if old['start_type'] != 'original_input_no_trajectory_available':
            raise ValueError(f'{peptide}: unexpected geometry start type {old["start_type"]}')
        start = (project / old['start_xyz']).resolve()
        if not start.is_relative_to(project):
            raise ValueError(f'{peptide}: start XYZ outside repository')
        if not start.is_file() or hash_file(start) != old['start_sha256']:
            raise ValueError(f'{peptide}: source XYZ missing or hash changed since v1 preflight')
        validate_xyz(start, natoms)

        previous = project / RETRY / 'failed_runs_24h_v1' / peptide
        if Path(old['output_dir']).resolve() != previous.resolve():
            raise ValueError(f'{peptide}: unexpected v1 retry destination')
        if not (previous / '_ORCA_XTB_FAILED').is_file():
            raise ValueError(f'{peptide}: prior failure marker absent; may be running or successful')
        stdout = previous / 'orca.out'
        if not stdout.is_file() or 'SCF NOT CONVERGED AFTER 125 CYCLES' not in stdout.read_text(
                encoding='utf-8', errors='replace'):
            raise ValueError(f'{peptide}: the expected 125-cycle SCF failure was not found')
        if (previous / '_ORCA_XTB_COMPLETE').exists():
            raise ValueError(f'{peptide}: previous run also marked complete; requires investigation')

        target = project / RETRY / 'failed_scf_runs_v2' / peptide
        if target.exists():
            raise FileExistsError(f'{peptide}: v2 output already exists; refusing overwrite: {target}')
        records.append({
            'array_index': str(index), 'recovery_id': str(rid), 'peptide_id': peptide,
            'group': old['group'], 'source_task_id': old['source_task_id'],
            'natoms': str(natoms), 'charge': str(charge), 'start_xyz': str(start),
            'start_sha256': hash_file(start), 'previous_failed_dir': str(previous),
            'output_dir': str(target),
            'scf_settings': 'UseXTBMixer=false;MaxIter=500',
        })
        print(f'VALIDATED index={index}, task={rid}, peptide={peptide}, atoms={natoms}', flush=True)

    dest = project / ARTIFACT / 'failed_scf_retries_v2_manifest.csv'
    buffer = io.StringIO(newline='')
    writer = csv.DictWriter(buffer, fieldnames=COLUMNS, lineterminator='\n')
    writer.writeheader()
    writer.writerows(records)
    content = buffer.getvalue().encode('utf-8')
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        if dest.read_bytes() != content:
            raise FileExistsError(f'Existing v2 manifest differs; refusing overwrite: {dest}')
        print('Manifest already exists with identical content:', dest)
    else:
        with dest.open('xb') as handle:
            handle.write(content)
        print('Manifest created:', dest)
    print('PREFLIGHT PASS: 4 SCF-failed tasks; array=1-4', flush=True)


if __name__ == '__main__':
    main()
