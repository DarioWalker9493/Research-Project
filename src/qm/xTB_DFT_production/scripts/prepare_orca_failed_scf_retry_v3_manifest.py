#!/usr/bin/env python3
"""Preflight for three ORCA 6.1.1 native-xTB SCF retry v3 tasks.

Safe read-only inspection of previous failed computations. Only creates a new,
versioned manifest. Never edits geometries, previous results or running jobs.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import io
import math
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[4]
ART = Path('artifacts/qm_xtb_recovery_20261009')
RETRY = Path('data/qm/msa_free/xtb_orca_native/crash_recovery_retries_20261017')
EXPECTED = {
    2: (835, 'dbaasps_6755', 173, 4),
    3: (837, 'dbaasps_7635', 182, 1),
    4: (863, 'dbaasps_9302', 87, 1),
}
COLUMNS = ('array_index', 'recovery_id', 'peptide_id', 'group', 'source_task_id',
           'natoms', 'charge', 'start_xyz', 'start_sha256', 'previous_failed_dir',
           'output_dir', 'scf_settings')


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def validate_xyz(path: Path, natoms: int) -> None:
    with path.open(encoding='utf-8') as f:
        if f.readline().strip() != str(natoms):
            raise ValueError(f'{path}: bad atom count')
        if not f.readline():
            raise ValueError(f'{path}: missing comment')
        for i in range(natoms):
            parts = f.readline().split()
            if len(parts) != 4 or not parts[0].isalpha():
                raise ValueError(f'{path}: bad atom line {i+1}')
            try:
                coords = [float(x) for x in parts[1:]]
            except ValueError as exc:
                raise ValueError(f'{path}: invalid coordinates on atom {i+1}') from exc
            if not all(math.isfinite(x) for x in coords):
                raise ValueError(f'{path}: non-finite coordinate on atom {i+1}')
        if f.read().strip():
            raise ValueError(f'{path}: unexpected trailing contents')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, default=PROJECT)
    args = parser.parse_args()
    project = args.project.resolve()
    v2manifest = project / ART / 'failed_scf_retries_v2_manifest.csv'
    with v2manifest.open(newline='', encoding='utf-8') as f:
        v2rows = list(csv.DictReader(f))
    if len(v2rows) != 4:
        raise ValueError(f'Expected four v2 entries, got {len(v2rows)}')
    previous = {int(r['array_index']): r for r in v2rows}
    if set(previous) != {1, 2, 3, 4}:
        raise ValueError('Unexpected v2 array indexes')

    output_rows = []
    for index, (rid, peptide, natoms, charge) in EXPECTED.items():
        row = previous[index]
        for key, expected in [('recovery_id', str(rid)), ('peptide_id', peptide),
                              ('natoms', str(natoms)), ('charge', str(charge))]:
            if row[key] != expected:
                raise ValueError(f'{peptide}: v2 {key}={row[key]!r} != {expected!r}')
        if row['scf_settings'] != 'UseXTBMixer=false;MaxIter=500':
            raise ValueError(f'{peptide}: unexpected v2 SCF settings')
        start = Path(row['start_xyz']).resolve()
        if not start.is_relative_to(project):
            raise ValueError(f'{peptide}: start outside project')
        if not start.is_file() or sha256(start) != row['start_sha256']:
            raise ValueError(f'{peptide}: start geometry missing or hash changed')
        validate_xyz(start, natoms)
        prev_dir = project / RETRY / 'failed_scf_runs_v2' / peptide
        if Path(row['output_dir']).resolve() != prev_dir.resolve():
            raise ValueError(f'{peptide}: unexpected v2 output folder')
        if not (prev_dir / '_ORCA_XTB_FAILED').is_file():
            raise ValueError(f'{peptide}: missing v2 failure marker')
        if (prev_dir / '_ORCA_XTB_COMPLETE').exists():
            raise ValueError(f'{peptide}: v2 also marked completed')
        out = prev_dir / 'orca.out'
        if not out.is_file() or 'SCF NOT CONVERGED AFTER 499 CYCLES' not in out.read_text(
                encoding='utf-8', errors='replace'):
            raise ValueError(f'{peptide}: v2 did not fail with documented 499-cycle SCF failure')
        target = project / RETRY / 'failed_scf_runs_v3_veryslowconv' / peptide
        if target.exists():
            raise FileExistsError(f'{peptide}: v3 output dir already exists: {target}')
        output_rows.append({
            'array_index': str(index), 'recovery_id': str(rid), 'peptide_id': peptide,
            'group': row['group'], 'source_task_id': row['source_task_id'],
            'natoms': str(natoms), 'charge': str(charge),
            'start_xyz': str(start), 'start_sha256': sha256(start),
            'previous_failed_dir': str(prev_dir), 'output_dir': str(target),
            'scf_settings': 'UseXTBMixer=false;VerySlowConv=true;MaxIter=500',
        })
        print(f'VALIDATED array={index} original_task={rid} peptide={peptide} atoms={natoms}')
    dest = project / ART / 'failed_scf_retries_v3_veryslowconv_manifest.csv'
    buffer = io.StringIO(newline='')
    writer = csv.DictWriter(buffer, fieldnames=COLUMNS, lineterminator='\n')
    writer.writeheader()
    writer.writerows(output_rows)
    content = buffer.getvalue().encode('utf-8')
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        if dest.read_bytes() != content:
            raise FileExistsError(f'Existing v3 manifest differs: {dest}')
        print('Manifest already exists (identical):', dest)
    else:
        with dest.open('xb') as f:
            f.write(content)
        print('Manifest created:', dest)
    print('PREFLIGHT PASS: 3 SCF-failed tasks; array=2-4; excludes running v2 task 1')


if __name__ == '__main__':
    main()
