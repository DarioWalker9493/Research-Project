#!/usr/bin/env python3
"""Validate the frozen ORCA TIMEOUT cohort and create an indexed retry manifest.

Read-only with respect to all existing ORCA inputs, trajectories and outputs.
The only file written is the new, immutable indexed retry manifest.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import math
from collections import Counter
from pathlib import Path

REL_ART = Path('artifacts/qm_xtb_recovery_20261009')
REL_DATA = Path('data/qm/msa_free')
RETRY_SUBDIR = Path('xtb_orca_native/crash_recovery_retries_20261017')
MANIFEST_NAME = 'timeout_retries_24h_v1_manifest.csv'
FIELDS = ('array_index', 'recovery_id', 'group', 'source_task_id', 'peptide_id',
          'charge', 'natoms', 'convergence_category', 'restart_xyz',
          'restart_sha256', 'output_dir')


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(path)
    with path.open(newline='', encoding='utf-8') as fh:
        return list(csv.DictReader(fh))


def xyz_symbols(path: Path, expected_n: int) -> list[str]:
    with path.open('r', encoding='utf-8') as fh:
        header = fh.readline().strip()
        if not header.isdecimal() or int(header) != expected_n:
            raise ValueError(f'{path}: unexpected XYZ atom count {header!r}, expected {expected_n}')
        if not fh.readline():
            raise ValueError(f'{path}: missing XYZ comment line')
        symbols = []
        for idx in range(expected_n):
            text = fh.readline()
            parts = text.split()
            if len(parts) < 4:
                raise ValueError(f'{path}: missing atom entry {idx + 1}/{expected_n}')
            try:
                coords = [float(t) for t in parts[1:4]]
            except ValueError as exc:
                raise ValueError(f'{path}: invalid XYZ coordinate at atom {idx + 1}') from exc
            if not all(math.isfinite(x) for x in coords):
                raise ValueError(f'{path}: nonfinite coordinate at atom {idx + 1}')
            symbols.append(parts[0])
        if fh.read().strip():
            raise ValueError(f'{path}: unexpected trailing XYZ data')
    return symbols


def checksum(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, default=Path(__file__).resolve().parents[4])
    parser.add_argument('--expected-count', type=int, default=255,
                        help='Freeze expected TIMEOUT size: default 255')
    args = parser.parse_args()
    project = args.project.resolve()
    artifact = project / REL_ART
    convergence = read_csv(artifact / 'timeout_convergence_19516671.csv')
    original = read_csv(artifact / 'orca_crash_recovery_manifest.csv')

    if len(convergence) != args.expected_count:
        raise ValueError(f'Expected {args.expected_count} TIMEOUT entries, found {len(convergence)}')
    original_by_id = {}
    for row in original:
        rid = int(row['recovery_id'])
        if rid in original_by_id:
            raise ValueError(f'Duplicate original recovery_id {rid}')
        original_by_id[rid] = row
    if len(original_by_id) != 864 and args.expected_count == 255:
        raise ValueError(f'Expected original array of 864, found {len(original_by_id)}')
    ids = [int(row['recovery_id']) for row in convergence]
    if len(ids) != len(set(ids)):
        raise ValueError('Duplicate recovery_id in TIMEOUT convergence report')
    if len({r['peptide_id'] for r in convergence}) != len(convergence):
        raise ValueError('Duplicate peptide_id in TIMEOUT convergence report')

    out_root = project / REL_DATA / RETRY_SUBDIR
    indexed = []
    for index, entry in enumerate(sorted(convergence, key=lambda r: int(r['recovery_id']))):
        rid = int(entry['recovery_id'])
        if rid not in original_by_id:
            raise ValueError(f'Unknown recovery_id={rid}')
        orig = original_by_id[rid]
        pid = orig['peptide_id']
        n = int(orig['natoms'])
        if pid != entry['peptide_id'] or n != int(entry['natoms']) or orig['group'] != entry['group']:
            raise ValueError(f'Manifest mismatch at recovery_id={rid}')
        src = out_root / 'timeout' / pid / 'restart_from_traj.xyz'
        original_xyz = project / REL_DATA / 'xtb/gfn2_alpb_water' / pid / 'input.xyz'
        dest = out_root / 'timeout_runs_24h_v1' / pid
        if dest.exists():
            raise FileExistsError(f'Retry output already exists, refusing overwrite: {dest}')
        if not src.is_file() or not original_xyz.is_file():
            raise FileNotFoundError(f'Missing restart or original XYZ for {rid}: {src} / {original_xyz}')
        if xyz_symbols(src, n) != xyz_symbols(original_xyz, n):
            raise ValueError(f'XYZ element identity/order mismatch: {rid} {pid}')
        indexed.append({
            'array_index': str(index), 'recovery_id': str(rid),
            'group': orig['group'], 'source_task_id': orig['source_task_id'],
            'peptide_id': pid, 'charge': orig['charge'], 'natoms': str(n),
            'convergence_category': entry['category'], 'restart_xyz': str(src),
            'restart_sha256': checksum(src), 'output_dir': str(dest),
        })

    output = io.StringIO(newline='')
    writer = csv.DictWriter(output, fieldnames=FIELDS, lineterminator='\n')
    writer.writeheader()
    writer.writerows(indexed)
    data = output.getvalue().encode('utf-8')
    target = artifact / MANIFEST_NAME
    if target.exists():
        if target.read_bytes() != data:
            raise FileExistsError(f'Refusing to change existing retry manifest: {target}')
        print(f'RECHECK PASS: manifest already identical: {target}', flush=True)
    else:
        # Exclusive creation prevents clobbering an already submitted manifest.
        with target.open('xb') as fh:
            fh.write(data)
        print(f'NEW MANIFEST: {target}', flush=True)
    print(f'PREFLIGHT PASS: {len(indexed)} TIMEOUT tasks, array=0-{len(indexed)-1}', flush=True)
    print(f'Categories: {dict(Counter(x["convergence_category"] for x in indexed))}', flush=True)
    print(f'First: {indexed[0]["recovery_id"]} {indexed[0]["peptide_id"]}', flush=True)
    print(f'Last: {indexed[-1]["recovery_id"]} {indexed[-1]["peptide_id"]}', flush=True)
    print('Validated: restart XYZ size, finite coordinates, element ordering, original manifest and unique destinations', flush=True)


if __name__ == '__main__':
    main()
