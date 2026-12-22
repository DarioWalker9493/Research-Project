#!/usr/bin/env python3
"""Prepare immutable inputs and a five-task retry manifest for original ORCA FAILED tasks.

For original recovery_id=227, extract the last *complete* XYZ trajectory frame;
for the four tasks without trajectories, use the original input.xyz.
Read-only on all original ORCA files. Will never replace an existing differing
staged restart or manifest; refuses to target an existing retry run directory.
Run from anywhere; project root is inferred from the script location.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import math
import os
import re
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
ARTIFACT = Path('artifacts/qm_xtb_recovery_20261009')
RETRY = Path('data/qm/msa_free/xtb_orca_native/crash_recovery_retries_20261017')
ORIGINAL = Path('data/qm/msa_free/xtb_orca_native/crash_recovery')
SOURCE = Path('data/qm/msa_free/xtb/gfn2_alpb_water')
IDS = (227, 778, 835, 837, 863)
FIELDS = ('array_index', 'recovery_id', 'group', 'source_task_id', 'peptide_id',
          'charge', 'natoms', 'start_type', 'start_xyz', 'start_sha256',
          'last_trajectory_frame_number', 'partial_tail_ignored', 'output_dir')


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline='', encoding='utf-8') as fh:
        return list(csv.DictReader(fh))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def xyz_elements(path: Path, expected_n: int) -> list[str]:
    """Verify one complete, finite XYZ frame and nothing else."""
    with path.open(encoding='utf-8') as fh:
        header = fh.readline().strip()
        if not header.isdecimal() or int(header) != expected_n:
            raise ValueError(f'{path}: XYZ header {header!r} != expected {expected_n}')
        if not fh.readline():
            raise ValueError(f'{path}: missing comment')
        elements = []
        for i in range(expected_n):
            parts = fh.readline().split()
            if len(parts) != 4 or not re.fullmatch(r'[A-Z][a-z]?', parts[0].capitalize()):
                raise ValueError(f'{path}: invalid atom row {i+1}/{expected_n}')
            try:
                coordinates = [float(x) for x in parts[1:]]
            except ValueError as exc:
                raise ValueError(f'{path}: invalid coordinates at row {i+1}') from exc
            if not all(map(math.isfinite, coordinates)):
                raise ValueError(f'{path}: nonfinite coordinates at row {i+1}')
            elements.append(parts[0].capitalize())
        if fh.read().strip():
            raise ValueError(f'{path}: unexpected trailing XYZ data')
    return elements


def extract_last_frame(path: Path, n: int, expected: list[str]) -> tuple[bytes, int, bool]:
    """Stream a trajectory and return final *complete* frame. Ignore only a truncated tail."""
    last: bytes | None = None
    frame_count = 0
    partial = False
    with path.open('r', encoding='utf-8', errors='replace') as fh:
        while True:
            head = fh.readline()
            if not head or not head.strip():
                break
            if not head.strip().isdecimal() or int(head.strip()) != n:
                if last is not None:
                    partial = True
                    break
                raise ValueError(f'{path}: invalid frame header {head[:100]!r}')
            comment = fh.readline()
            if not comment:
                partial = True
                break
            symbols: list[str] = []
            xyz_lines: list[str] = []
            incomplete = False
            for i in range(n):
                line = fh.readline()
                parts = line.split()
                if len(parts) < 4:
                    incomplete = True
                    break
                sym = parts[0].capitalize()
                if not re.fullmatch(r'[A-Z][a-z]?', sym):
                    incomplete = True
                    break
                try:
                    coord = [float(x) for x in parts[1:4]]
                except ValueError:
                    incomplete = True
                    break
                if not all(map(math.isfinite, coord)):
                    incomplete = True
                    break
                symbols.append(sym)
                xyz_lines.append(f'{sym} {coord[0]:.10f} {coord[1]:.10f} {coord[2]:.10f}\n')
            if incomplete:
                partial = True
                break
            if symbols != expected:
                raise ValueError(f'{path}: atom types/order differ in complete frame {frame_count+1}')
            last = (f'{n}\nFrom original FAILED ORCA trajectory frame {frame_count+1}; UNCONVERGED\n'
                    + ''.join(xyz_lines)).encode('utf-8')
            frame_count += 1
    if last is None:
        raise ValueError(f'{path}: no complete XYZ frame usable for restart')
    return last, frame_count, partial


def write_immutable(path: Path, content: bytes) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if path.read_bytes() != content:
            raise FileExistsError(f'Existing output differs; refusing overwrite: {path}')
        return 'already_identical'
    try:
        with path.open('xb') as fh:
            fh.write(content)
    except FileExistsError:
        if path.read_bytes() != content:
            raise
        return 'already_identical'
    return 'created'


def prepare(project: Path) -> list[dict[str, str]]:
    a = project / ARTIFACT
    original_rows = read_rows(a / 'orca_crash_recovery_manifest.csv')
    audit_rows = read_rows(a / 'recovery_audit_19516671.csv')
    if len(original_rows) != 864 or len(audit_rows) != 864:
        raise ValueError('Expected original manifest and audit with exactly 864 entries')
    by_id = {int(r['recovery_id']): r for r in original_rows}
    status = {int(r['recovery_id']): r for r in audit_rows}
    if len(by_id) != 864 or len(status) != 864:
        raise ValueError('Duplicate recovery_id in manifest or audit')
    actual_failures = {i for i, r in status.items() if r['slurm_state'] == 'FAILED'}
    if actual_failures != set(IDS):
        raise ValueError(f'Unexpected original FAILED IDs: {sorted(actual_failures)}')
    output_rows = []
    for index, rid in enumerate(IDS):
        row, audit = by_id[rid], status[rid]
        pid = row['peptide_id']
        if not re.fullmatch(r'[a-z0-9_]+', pid):
            raise ValueError(f'Unsafe peptide ID: {pid!r}')
        n = int(row['natoms'])
        if n < 1:
            raise ValueError(f'Invalid atom count for {pid}: {n}')
        orig_xyz = project / SOURCE / pid / 'input.xyz'
        orig_elements = xyz_elements(orig_xyz, n)
        existing = project / ORIGINAL / pid
        original_copy = existing / 'input.xyz'
        if xyz_elements(original_copy, n) != orig_elements:
            raise ValueError(f'Original input element identity mismatch: {pid}')
        if audit['peptide_id'] != pid or audit['slurm_state'] != 'FAILED':
            raise ValueError(f'Audit/manifest mismatch at {rid}')
        if audit['complete_marker'] != '0':
            raise ValueError(f'FAILED job unexpectedly has success marker: {pid}')
        target = project / RETRY / 'failed_runs_24h_v1' / pid
        if target.exists():
            raise FileExistsError(f'Retry output exists, refusing overwrite: {target}')
        if rid == 227:
            traj = existing / 'orca_trj.xyz'
            frame, nframes, partial = extract_last_frame(traj, n, orig_elements)
            start = project / RETRY / 'failed' / 'start_geometries' / pid / 'restart_from_traj.xyz'
            result = write_immutable(start, frame)
            if xyz_elements(start, n) != orig_elements:
                raise ValueError(f'Frame validation failed for {pid}')
            start_type = 'last_complete_failed_trajectory_frame_NOT_CONVERGED'
            print(f'{rid} {pid}: staged frame {nframes}; partial tail={partial}; {result}', flush=True)
        else:
            # These four FAILED jobs have no usable trajectory; no optimizer state to resume.
            if (existing / 'orca_trj.xyz').exists():
                raise ValueError(f'Unexpected trajectory for FAILED task {rid}: inspect manually')
            start = orig_xyz
            nframes = 0
            partial = False
            start_type = 'original_input_no_trajectory_available'
            print(f'{rid} {pid}: original geometry (no trajectory)', flush=True)
        output_rows.append({
            'array_index': str(index), 'recovery_id': str(rid), 'group': row['group'],
            'source_task_id': row['source_task_id'], 'peptide_id': pid,
            'charge': row['charge'], 'natoms': str(n), 'start_type': start_type,
            'start_xyz': str(start), 'start_sha256': sha256(start),
            'last_trajectory_frame_number': str(nframes),
            'partial_tail_ignored': str(partial), 'output_dir': str(target),
        })
    buffer = io.StringIO(newline='')
    writer = csv.DictWriter(buffer, fieldnames=FIELDS, lineterminator='\n')
    writer.writeheader()
    writer.writerows(output_rows)
    path = a / 'failed_retries_24h_v1_manifest.csv'
    print('MANIFEST:', path)
    print(write_immutable(path, buffer.getvalue().encode('utf-8')))
    print('PREFLIGHT PASS: 5 FAILED tasks; array=0-4', flush=True)
    return output_rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, default=ROOT)
    args = parser.parse_args()
    prepare(args.project.resolve())


if __name__ == '__main__':
    main()
