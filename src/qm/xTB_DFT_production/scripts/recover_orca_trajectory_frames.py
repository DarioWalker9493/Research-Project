#!/usr/bin/env python3
"""Safely extract last complete ORCA XYZ trajectory frames from the frozen 2026-10-09 recovery array.

The original source tree is READ ONLY. A verified SLURM COMPLETED state plus
_ORCA_XTB_COMPLETE is required before a final frame is labelled converged.
TIMEOUT frames are exported only as RESTART STARTING geometries, never as results.

Example CPU smoke tests (with separate output trees):
  python src/qm/xTB_DFT_production/scripts/recover_orca_trajectory_frames.py \
      --mode completed --limit 2 --smoke
  python src/qm/xTB_DFT_production/scripts/recover_orca_trajectory_frames.py \
      --mode timeout --limit 2 --smoke

Production, ideally via slurm/xtb/qm_orca_recover_trajectory_frames.sh:
  python src/qm/xTB_DFT_production/scripts/recover_orca_trajectory_frames.py --mode completed
  python src/qm/xTB_DFT_production/scripts/recover_orca_trajectory_frames.py --mode timeout
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import math
import os
import re
import tempfile
from datetime import datetime, timezone
from pathlib import Path

SOURCE = Path('data/qm/msa_free/xtb_orca_native/crash_recovery')
RETRY = Path('data/qm/msa_free/xtb_orca_native/crash_recovery_retries_20261017')
REPORTS = Path('artifacts/qm_xtb_recovery_20261009')
AUDIT = REPORTS / 'recovery_audit_19516671.csv'

class XYZError(ValueError):
    pass


def read_xyz_frame(file, expected_natoms: int, *, origin: str):
    """Return (atoms, normalized_lines, comment) or None on clean EOF.

    Raise EOFError for partial trailing frames. Raise XYZError for corruption.
    Coordinates are parsed as finite xyz floats; atom order is validated later.
    """
    first = file.readline()
    if not first:
        return None
    if not first.strip():
        # Whitespace between XYZ frames is not standard; tolerate it only at end.
        for line in file:
            if line.strip():
                raise XYZError(f'{origin}: unexpected blank line between frames')
        return None
    try:
        n = int(first.strip())
    except ValueError as exc:
        raise XYZError(f'{origin}: invalid atom-count header {first[:80]!r}') from exc
    if n != expected_natoms:
        raise XYZError(f'{origin}: frame has {n} atoms, expected {expected_natoms}')
    comment = file.readline()
    if not comment:
        raise EOFError(f'{origin}: truncated XYZ after atom-count line')
    atoms = []
    lines = []
    for i in range(n):
        line = file.readline()
        if not line:
            raise EOFError(f'{origin}: last frame truncated at atom {i}/{n}')
        parts = line.split()
        if len(parts) < 4:
            raise XYZError(f'{origin}: atom record {i+1} has <4 fields: {line[:100]!r}')
        try:
            x, y, z = (float(part) for part in parts[1:4])
        except ValueError as exc:
            raise XYZError(f'{origin}: invalid coordinates at atom {i+1}') from exc
        if not all(map(math.isfinite, (x, y, z))):
            raise XYZError(f'{origin}: nonfinite coordinates at atom {i+1}')
        symbol = parts[0].capitalize()
        if not re.fullmatch(r'[A-Z][a-z]?', symbol):
            raise XYZError(f'{origin}: invalid element {parts[0]!r} at atom {i+1}')
        atoms.append(symbol)
        lines.append(f'{symbol} {x:.10f} {y:.10f} {z:.10f}\n')
    return atoms, lines, comment.strip()


def get_input_elements(path: Path, natoms: int) -> list[str]:
    if not path.is_file():
        raise XYZError(f'Missing original input XYZ: {path}')
    with path.open(encoding='utf-8', errors='replace') as f:
        frame = read_xyz_frame(f, natoms, origin=str(path))
        if frame is None:
            raise XYZError('Empty original XYZ')
        extra = f.read(1)
    if extra and not extra.isspace():
        raise XYZError('Original input has unexpected content after its first XYZ frame')
    return frame[0]


def last_valid_frame(path: Path, natoms: int, expected_elements: list[str], *, allow_partial_tail: bool):
    if not path.is_file() or path.stat().st_size == 0:
        raise XYZError(f'Missing/empty trajectory: {path}')
    last = None
    count = 0
    partial_tail = False
    with path.open(encoding='utf-8', errors='replace') as f:
        while True:
            try:
                frame = read_xyz_frame(f, natoms, origin=str(path))
            except EOFError:
                partial_tail = True
                break
            except XYZError:
                # Malformed final frame is not an acceptable restart geometry.
                # The prior valid frame can still be used for a TIMEOUT only.
                if allow_partial_tail and last is not None:
                    partial_tail = True
                    break
                raise
            if frame is None:
                break
            if frame[0] != expected_elements:
                raise XYZError(f'Atom sequence/order differs from input in frame {count + 1}: {path}')
            last = frame
            count += 1
    if last is None:
        raise XYZError(f'No complete valid XYZ frame in {path}')
    if partial_tail and not allow_partial_tail:
        raise XYZError(f'Trailing incomplete/malformed XYZ frame in SUCCESS trajectory: {path}')
    return last, count, partial_tail


def digest(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def write_if_absent(path: Path, payload: bytes) -> str:
    """Idempotent only if already-written bytes match; never overwrite."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if path.read_bytes() != payload:
            raise XYZError(f'Output already exists with different content: {path}')
        return 'previous_output_identical'
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix='.frame_', delete=False) as temp:
        temp.write(payload)
        temp.flush()
        os.fsync(temp.fileno())
        tempname = Path(temp.name)
    try:
        try:
            os.link(tempname, path)  # Fails if target exists; never replaces it.
        except FileExistsError:
            if path.read_bytes() != payload:
                raise XYZError(f'Concurrent output differs: {path}')
            return 'previous_output_identical'
    finally:
        tempname.unlink(missing_ok=True)
    return 'created'


def load_audit(path: Path, mode: str):
    with path.open(newline='', encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 864:
        raise ValueError(f'Expected 864 frozen audit entries, got {len(rows)}')
    if any(r['anomalies'] for r in rows):
        raise ValueError('Audit contains anomalies: inspect before recovering frames')
    if len({r['recovery_id'] for r in rows}) != 864 or len({r['peptide_id'] for r in rows}) != 864:
        raise ValueError('Duplicate recovery/peptide IDs in audit')
    counts = collections.Counter(r['slurm_state'] for r in rows)
    if counts != {'COMPLETED': 603, 'TIMEOUT': 255, 'FAILED': 5, 'OUT_OF_MEMORY': 1}:
        raise ValueError(f'Unexpected original SLURM task counts: {dict(counts)}')
    state = 'COMPLETED' if mode == 'completed' else 'TIMEOUT'
    filtered = [r for r in rows if r['slurm_state'] == state]
    for row in filtered:
        if row['complete_marker'] != ('1' if mode == 'completed' else '0'):
            raise ValueError(f'Contradictory success marker for {row["peptide_id"]}')
        if row['trajectory_exists_nonempty'] != '1':
            raise ValueError(f'Missing trajectory in audit for {row["peptide_id"]}')
        if not re.fullmatch('[A-Za-z0-9_-]+', row['peptide_id']):
            raise ValueError(f'Unsafe peptide ID: {row["peptide_id"]}')
    return sorted(filtered, key=lambda r: int(r['recovery_id']))


def prepare(root: Path, mode: str, limit: int, smoke: bool):
    audit_path = root / AUDIT
    rows = load_audit(audit_path, mode)
    if limit:
        rows = rows[:limit]
    outbase = root / RETRY / ('recovered_complete' if mode == 'completed' else 'timeout')
    reports = root / REPORTS
    if smoke:
        outbase = root / RETRY / 'smoke_frames_v1' / mode
        reports = root / REPORTS / 'smoke_frames_v1'
    reports.mkdir(parents=True, exist_ok=True)
    print(f'Mode={mode}; planned={len(rows)}; smoke={smoke}; output={outbase}', flush=True)
    details = []
    errors = 0
    for i, row in enumerate(rows, 1):
        pep = row['peptide_id']
        rid = row['recovery_id']
        natoms = int(row['natoms'])
        original = root / SOURCE / pep
        target = outbase / pep / ('final_from_traj.xyz' if mode == 'completed' else 'restart_from_traj.xyz')
        entry = {'recovery_id':rid,'peptide_id':pep,'group':row['group'],
                 'source_task_id':row['source_task_id'],'charge':row['charge'],
                 'natoms':natoms,'original_slurm_state':row['slurm_state'],
                 'classification': 'ORCA_MARKER_CONVERGED_LAST_TRAJ_FRAME' if mode == 'completed'
                                    else 'NOT_CONVERGED_TIMEOUT_RESTART_GEOMETRY',
                 'source_trajectory': str(original/'orca_trj.xyz'),
                 'output_xyz': str(target), 'n_complete_frames':0,
                 'partial_trailing_frame':False,'last_frame_comment':'',
                 'last_frame_sha256':'','write_status':'','error':''}
        try:
            if mode == 'completed' and not (original/'_ORCA_XTB_COMPLETE').is_file():
                raise XYZError('Missing actual success marker')
            if mode == 'timeout' and (original/'_ORCA_XTB_COMPLETE').exists():
                raise XYZError('TIMEOUT source unexpectedly has success marker')
            expected = get_input_elements(original/'input.xyz', natoms)
            frame, count, partial = last_valid_frame(original/'orca_trj.xyz', natoms, expected,
                                                     allow_partial_tail=(mode == 'timeout'))
            elements, lines, comment = frame
            note = ('Recovered last complete trajectory frame; convergence was verified by original ORCA script'
                    if mode == 'completed' else
                    'UNCONVERGED TIMEOUT: restart starting geometry only, not a final optimization result')
            # XYZ 2nd line is provenance; restart input remains standard XYZ.
            payload = (f'{natoms}\n{note} | recovery_id={rid} | frames={count}\n' + ''.join(lines)).encode('utf-8')
            entry.update(n_complete_frames=count,partial_trailing_frame=partial,
                         last_frame_comment=comment,last_frame_sha256=digest(payload),
                         write_status=write_if_absent(target,payload))
        except (OSError, ValueError, EOFError) as exc:
            errors += 1
            entry['write_status'] = 'ERROR'
            entry['error'] = f'{type(exc).__name__}: {exc}'
        details.append(entry)
        if i % 25 == 0 or i == len(rows):
            print(f'Processed {i}/{len(rows)}; errors={errors}', flush=True)
    name = f'{mode}_frames_19516671' + ('_smoke' if smoke else '')
    csv_file = reports / f'{name}.csv'
    json_file = reports / f'{name}_summary.json'
    with csv_file.open('w',newline='',encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(details[0]))
        writer.writeheader()
        writer.writerows(details)
    summary = {'mode':mode,'smoke':smoke,'generated_utc':datetime.now(timezone.utc).isoformat(),
               'original_job_id':'19516671','processed':len(details),'successful_extractions':len(details)-errors,
               'errors':errors,'trailing_partial_or_malformed_frames':sum(bool(r['partial_trailing_frame']) for r in details),
               'new_files':sum(r['write_status']=='created' for r in details),
               'already_identical':sum(r['write_status']=='previous_output_identical' for r in details),
               'reports_csv':str(csv_file), 'output_root':str(outbase),
               'warning': 'TIMEOUT geometries are NOT convergence-validated; do not use as final QM results.' if mode=='timeout' else
                          'Marked-success geometries extracted from last complete trajectory frames; compare an independent final XYZ where available.'}
    json_file.write_text(json.dumps(summary, indent=2)+'\n',encoding='utf-8')
    print(json.dumps(summary,indent=2),flush=True)
    if errors:
        raise RuntimeError(f'{errors} extraction errors; inspect {csv_file} before submitting retries')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode', required=True, choices=['completed','timeout'])
    p.add_argument('--project', type=Path, default=Path(__file__).resolve().parents[4])
    p.add_argument('--limit', type=int, default=0, help='0=all selected entries; >0 only first N')
    p.add_argument('--smoke', action='store_true', help='Write separate smoke outputs/reports')
    args = p.parse_args()
    if args.limit < 0:
        p.error('--limit must be nonnegative')
    if args.limit and not args.smoke:
        p.error('Use --smoke for --limit to prevent confusing partial production reports')
    prepare(args.project.resolve(), args.mode, args.limit, args.smoke)

if __name__ == '__main__':
    main()
