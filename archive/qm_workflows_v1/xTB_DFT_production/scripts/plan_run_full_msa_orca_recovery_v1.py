#!/usr/bin/env python3
"""Freeze and execute Full-MSA ORCA native GFN2-xTB recovery of interrupted tasks.

Only SLURM TIMEOUT/NODE_FAIL tasks without an already validated technical
success are eligible. All outputs are NEW; original production is read-only.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
from collections import Counter

import run_full_msa_xtb_gfn2_v1 as base
import run_full_msa_orca_native_gfn2_v1 as prod

ROOT = base.ROOT
OLD_JOB = '21739840'
MANIFEST = ROOT / 'artifacts/qm_full_msa/full_msa_orca_native_recovery_v1.csv'
INPUTS = ROOT / 'data/qm/full_msa/orca_native/recovery_v1_inputs'
OUTPUTS = ROOT / 'data/qm/full_msa/orca_native/gfn2_alpb_water_recovery_v1'
SUCCESS = prod.SUCCESS
COLUMNS = ['recovery_id', 'xtb_task_id', 'case_id', 'peptide_id', 'cohort',
           'slurm_state', 'previous_status', 'restart_origin', 'restart_frames',
           'restart_source', 'restart_xyz', 'restart_sha256', 'source_sha256',
           'charge', 'multiplicity', 'atom_count']


def check(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def saved_frames(path, expected_elements):
    """Return last fully readable XYZ frame, ignoring an interrupted final frame."""
    last = None
    count = 0
    if not path.is_file():
        return None, 0
    with path.open('r', encoding='utf-8', errors='replace') as handle:
        while True:
            start = handle.readline()
            if not start:
                break
            if not start.strip():
                continue
            if not start.strip().isdigit() or int(start.strip()) != len(expected_elements):
                break
            comment = handle.readline()
            if not comment:
                break
            coords = []
            valid = True
            for symbol in expected_elements:
                line = handle.readline()
                fields = line.split()
                if len(fields) < 4 or fields[0] != symbol:
                    valid = False
                    break
                try:
                    numbers = [float(x) for x in fields[1:4]]
                except ValueError:
                    valid = False
                    break
                if not all(math.isfinite(x) for x in numbers):
                    valid = False
                    break
                coords.append(f'{symbol} {numbers[0]:.12f} {numbers[1]:.12f} {numbers[2]:.12f}\n')
            if not valid:
                break
            last = f'{len(expected_elements)}\nORCA recovery extracted complete frame {count + 1}\n' + ''.join(coords)
            count += 1
    return last, count


def slurm_states():
    call = ['sacct', '-X', '-P', '-n', '-j', OLD_JOB,
            '--format=JobID%40,State%30']
    result = subprocess.run(call, text=True, capture_output=True, check=True)
    states = {}
    for line in result.stdout.splitlines():
        fields = line.split('|')
        if len(fields) < 2:
            continue
        match = re.fullmatch(re.escape(OLD_JOB) + r'_(\d+)', fields[0].strip())
        if not match:
            continue
        index = int(match.group(1))
        check(index not in states, f'Duplicate sacct task {index}')
        states[index] = fields[1].strip().split()[0].rstrip('+')
    check(set(states) == set(range(1225)),
          f'Expected exactly tasks 0-1224 in sacct, got {len(states)} tasks')
    return states


def select_restart(row):
    case = row['xtb_case_id']
    xyz, expected = base.verify_case(row)
    old = prod.RESULTS / case
    possibilities = []
    # ORCA trajectory can end with a partial final frame after TIMEOUT/NODE_FAIL.
    for filename in ('orca_trj.xyz', 'orca.xyz'):
        path = old / filename
        content, frames = saved_frames(path, expected)
        if content is not None:
            possibilities.append((path.stat().st_mtime_ns, filename, content, frames, path))
    if possibilities:
        # Newest existing valid output; ties favor trajectory over orca.xyz.
        possibilities.sort(key=lambda x: (x[0], x[1] == 'orca_trj.xyz'))
        _, origin, content, frames, source_path = possibilities[-1]
    else:
        source_path = xyz
        content, frames = saved_frames(xyz, expected)
        check(content is not None and frames == 1, f'Original XYZ invalid: {xyz}')
        origin = 'ORIGINAL_INPUT'
    return origin, frames, source_path, content


def plan():
    check(not MANIFEST.exists(), f'Manifest already exists; refusing overwrite: {MANIFEST}')
    states = slurm_states()
    rows = base.read_manifest()
    planned = []
    stats = Counter()
    unresolved = []
    INPUTS.mkdir(parents=True, exist_ok=True)
    for index, row in enumerate(rows):
        old_result = prod.RESULTS / row['xtb_case_id'] / 'result.json'
        if old_result.exists():
            prior = json.loads(old_result.read_text())
            check(prior['case_id'] == row['xtb_case_id'] and
                  prior['peptide_id'] == row['peptide_id'] and
                  prior['source_xyz_sha256'] == row['xyz_sha256'] and
                  prior['manifest_sha256'] == base.EXPECTED_MANIFEST_SHA256,
                  f'Previous-run provenance mismatch: {old_result}')
            old_status = prior['status']
        else:
            old_status = 'NOT_RUN'
        state = states[index]
        stats[(state, old_status)] += 1
        if old_status == SUCCESS:
            continue
        if state not in {'TIMEOUT', 'NODE_FAIL'}:
            unresolved.append((index, state, old_status))
            continue
        if old_status not in {'STARTED', 'NOT_RUN'}:
            unresolved.append((index, state, old_status))
            continue
        origin, nframes, source, content = select_restart(row)
        target = INPUTS / f"{row['xtb_case_id']}.xyz"
        payload = content.encode('utf-8')
        if target.exists():
            check(target.read_bytes() == payload, f'Input snapshot exists with changed data: {target}')
        else:
            with target.open('xb') as handle:
                handle.write(payload)
        planned.append({
            'recovery_id': len(planned), 'xtb_task_id': index,
            'case_id': row['xtb_case_id'], 'peptide_id': row['peptide_id'],
            'cohort': row['cohort'], 'slurm_state': state,
            'previous_status': old_status, 'restart_origin': origin,
            'restart_frames': nframes,
            'restart_source': str(source.relative_to(ROOT)),
            'restart_xyz': str(target.relative_to(ROOT)),
            'restart_sha256': sha(payload), 'source_sha256': row['xyz_sha256'],
            'charge': int(row['charge']), 'multiplicity': int(row['multiplicity']),
            'atom_count': int(row['atom_count']),
        })
    print('===== ORIGINAL SLURM + ORCA STATUS =====')
    for (state, status), count in sorted(stats.items()):
        print(f'{state:12s} {status:42s} {count:4d}')
    print('ELIGIBLE_RESTARTS:', len(planned))
    print('UNRESOLVED_SEPARATE_REVIEW:', len(unresolved))
    print('RESTART_ORIGINS:', dict(Counter(r['restart_origin'] for r in planned)))
    print('UNRESOLVED_EXAMPLES:', unresolved[:20])
    check(planned, 'No eligible interrupted tasks found')
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    with MANIFEST.open('x', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator='\n')
        writer.writeheader()
        writer.writerows(planned)
    MANIFEST.with_suffix('.sha256').write_text(
        f'{base.sha(MANIFEST)}  {MANIFEST.name}\n', encoding='utf-8')
    print('FROZEN_RECOVERY_MANIFEST:', MANIFEST)
    print('RECOVERY_ARRAY: 0-' + str(len(planned)-1))
    print('NO_QM_EXECUTED')


def read_plan():
    check(MANIFEST.is_file(), f'Missing recovery manifest: {MANIFEST}')
    sidecar = MANIFEST.with_suffix('.sha256')
    check(sidecar.is_file() and sidecar.read_text().split() == [base.sha(MANIFEST), MANIFEST.name],
          'Recovery manifest SHA256 mismatch')
    with MANIFEST.open(newline='', encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    check(all(int(r['recovery_id']) == idx for idx, r in enumerate(rows)),
          'Recovery indices not contiguous')
    return rows


def run(row):
    srcrow = base.read_manifest()[int(row['xtb_task_id'])]
    check(row['case_id'] == srcrow['xtb_case_id'] and
          row['peptide_id'] == srcrow['peptide_id'] and
          row['source_sha256'] == srcrow['xyz_sha256'] and
          int(row['charge']) == int(srcrow['charge']) and
          int(row['multiplicity']) == int(srcrow['multiplicity']),
          'Manifest provenance mismatch')
    check(int(row['atom_count']) == int(srcrow['atom_count']), 'Atom count mismatch')
    _, elements = base.verify_case(srcrow)
    source = ROOT / row['restart_xyz']
    check(source.is_file() and base.sha(source) == row['restart_sha256'],
          'Frozen restart geometry hash mismatch')
    check(base.read_xyz(source) == elements, 'Restart elements/order mismatch')
    previous = prod.RESULTS / row['case_id'] / 'result.json'
    check(not previous.exists() or json.loads(previous.read_text())['status'] != SUCCESS,
          'Original run already succeeded; refusing duplicate')
    out = OUTPUTS / row['case_id']
    out.parent.mkdir(parents=True, exist_ok=True)
    check(not out.exists(), f'Recovery result exists; refusing overwrite: {out}')
    out.mkdir(exist_ok=False)
    shutil.copyfile(source, out / 'input.xyz')
    check(base.sha(out / 'input.xyz') == row['restart_sha256'], 'Copied restart hash mismatch')
    ranks = int(os.environ.get('SLURM_NTASKS', '4'))
    check(1 <= ranks <= 16 and prod.ORCA.is_file(), 'MPI ranks or ORCA executable invalid')
    timeout = int(os.environ.get('ORCA_TIMEOUT_SECONDS', '82800'))
    inp = out / 'orca.inp'
    inp.write_text('! Native-GFN2-xTB ALPB(Water) TightOpt\n'
                   '%maxcore 12000\n'
                   '%pal\n'
                   f'  nprocs {ranks}\n'
                   'end\n'
                   '%geom\n'
                   '  MaxIter 1800\n'
                   'end\n'
                   f'* xyzfile {int(row["charge"])} {int(row["multiplicity"])} input.xyz\n',
                   encoding='utf-8')
    record = dict(row)
    record.update(status='STARTED', method=prod.MODEL,
                  recovery_kind='GEOMETRY_RESTART_NOT_OPTIMIZER_RESTART',
                  production_job_id=OLD_JOB,
                  manifest_sha256=base.EXPECTED_MANIFEST_SHA256,
                  recovery_manifest_sha256=base.sha(MANIFEST),
                  runner_sha256=base.sha(Path(__file__)),
                  orca_input_sha256=base.sha(inp),
                  orca_binary=str(prod.ORCA),
                  slurm_job_id=os.environ.get('SLURM_JOB_ID', ''),
                  slurm_array_task_id=os.environ.get('SLURM_ARRAY_TASK_ID', ''),
                  started_epoch=time.time(), chemistry_release='NO',
                  conformer_selection='NONE')
    base.write_json_atomic(out / 'result.json', record)
    error = None
    try:
        with (out / 'orca.out').open('xb') as stdout, (out / 'orca.err').open('xb') as stderr:
            completed = subprocess.run([str(prod.ORCA), 'orca.inp'], cwd=out,
                                       stdout=stdout, stderr=stderr,
                                       timeout=timeout, check=False)
        record['exit_code'] = completed.returncode
        check(completed.returncode == 0, f'ORCA exit code {completed.returncode}')
        log = (out / 'orca.out').read_text(errors='replace')
        check('ORCA TERMINATED NORMALLY' in log, 'Normal ORCA termination missing')
        check(re.search('OPTIMIZATION HAS CONVERGED', log, re.I), 'Geometry not converged')
        optimized = out / 'orca.xyz'
        check(optimized.is_file() and optimized.stat().st_size > 0, 'Optimized orca.xyz missing')
        check(base.read_xyz(optimized) == elements, 'Optimized XYZ atom order mismatch')
        record['optimized_xyz_sha256'] = base.sha(optimized)
        record['status'] = SUCCESS
        (out / SUCCESS).touch(exist_ok=False)
    except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as exc:
        error = f'{type(exc).__name__}: {exc}'
        record['status'] = 'ORCA_FAIL_OR_REVIEW'
        record['failure_reason'] = error
        (out / 'FAILED_REASON.txt').write_text(error + '\n')
    finally:
        record['finished_epoch'] = time.time()
        for name, field in [('orca.out', 'stdout_sha256'), ('orca.err', 'stderr_sha256')]:
            file = out / name
            if file.exists():
                record[field] = base.sha(file)
        base.write_json_atomic(out / 'result.json', record)
    print(f"{record['status']} {row['case_id']} {row['peptide_id']} {error or ''}", flush=True)
    return 0 if record['status'] == SUCCESS else 2


def collect():
    counts = Counter()
    for row in read_plan():
        result = OUTPUTS / row['case_id'] / 'result.json'
        if not result.exists():
            counts['NOT_RUN'] += 1
            continue
        obj = json.loads(result.read_text())
        check(obj['case_id'] == row['case_id'] and
              obj['recovery_manifest_sha256'] == base.sha(MANIFEST),
              f'Recovery provenance mismatch: {result}')
        counts[obj['status']] += 1
    print('===== ORCA NATIVE RECOVERY V1 =====')
    print('TOTAL:', sum(counts.values()))
    for key, value in sorted(counts.items()):
        print(key, value)
    print('NO_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--plan', action='store_true')
    mode.add_argument('--task-id', type=int)
    mode.add_argument('--collect', action='store_true')
    args = parser.parse_args()
    if args.plan:
        plan()
    elif args.collect:
        collect()
    else:
        rows = read_plan()
        check(0 <= args.task_id < len(rows), 'Recovery task ID out of range')
        return run(rows[args.task_id])
    return 0


if __name__ == '__main__':
    sys.exit(main())
