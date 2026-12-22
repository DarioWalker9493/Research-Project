#!/usr/bin/env python3
"""Full-MSA ORCA 6.1.1 native GFN2-xTB ALPB(water) array runner.

Run all 1225 frozen candidate rows independently. Read-only input validation,
new output root, no automatic chemistry release or conformer selection.
Depends on the existing validated standalone manifest/preflight code, but
NEVER calls the standalone xTB executable.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import run_full_msa_xtb_gfn2_v1 as base

ROOT = base.ROOT
ORCA = Path('/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg/orca')
RESULTS = ROOT / 'data/qm/full_msa/orca_native/gfn2_alpb_water_candidates_v1'
SUCCESS = 'ORCA_CONVERGED_CHEMISTRY_QC_PENDING'
FAIL = 'ORCA_FAIL_OR_REVIEW'
MODEL = 'ORCA6.1.1_Native-GFN2-xTB_ALPB(Water)_TightOpt'


def require(test, message):
    if not test:
        raise ValueError(message)


def run(row):
    case, pid = row['xtb_case_id'], row['peptide_id']
    src, elements = base.verify_case(row)
    require(ORCA.is_file() and os.access(ORCA, os.X_OK), f'ORCA binary unavailable: {ORCA}')
    ranks = int(os.environ.get('SLURM_NTASKS', '4'))
    timeout = int(os.environ.get('ORCA_TIMEOUT_SECONDS', '82800'))
    require(1 <= ranks <= 16 and 60 <= timeout <= 24 * 3600,
            'Invalid MPI rank count or ORCA timeout')
    out = RESULTS / case
    out.parent.mkdir(parents=True, exist_ok=True)
    require(not out.exists(), f'Output exists; do NOT overwrite: {out}')
    out.mkdir(exist_ok=False)

    input_xyz = out / 'input.xyz'
    shutil.copyfile(src, input_xyz)
    require(base.sha(input_xyz) == row['xyz_sha256'], 'Copied input SHA mismatch')
    inp = out / 'orca.inp'
    inp.write_text(
        '! Native-GFN2-xTB ALPB(Water) TightOpt\n'
        '%maxcore 12000\n'
        '%pal\n'
        f'  nprocs {ranks}\n'
        'end\n'
        '%geom\n'
        '  MaxIter 1800\n'
        'end\n'
        f'* xyzfile {int(row["charge"])} {int(row["multiplicity"])} input.xyz\n',
        encoding='utf-8')
    command = [str(ORCA), 'orca.inp']
    record = {
        'status': 'STARTED', 'case_id': case, 'xtb_task_id': int(row['xtb_task_id']),
        'peptide_id': pid, 'cohort': row['cohort'], 'source_group': row['source_group'],
        'candidate': row['candidate'], 'group_size': int(row['group_size']),
        'charge': int(row['charge']), 'multiplicity': int(row['multiplicity']),
        'atom_count': len(elements), 'method': MODEL, 'mpi_ranks': ranks,
        'source_xyz': row['xyz'], 'source_xyz_sha256': row['xyz_sha256'],
        'input_xyz_sha256': base.sha(input_xyz), 'orca_input_sha256': base.sha(inp),
        'manifest_sha256': base.EXPECTED_MANIFEST_SHA256,
        'runner_sha256': base.sha(Path(__file__)),
        'orca_binary': str(ORCA), 'command': command,
        'slurm_job_id': os.environ.get('SLURM_JOB_ID', ''),
        'slurm_array_task_id': os.environ.get('SLURM_ARRAY_TASK_ID', ''),
        'timeout_seconds': timeout, 'started_epoch': time.time(),
        'chemistry_release': 'NO', 'conformer_selection': 'NONE',
    }
    base.write_json_atomic(out / 'result.json', record)
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    print(f'START {case} {pid} {row["candidate"]} q={record["charge"]:+d} '
          f'natoms={len(elements)} mpi={ranks} timeout={timeout}', flush=True)
    error = None
    try:
        with (out / 'orca.out').open('xb') as stdout, (out / 'orca.err').open('xb') as stderr:
            completed = subprocess.run(command, cwd=out, env=env, stdout=stdout,
                                       stderr=stderr, timeout=timeout, check=False)
        record['exit_code'] = completed.returncode
        require(completed.returncode == 0, f'ORCA exit code {completed.returncode}')
        log = (out / 'orca.out').read_text(errors='replace')
        require('ORCA TERMINATED NORMALLY' in log, 'Normal ORCA termination missing')
        require(re.search(r'OPTIMIZATION HAS CONVERGED', log, re.I) is not None,
                'ORCA geometry optimization not confirmed converged')
        xyz_out = out / 'orca.xyz'
        require(xyz_out.is_file() and xyz_out.stat().st_size > 0,
                'Optimized orca.xyz missing')
        require(base.read_xyz(xyz_out) == elements,
                'Optimized XYZ atom count/order/elements differ from input')
        record['optimized_xyz_sha256'] = base.sha(xyz_out)
        record['status'] = SUCCESS
        (out / SUCCESS).touch(exist_ok=False)
    except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
        error = f'{type(exc).__name__}: {exc}'
        record['status'] = FAIL
        record['failure_reason'] = error
        (out / 'FAILED_REASON.txt').write_text(error + '\n')
    finally:
        record['finished_epoch'] = time.time()
        record['elapsed_seconds'] = round(record['finished_epoch'] - record['started_epoch'], 2)
        for name, field in [('orca.out', 'stdout_sha256'), ('orca.err', 'stderr_sha256')]:
            p = out / name
            if p.is_file():
                record[field] = base.sha(p)
        base.write_json_atomic(out / 'result.json', record)
    print(f'{record["status"]} {case} {pid}' + (f' {error}' if error else ''), flush=True)
    return 0 if record['status'] == SUCCESS else 2


def collect(rows):
    counts = Counter()
    groups = {}
    for row in rows:
        path = RESULTS / row['xtb_case_id'] / 'result.json'
        if not path.exists():
            status = 'NOT_RUN'
        else:
            obj = json.loads(path.read_text())
            require(obj['case_id'] == row['xtb_case_id'] and
                    obj['peptide_id'] == row['peptide_id'] and
                    obj['source_xyz_sha256'] == row['xyz_sha256'] and
                    obj['manifest_sha256'] == base.EXPECTED_MANIFEST_SHA256,
                    f'Result provenance mismatch: {path}')
            status = obj['status']
        counts[status] += 1
        groups.setdefault(row['cohort'], Counter())[status] += 1
    print('===== FULL-MSA ORCA NATIVE xTB INVENTORY =====')
    print('TOTAL:', len(rows))
    for k, n in sorted(counts.items()):
        print(f'{k:42s} {n:5d}')
    for k, statuses in sorted(groups.items()):
        print(k, dict(sorted(statuses.items())))
    print('NO_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    cmd = parser.add_mutually_exclusive_group(required=True)
    cmd.add_argument('--task-id', type=int)
    cmd.add_argument('--preflight', action='store_true')
    cmd.add_argument('--collect', action='store_true')
    args = parser.parse_args()
    rows = base.read_manifest()
    if args.preflight:
        require(ORCA.is_file() and os.access(ORCA, os.X_OK),
                f'ORCA binary unavailable: {ORCA}')
        for index, row in enumerate(rows):
            base.verify_case(row)
            if (index + 1) % 200 == 0:
                print(f'ORCA_PREFLIGHT_VERIFIED {index+1}/1225', flush=True)
        print('FULL_MSA_ORCA_PREFLIGHT_PASS 1225/1225; NO_QM_EXECUTED')
    elif args.collect:
        collect(rows)
    else:
        require(0 <= args.task_id < len(rows), 'Task ID out of range')
        return run(rows[args.task_id])
    return 0


if __name__ == '__main__':
    sys.exit(main())
