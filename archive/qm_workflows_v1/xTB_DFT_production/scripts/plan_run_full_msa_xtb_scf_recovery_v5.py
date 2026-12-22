#!/usr/bin/env python3
"""Frozen 84-case standalone GFN2-xTB SCF recovery from ORCA v3 snapshots."""

import argparse
import csv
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
import plan_run_full_msa_orca_scf_recovery_v3 as v3
import run_full_msa_orca_native_gfn2_v1 as orca

ROOT = base.ROOT
MANIFEST = ROOT / 'artifacts/qm_full_msa/full_msa_xtb_scf_recovery_v5.csv'
INPUTS = ROOT / 'data/qm/full_msa/xtb/scf_recovery_v5_inputs'
OUTPUTS = ROOT / 'data/qm/full_msa/xtb/gfn2_alpb_water_scf_recovery_v5'
V3_JOB = '21881132'
OLD_XTB_RESULTS = base.RESULTS
SUCCESS = base.STATUS_PASS
FAIL = 'XTB_FAIL_OR_REVIEW'

COLUMNS = [
    'recovery_id', 'xtb_task_id', 'case_id', 'peptide_id',
    'charge', 'multiplicity', 'atom_count', 'cohort',
    'source_xyz_sha256', 'v3_restart_xyz', 'v3_restart_sha256',
    'restart_xyz', 'restart_sha256', 'v3_manifest_sha256',
    'old_xtb_status', 'old_xtb_result_sha256',
]


def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def read_json(path):
    return json.loads(path.read_text()) if path.is_file() else {}


def no_active_jobs(jobid):
    """Check active user jobs without querying expired job IDs."""

    user = os.environ.get('USER', 'dwalker')

    p = subprocess.run(
        ['squeue', '-h', '-r', '-u', user, '-o', '%i'],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )

    need(
        p.returncode == 0,
        f'squeue failed: {p.stderr.strip()}'
    )

    wanted = str(jobid)

    active = [
        job.strip()
        for job in p.stdout.splitlines()
        if (
            job.strip() == wanted
            or (
                wanted.isdecimal()
                and job.strip().startswith(wanted + '_')
            )
        )
    ]

    need(
        not active,
        f'Previous job still active: {active}'
    )


def old_xtb_status(row, check_live=True):
    previous = OLD_XTB_RESULTS / row['case_id'] / 'result.json'
    record = read_json(previous)
    status = record.get('status', 'NOT_RUN')

    need(
        status in {'NOT_RUN', FAIL, 'STARTED'},
        f'Unexpected prior xTB status for {row["case_id"]}: {status}'
    )

    if record:
        need(
            record.get('case_id') == row['case_id']
            and record.get('peptide_id') == row['peptide_id']
            and record.get('manifest_sha256')
                == base.EXPECTED_MANIFEST_SHA256
            and record.get('source_xyz_sha256')
                == row['source_xyz_sha256'],
            f'Prior standalone xTB provenance mismatch: {previous}'
        )

        if status == 'STARTED' and check_live:
            jid = record.get('slurm_job_id')
            task = record.get('slurm_array_task_id')
            need(
                jid,
                f'Prior STARTED xTB missing SLURM job ID: {previous}'
            )
            no_active_jobs(
                f'{jid}_{task}'
                if task != '' and task is not None else jid
            )

    return status, base.sha(previous) if record else ''


def make_plan():
    need(
        not MANIFEST.exists(),
        f'Refusing overwrite: {MANIFEST}'
    )

    no_active_jobs(V3_JOB)

    v3rows = v3.read_plan()
    sources = base.read_manifest()

    need(len(v3rows) == 84, 'Expected 84 frozen v3 candidates')

    planned = []
    snapshots = []
    previous_counts = Counter()

    for i, old in enumerate(v3rows):
        source = sources[int(old['xtb_task_id'])]
        case = old['case_id']

        need(
            case == source['xtb_case_id']
            and old['peptide_id'] == source['peptide_id'],
            f'v3/source manifest mismatch: {case}'
        )

        _, elements = base.verify_case(source)

        previous_xyz = ROOT / old['restart_xyz']

        need(
            previous_xyz.is_file()
            and base.sha(previous_xyz) == old['restart_sha256']
            and base.read_xyz(previous_xyz) == elements,
            f'Invalid v3 immutable restart: {case}'
        )

        previous_v3 = read_json(
            v3.OUTPUTS / case / 'result.json'
        )

        need(
            previous_v3.get('status') in {orca.FAIL, 'STARTED'},
            f'Unexpected v3 status / successful job: {case}'
        )

        need(
            previous_v3.get('recovery_manifest_sha256')
                == base.sha(v3.MANIFEST),
            f'Invalid v3 result provenance: {case}'
        )

        prior_status, prior_sha = old_xtb_status({
            'case_id': case,
            'peptide_id': source['peptide_id'],
            'source_xyz_sha256': source['xyz_sha256']
        }, check_live=True)

        previous_counts[prior_status] += 1

        target = INPUTS / f'{case}.xyz'
        payload = previous_xyz.read_bytes()

        snapshots.append((target, payload))

        planned.append({
            'recovery_id': i,
            'xtb_task_id': int(old['xtb_task_id']),
            'case_id': case,
            'peptide_id': source['peptide_id'],
            'charge': int(source['charge']),
            'multiplicity': int(source['multiplicity']),
            'atom_count': int(source['atom_count']),
            'cohort': source['cohort'],
            'source_xyz_sha256': source['xyz_sha256'],
            'v3_restart_xyz': old['restart_xyz'],
            'v3_restart_sha256': old['restart_sha256'],
            'restart_xyz': str(target.relative_to(ROOT)),
            'restart_sha256': base.sha(previous_xyz),
            'v3_manifest_sha256': base.sha(v3.MANIFEST),
            'old_xtb_status': prior_status,
            'old_xtb_result_sha256': prior_sha,
        })

    need(
        len(planned) == len({
            r['case_id'] for r in planned
        }) == 84,
        'Expected 84 unique v5 cases'
    )

    need(
        previous_counts == {
            'NOT_RUN': 80,
            FAIL: 3,
            'STARTED': 1
        },
        f'Previous xTB cohort changed: {dict(previous_counts)}'
    )

    INPUTS.mkdir(parents=True, exist_ok=True)

    for path, payload in snapshots:
        if path.exists():
            need(
                path.read_bytes() == payload,
                f'Frozen snapshot changed: {path}'
            )
        else:
            with path.open('xb') as stream:
                stream.write(payload)

    MANIFEST.parent.mkdir(parents=True, exist_ok=True)

    with MANIFEST.open(
        'x', newline='', encoding='utf-8'
    ) as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=COLUMNS,
            lineterminator='\n'
        )
        writer.writeheader()
        writer.writerows(planned)

    MANIFEST.with_suffix('.sha256').write_text(
        f'{base.sha(MANIFEST)}  {MANIFEST.name}\n',
        encoding='utf-8'
    )

    print('XTB_V5_PLAN_PASS 84/84')
    print('PRIOR_STANDALONE_XTB:', dict(previous_counts))
    print('ARRAY=0-83; 8_OPENMP_THREADS; NO_QM_EXECUTED')


def read_plan():
    need(
        MANIFEST.is_file(),
        f'Frozen v5 manifest missing: {MANIFEST}'
    )

    sidecar = MANIFEST.with_suffix('.sha256')

    need(
        sidecar.is_file()
        and sidecar.read_text().split()
            == [base.sha(MANIFEST), MANIFEST.name],
        'v5 checksum mismatch'
    )

    with MANIFEST.open(
        newline='', encoding='utf-8'
    ) as stream:
        rows = list(csv.DictReader(stream))

    need(
        len(rows) == 84
        and len({r['case_id'] for r in rows}) == 84,
        'Expected 84 unique v5 cases'
    )

    for i, row in enumerate(rows):
        need(
            int(row['recovery_id']) == i,
            f'Invalid row ordering: {i}'
        )

    need(
        all(
            r['v3_manifest_sha256'] == base.sha(v3.MANIFEST)
            for r in rows
        ),
        'v3 manifest provenance mismatch'
    )

    return rows


def verify_snapshot(row):
    source = base.read_manifest()[
        int(row['xtb_task_id'])
    ]

    _, elements = base.verify_case(source)

    need(
        source['xtb_case_id'] == row['case_id']
        and source['peptide_id'] == row['peptide_id']
        and source['xyz_sha256'] == row['source_xyz_sha256']
        and int(source['charge']) == int(row['charge'])
        and int(source['multiplicity'])
            == int(row['multiplicity'])
        and int(source['atom_count'])
            == int(row['atom_count']),
        f'Source manifest mismatch: {row["case_id"]}'
    )

    xyz = ROOT / row['restart_xyz']
    old = ROOT / row['v3_restart_xyz']

    need(
        xyz.is_file()
        and old.is_file()
        and base.sha(xyz) == row['restart_sha256']
        and base.sha(old) == row['v3_restart_sha256']
        and row['restart_sha256']
            == row['v3_restart_sha256']
        and base.read_xyz(xyz) == elements,
        f'Frozen XYZ mismatch: {row["case_id"]}'
    )

    old_json = (
        OLD_XTB_RESULTS / row['case_id'] / 'result.json'
    )

    need(
        (
            base.sha(old_json)
            if old_json.is_file() else ''
        ) == row['old_xtb_result_sha256'],
        f'Previous xTB result changed: {row["case_id"]}'
    )

    need(
        read_json(
            v3.OUTPUTS / row['case_id'] / 'result.json'
        ).get('status') != orca.SUCCESS,
        f'v3 subsequently succeeded: {row["case_id"]}'
    )

    return xyz, elements


def execute(row):
    xyz, elements = verify_snapshot(row)

    cpus = int(os.environ.get('SLURM_CPUS_PER_TASK', '0'))
    timeout = int(
        os.environ.get('XTB_TIMEOUT_SECONDS', '82800')
    )

    need(cpus == 8, 'Expected 8 OpenMP CPUs')
    need(60 <= timeout <= 82800, 'Unexpected xTB timeout')

    need(
        base.XTB.is_file()
        and os.access(base.XTB, os.X_OK),
        f'xTB binary unavailable: {base.XTB}'
    )

    out = OUTPUTS / row['case_id']
    out.parent.mkdir(parents=True, exist_ok=True)

    need(
        not out.exists(),
        f'Output already exists; refusing overwrite: {out}'
    )

    out.mkdir(exist_ok=False)
    shutil.copyfile(xyz, out / 'input.xyz')

    need(
        base.sha(out / 'input.xyz') == row['restart_sha256'],
        'Copied input XYZ checksum changed'
    )

    control = out / 'xcontrol.inp'

    control.write_text(
        '$scc\n'
        '  maxiterations=1000\n'
        '  broydamp=0.2\n'
        '$end\n'
    )

    command = [
        str(base.XTB),
        'input.xyz',
        '--gfn', '2',
        '--chrg', str(int(row['charge'])),
        '--uhf', '0',
        '--alpb', 'water',
        '--etemp', '300',
        '--input', 'xcontrol.inp',
        '--opt', 'tight',
        '--cycles', '3000',
        '--parallel', str(cpus),
    ]

    record = dict(row)

    record.update(
        status='STARTED',
        method=base.METHOD,
        intervention=(
            'Standalone GFN2-xTB; Broyden 0.2; '
            'ORCA-v3 frozen XYZ'
        ),
        manifest_sha256=base.EXPECTED_MANIFEST_SHA256,
        recovery_manifest_sha256=base.sha(MANIFEST),
        runner_sha256=base.sha(Path(__file__)),
        xtb_binary_sha256=base.sha(base.XTB),
        input_xyz_sha256=base.sha(out / 'input.xyz'),
        xcontrol_sha256=base.sha(control),
        command=command,
        cpus=cpus,
        timeout_seconds=timeout,
        slurm_job_id=os.environ.get('SLURM_JOB_ID', ''),
        slurm_array_task_id=os.environ.get(
            'SLURM_ARRAY_TASK_ID', ''
        ),
        chemistry_release='NO',
        conformer_selection='NONE',
        started_epoch=time.time(),
    )

    base.write_json_atomic(out / 'result.json', record)

    env = os.environ.copy()

    env.update(
        OMP_NUM_THREADS=str(cpus),
        OPENBLAS_NUM_THREADS='1',
        MKL_NUM_THREADS=str(cpus),
        OMP_MAX_ACTIVE_LEVELS='1',
        OMP_STACKSIZE='4G',
        PYTHONDONTWRITEBYTECODE='1'
    )

    error = None

    try:
        with (out / 'xtb_opt.out').open('xb') as stdout, \
             (out / 'xtb_opt.err').open('xb') as stderr:

            completed = subprocess.run(
                command,
                cwd=out,
                env=env,
                stdout=stdout,
                stderr=stderr,
                check=False,
                timeout=timeout
            )

        record['exit_code'] = completed.returncode

        need(
            completed.returncode == 0,
            f'xTB exit code {completed.returncode}'
        )

        output_text = (
            (out / 'xtb_opt.out').read_text(errors='replace')
            + '\n'
            + (out / 'xtb_opt.err').read_text(errors='replace')
        )

        need(
            re.search(
                r'^\s*normal termination of xtb\s*$',
                output_text,
                re.I | re.M
            ),
            'Normal xTB termination missing'
        )

        need(
            re.search(
                r'GEOMETRY\s+OPTIMIZATION\s+CONVERGED',
                output_text,
                re.I
            ),
            'xTB TightOpt convergence missing'
        )

        need(
            not re.search(
                r'abnormal termination of xtb|'
                r'geometry optimization did not converge|'
                r'self consistent charge iterator did not converge|'
                r'scf is not converged',
                output_text,
                re.I
            ),
            'xTB failure marker present'
        )

        optimized = out / 'xtbopt.xyz'

        need(
            optimized.is_file()
            and base.read_xyz(optimized) == elements,
            'Optimized XYZ missing / atom order mismatch'
        )

        record['xtbopt_xyz_sha256'] = base.sha(optimized)
        record['status'] = SUCCESS

        (out / SUCCESS).touch(exist_ok=False)

    except (
        OSError, ValueError, RuntimeError,
        subprocess.TimeoutExpired
    ) as exc:
        error = f'{type(exc).__name__}: {exc}'

        record['status'] = FAIL
        record['failure_reason'] = error

        (out / 'FAILED_REASON.txt').write_text(
            error + '\n'
        )

    finally:
        record['finished_epoch'] = time.time()

        for name, key in [
            ('xtb_opt.out', 'stdout_sha256'),
            ('xtb_opt.err', 'stderr_sha256')
        ]:
            file = out / name

            if file.is_file():
                record[key] = base.sha(file)

        base.write_json_atomic(
            out / 'result.json', record
        )

    print(
        record['status'],
        row['case_id'],
        row['peptide_id'],
        error or '',
        flush=True
    )

    return 0 if record['status'] == SUCCESS else 2


def collect(rows):
    counts = Counter()

    for row in rows:
        result = read_json(
            OUTPUTS / row['case_id'] / 'result.json'
        )

        if result:
            need(
                result.get('recovery_manifest_sha256')
                    == base.sha(MANIFEST),
                f'v5 result provenance mismatch: {row["case_id"]}'
            )

        counts[result.get('status', 'NOT_RUN')] += 1

    print('===== STANDALONE GFN2-xTB RECOVERY V5 =====')
    print('TOTAL:', len(rows))

    for status, n in sorted(counts.items()):
        print(f'{status:<43} {n:4}')

    print('NO_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION')


def main():
    p = argparse.ArgumentParser(description=__doc__)

    modes = p.add_mutually_exclusive_group(required=True)

    modes.add_argument('--plan', action='store_true')
    modes.add_argument('--preflight', action='store_true')
    modes.add_argument('--collect', action='store_true')
    modes.add_argument('--task-id', type=int)

    args = p.parse_args()

    if args.plan:
        make_plan()
        return 0

    rows = read_plan()

    if args.preflight:
        no_active_jobs(V3_JOB)

        for row in rows:
            verify_snapshot(row)

            if row['old_xtb_status'] == 'STARTED':
                old_xtb_status(row, check_live=True)

        print('XTB_V5_PREFLIGHT_PASS 84/84; NO_QM_EXECUTED')

    elif args.collect:
        collect(rows)

    else:
        need(
            args.task_id is not None
            and 0 <= args.task_id < 84,
            'Task must be 0..83'
        )

        return execute(rows[args.task_id])

    return 0


if __name__ == '__main__':
    sys.exit(main())
