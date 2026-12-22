#!/usr/bin/env python3
"""Freeze/run 72 Full-MSA ORCA GFN2-xTB geometric restart cases (v6.1)."""

import argparse
import csv
import json
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

import run_full_msa_xtb_gfn2_v1 as base
import run_full_msa_orca_native_gfn2_v1 as prod
import plan_run_full_msa_orca_recovery_v1 as v1
import plan_run_full_msa_orca_recovery_v2 as v2
import plan_run_full_msa_orca_geometry_recovery_v4 as v4
import plan_run_full_msa_orca_scf_recovery_v3 as v3

ROOT = base.ROOT
MANIFEST = ROOT / 'artifacts/qm_full_msa/full_msa_orca_recovery_v6_1.csv'
INPUTS = ROOT / 'data/qm/full_msa/orca_native/recovery_v6_1_inputs'
OUTPUTS = ROOT / 'data/qm/full_msa/orca_native/gfn2_alpb_water_recovery_v6_1'

FIELDS = v1.COLUMNS + [
    'prior_stage', 'prior_job_id', 'prior_result',
    'prior_result_sha256', 'restart_source_sha256',
    'v2_manifest_sha256', 'v4_manifest_sha256',
    'v6_1_driver_sha256',
]


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def no_active_old_jobs():
    p = subprocess.run(
        ['squeue', '-h', '-r', '-u',
         os.environ.get('USER', 'dwalker'), '-o', '%i'],
        capture_output=True, text=True, timeout=60, check=True,
    )
    blocked = ('21879665', '21881132', '21883225', '21894792')
    active = [
        line.strip() for line in p.stdout.splitlines()
        if any(
            line.strip() == job or line.strip().startswith(job + '_')
            for job in blocked
        )
    ]
    need(not active, f'Previous QM arrays still active: {active}')


def load_v2_rows():
    sidecar = v2.MANIFEST.with_suffix('.sha256')
    need(
        v2.MANIFEST.is_file()
        and sidecar.is_file()
        and sidecar.read_text().split()
            == [base.sha(v2.MANIFEST), v2.MANIFEST.name],
        'v2 manifest SHA mismatch'
    )
    with v2.MANIFEST.open(newline='') as f:
        rows = list(csv.DictReader(f))
    need(
        len(rows) == 192
        and all(int(row['recovery_id']) == i
                for i, row in enumerate(rows)),
        'Unexpected v2 cohort'
    )
    return rows


def load_result(path, source, expected_status=None):
    need(path.is_file(), f'Prior result missing: {path}')
    r = json.loads(path.read_text())
    need(
        r.get('case_id') == source['xtb_case_id']
        and r.get('peptide_id') == source['peptide_id']
        and r.get('manifest_sha256')
            == base.EXPECTED_MANIFEST_SHA256,
        f'Prior result provenance mismatch: {path}'
    )
    if expected_status is not None:
        need(
            r.get('status') == expected_status,
            f'Prior status changed: {path}'
        )
    return r


def plan():
    need(not MANIFEST.exists(), f'Refusing overwrite: {MANIFEST}')
    no_active_old_jobs()

    sources = base.read_manifest()
    v2rows = load_v2_rows()
    v4rows = v4.read_plan()
    v3cases = {r['case_id'] for r in v3.read_plan()}

    need(len(v3cases) == 84, 'Invalid deferred SCF cohort')

    planned, snapshots = [], []
    counts = Counter()

    def append(source, prior_folder, prior_path,
               result, stage, job_id, slurm_state):

        case = source['xtb_case_id']
        _, elements = base.verify_case(source)

        origin, restart_source, xyz, frames = v2.last_geometry(
            source, prior_folder
        )

        payload = xyz.encode('utf-8')

        need(
            frames >= 1
            and len(elements) == int(source['atom_count']),
            f'Invalid restart frame: {case}'
        )

        target = INPUTS / f'{case}.xyz'
        snapshots.append((target, payload))

        planned.append(dict(
            recovery_id=len(planned),
            xtb_task_id=int(source['xtb_task_id']),
            case_id=case,
            peptide_id=source['peptide_id'],
            cohort=source['cohort'],
            slurm_state=slurm_state,
            previous_status=result['status'],
            restart_origin=f'{stage}:{origin}',
            restart_frames=frames,
            restart_source=str(restart_source.relative_to(ROOT)),
            restart_xyz=str(target.relative_to(ROOT)),
            restart_sha256=v1.sha(payload),
            source_sha256=source['xyz_sha256'],
            charge=source['charge'],
            multiplicity=source['multiplicity'],
            atom_count=source['atom_count'],
            prior_stage=stage,
            prior_job_id=job_id,
            prior_result=str(prior_path.relative_to(ROOT)),
            prior_result_sha256=base.sha(prior_path),
            restart_source_sha256=base.sha(restart_source),
            v2_manifest_sha256=base.sha(v2.MANIFEST),
            v4_manifest_sha256=base.sha(v4.MANIFEST),
            v6_1_driver_sha256=base.sha(Path(__file__)),
        ))

    for old in v2rows:
        source = sources[int(old['xtb_task_id'])]

        need(
            source['xtb_case_id'] == old['case_id']
            and source['peptide_id'] == old['peptide_id'],
            'v2 case mismatch'
        )

        case = old['case_id']
        path = v2.OUTPUTS / case / 'result.json'
        result = load_result(path, source)

        need(
            result.get('recovery_manifest_sha256')
                == base.sha(v2.MANIFEST),
            f'v2 result SHA provenance mismatch: {case}'
        )

        if result['status'] == prod.SUCCESS:
            counts['V2_SUCCESS'] += 1
        else:
            need(
                result['status'] == prod.FAIL,
                f'Unexpected v2 status: {case}'
            )
            if 'TimeoutExpired' in result.get('failure_reason', ''):
                counts['V2_TIMEOUT'] += 1
                append(
                    source, v2.OUTPUTS / case, path, result,
                    'V2_TIMEOUT', '21879665', 'FAILED'
                )
            else:
                counts['V2_OTHER_FAILURE'] += 1

    for index, old in enumerate(v4rows):
        source = sources[int(old['xtb_task_id'])]
        case = old['case_id']

        need(
            source['xtb_case_id'] == case,
            f'v4 case mismatch: {case}'
        )

        path = v4.OUTPUTS / case / 'result.json'
        result = load_result(path, source)

        need(
            result.get('recovery_manifest_sha256')
                == base.sha(v4.MANIFEST),
            f'v4 result SHA provenance mismatch: {case}'
        )

        if result['status'] == prod.SUCCESS:
            counts['V4_SUCCESS'] += 1
        else:
            need(
                index == 2 and result['status'] == 'STARTED',
                f'Unexpected unfinished v4 task: {case}'
            )
            counts['V4_CANCELLED'] += 1

            append(
                source, v4.OUTPUTS / case, path, result,
                'V4_CANCELLED', '21883225', 'CANCELLED'
            )

    cases = {r['case_id'] for r in planned}

    need(
        counts == {
            'V2_SUCCESS': 72,
            'V2_TIMEOUT': 71,
            'V2_OTHER_FAILURE': 49,
            'V4_SUCCESS': 2,
            'V4_CANCELLED': 1,
        },
        f'Unexpected counts: {counts}'
    )

    need(
        len(cases) == len(planned) == 72
        and not cases & v3cases,
        'Invalid / overlapping v6.1 cases'
    )

    INPUTS.mkdir(parents=True, exist_ok=True)

    for target, payload in snapshots:
        if target.exists():
            need(
                target.read_bytes() == payload,
                f'Snapshot changed: {target}'
            )
        else:
            with target.open('xb') as stream:
                stream.write(payload)

    MANIFEST.parent.mkdir(parents=True, exist_ok=True)

    with MANIFEST.open(
        'x', newline='', encoding='utf-8'
    ) as stream:
        writer = csv.DictWriter(
            stream, fieldnames=FIELDS, lineterminator='\n'
        )
        writer.writeheader()
        writer.writerows(planned)

    MANIFEST.with_suffix('.sha256').write_text(
        f'{base.sha(MANIFEST)}  {MANIFEST.name}\n',
        encoding='utf-8'
    )

    print('V6_1_PLAN_PASS 72/72; v2_timeouts=71; v4_cancelled=1')
    print('NO_QM_EXECUTED; NO_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION')


def setup_v1():
    v1.MANIFEST = MANIFEST
    v1.OUTPUTS = OUTPUTS
    # The inherited generic metadata field identifies both parent arrays.
    v1.OLD_JOB = '21879665+21883225'


def verify_row(row, all_sources):
    src = all_sources[int(row['xtb_task_id'])]
    case = row['case_id']

    need(
        src['xtb_case_id'] == case
        and src['peptide_id'] == row['peptide_id']
        and src['xyz_sha256'] == row['source_sha256']
        and int(src['charge']) == int(row['charge'])
        and int(src['multiplicity']) == int(row['multiplicity'])
        and int(src['atom_count']) == int(row['atom_count']),
        f'Source manifest mismatch: {case}'
    )

    _, elements = base.verify_case(src)

    xyz = ROOT / row['restart_xyz']
    prev_xyz = ROOT / row['restart_source']
    prev_result = ROOT / row['prior_result']

    need(
        xyz.is_file()
        and base.sha(xyz) == row['restart_sha256']
        and base.read_xyz(xyz) == elements
        and prev_xyz.is_file()
        and base.sha(prev_xyz) == row['restart_source_sha256']
        and prev_result.is_file()
        and base.sha(prev_result) == row['prior_result_sha256'],
        f'Restart provenance changed: {case}'
    )

    need(
        row['v2_manifest_sha256'] == base.sha(v2.MANIFEST)
        and row['v4_manifest_sha256'] == base.sha(v4.MANIFEST),
        'Frozen parent manifest changed'
    )

    need(
        row['v6_1_driver_sha256'] == base.sha(Path(__file__)),
        'v6.1 driver changed since manifest freeze'
    )

    prior = load_result(
        prev_result, src, row['previous_status']
    )

    need(
        prior.get('status') != prod.SUCCESS,
        f'Case already passed: {case}'
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)

    modes.add_argument('--plan', action='store_true')
    modes.add_argument('--preflight', action='store_true')
    modes.add_argument('--collect', action='store_true')
    modes.add_argument('--task-id', type=int)

    args = parser.parse_args()

    if args.plan:
        plan()
        return 0

    setup_v1()
    rows = v1.read_plan()

    need(len(rows) == 72, 'Expected 72 v6.1 rows')

    if args.collect:
        counts = Counter()

        for row in rows:
            path = OUTPUTS / row['case_id'] / 'result.json'
            result = (
                json.loads(path.read_text())
                if path.is_file() else {}
            )

            if result:
                need(
                    result.get('recovery_manifest_sha256')
                        == base.sha(MANIFEST),
                    f'Result manifest mismatch: {row["case_id"]}'
                )

            counts[result.get('status', 'NOT_RUN')] += 1

        print('===== ORCA RECOVERY V6.1 =====')

        for status, count in sorted(counts.items()):
            print(f'{status:<42} {count:4d}')

        print('TOTAL:', sum(counts.values()))
        return 0

    if args.preflight:
        no_active_old_jobs()
        sources = base.read_manifest()

        for row in rows:
            verify_row(row, sources)

        print('V6_1_PREFLIGHT_PASS 72/72; NO_QM_EXECUTED')
        return 0

    need(
        args.task_id is not None
        and 0 <= args.task_id < 72,
        'Task ID must be 0..71'
    )

    need(
        int(os.environ.get('SLURM_NTASKS', '0')) == 8,
        'v6.1 requires 8 MPI ranks'
    )

    row = rows[args.task_id]
    verify_row(row, base.read_manifest())

    return v1.run(row)


if __name__ == '__main__':
    sys.exit(main())
