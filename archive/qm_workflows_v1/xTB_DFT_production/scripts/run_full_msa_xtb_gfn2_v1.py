#!/usr/bin/env python3
"""Frozen-manifest Full-MSA GFN2-xTB candidate runner (no automatic release).

All 1225 candidate geometries are independent jobs; never select one of the
32 three-conformer peptides before post-xTB independent chemistry QC.

Modes: --preflight, --pilot-ids, --task-id N, --collect.
Outputs never overwrite existing run directories or source geometries.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
MANIFEST = ROOT / 'artifacts/qm_full_msa/full_msa_xtb_candidate_manifest_v1.csv'
EXPECTED_MANIFEST_SHA256 = '74a1e99b4ea8204eed7093d2976fc265052480fa3f436887e21c9658fc592570'
RESULTS = ROOT / 'data/qm/full_msa/xtb/gfn2_alpb_water_candidates_v1'
XTB = Path('/data/users/dwalker/conda-envs/research-project/bin/xtb')
METHOD = 'GFN2-xTB_ALPB_water_tight_300K'
ALLOWED = {'UNMODIFIED', 'TERMINAL_MODIFIED'}
STATUS_PASS = 'XTB_CONVERGED_CHEMISTRY_QC_PENDING'


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def file_under_root(relative, expected_hash):
    p = Path(relative)
    need(relative and not p.is_absolute() and '..' not in p.parts,
         f'Unsafe relative file path: {relative}')
    target = (ROOT / p).resolve(strict=True)
    need(target.is_file() and target.is_relative_to(ROOT.resolve()),
         f'Input missing/outside repository: {relative}')
    need(sha(target) == expected_hash, f'SHA256 mismatch: {relative}')
    return target


def read_xyz(path):
    with Path(path).open(encoding='utf-8') as f:
        n_text = f.readline().strip()
        need(n_text.isdecimal() and int(n_text) > 0, f'Invalid XYZ header: {path}')
        n = int(n_text)
        need(bool(f.readline()), f'No XYZ comment: {path}')
        elements = []
        for i in range(n):
            fields = f.readline().split()
            need(len(fields) == 4 and re.fullmatch(r'[A-Z][a-z]?', fields[0]),
                 f'Malformed atom line {i + 1}: {path}')
            need(all(math.isfinite(float(v)) for v in fields[1:]),
                 f'Nonfinite coordinates at {i + 1}: {path}')
            elements.append(fields[0])
        need(not f.read().strip(), f'Extra XYZ records: {path}')
        return elements


def read_manifest():
    need(MANIFEST.is_file(), f'Frozen manifest missing: {MANIFEST}')
    actual = sha(MANIFEST)
    need(actual == EXPECTED_MANIFEST_SHA256, 'Pinned manifest SHA256 mismatch')
    sidecar = MANIFEST.with_suffix('.sha256')
    need(sidecar.is_file() and sidecar.read_text().split() ==
         [actual, MANIFEST.name], 'Manifest .sha256 mismatch')
    with MANIFEST.open(newline='', encoding='utf-8-sig') as f:
        rows = list(csv.DictReader(f))
    need(len(rows) == 1225, f'Expected 1225 candidates; got {len(rows)}')
    cases = set()
    by_pid = defaultdict(list)
    cohorts = Counter()
    for i, row in enumerate(rows):
        case = f'fullmsa_{i:04d}'
        need(int(row['xtb_task_id']) == i and row['xtb_case_id'] == case,
             f'Manifest index/case mismatch at {i}')
        need(case not in cases and re.fullmatch(r'DBAASP[A-Z]_[0-9]+', row['peptide_id']),
             f'Invalid case or peptide ID: {case}')
        cases.add(case)
        need(row['cohort'] in ALLOWED and row['xtb_release'] == 'NO' and
             row['xtb_status'] == 'PENDING_PREFLIGHT' and
             row['input_qc_status'] == 'INDEPENDENT_QC_VALIDATED',
             f'Invalid input/QM status at {case}')
        need(int(row['multiplicity']) == 1 and int(row['group_size']) in (1, 3),
             f'Unexpected multiplicity/group size: {case}')
        need(int(row['atom_count']) > 0 and
             re.fullmatch(r'[0-9a-f]{64}', row['xyz_sha256']) and
             re.fullmatch(r'[0-9a-f]{64}', row['pdb_sha256']),
             f'Invalid input metadata: {case}')
        by_pid[row['peptide_id']].append(row)
        cohorts[row['cohort']] += 1
    need(cohorts == {'UNMODIFIED': 1076, 'TERMINAL_MODIFIED': 149},
         f'Invalid cohort counts: {cohorts}')
    need(len(by_pid) == 1161 and Counter(map(len, by_pid.values())) == {1: 1129, 3: 32},
         'Invalid candidate multiplicities')
    for pid, group in by_pid.items():
        n = len(group)
        need(all(int(r['group_size']) == n for r in group), f'Group size mismatch: {pid}')
        if n == 3:
            need({r['candidate'] for r in group} ==
                 {'candidate_01', 'candidate_02', 'candidate_03'} and
                 len({(r['charge'], r['multiplicity'], r['element_formula'],
                       r['atom_count']) for r in group}) == 1,
                 f'Three-conformer composition mismatch: {pid}')
    return rows


def verify_case(row):
    xyz = file_under_root(row['xyz'], row['xyz_sha256'])
    file_under_root(row['pdb'], row['pdb_sha256'])
    elements = read_xyz(xyz)
    need(len(elements) == int(row['atom_count']),
         f'Atom count mismatch: {row["xtb_case_id"]}')
    formula = ''.join(f'{e}{n}' for e, n in sorted(Counter(elements).items()))
    need(formula == row['element_formula'],
         f'Element formula mismatch: {row["xtb_case_id"]}')
    meta_path = xyz.parent / 'metadata.json'
    need(meta_path.is_file(), f'Metadata missing: {xyz}')
    meta = json.loads(meta_path.read_text())
    need(str(meta.get('peptide_id', '')).upper() == row['peptide_id'],
         f'Metadata peptide mismatch: {xyz}')
    q = meta.get('charge', meta.get('total_charge'))
    need(q is not None and abs(float(q) - int(row['charge'])) < .01,
         f'Metadata charge mismatch: {xyz}')
    need(meta.get('xtb_release', 'NO') in (False, 'NO'),
         f'Source previously xTB released: {xyz}')
    return xyz, elements


def pilot_ids(rows):
    def pick(pool, target):
        need(pool, f'Missing pilot cohort near {target} atoms')
        return min(pool, key=lambda r: (abs(int(r['atom_count']) - target),
                                        r['xtb_task_id']))
    single = [r for r in rows if r['cohort'] == 'UNMODIFIED'
              and int(r['group_size']) == 1]
    original = [r for r in rows if r['source_group'] == 'TERMINAL150']
    recovered = [r for r in rows if r['source_group'] == 'TERMINAL_RECOVERY_V2']
    triple = defaultdict(list)
    for r in rows:
        if int(r['group_size']) == 3:
            triple[r['peptide_id']].append(r)
    multi = min(triple.values(), key=lambda group: (
        abs(int(group[0]['atom_count']) - 300), group[0]['peptide_id']))
    first_single = pick(single, 300)
    second_single = pick([r for r in single if r['xtb_task_id'] != first_single['xtb_task_id']], 650)
    chosen = [first_single, second_single, *multi,
              pick([r for r in original if r['n_terminus'] == 'NONE'], 300),
              pick([r for r in original if r['n_terminus'] != 'NONE'], 300),
              pick(recovered, 300)]
    ids = sorted({int(r['xtb_task_id']) for r in chosen})
    need(len(ids) == 8, f'Pilot overlap/invalid set: {ids}')
    return ids


def write_json_atomic(path, data):
    tmp = path.with_suffix('.json.tmp')
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    tmp.replace(path)


def run_job(row):
    case, pid = row['xtb_case_id'], row['peptide_id']
    source, elements = verify_case(row)
    need(XTB.is_file() and os.access(XTB, os.X_OK), f'xTB unavailable: {XTB}')
    cpus = int(os.environ.get('SLURM_CPUS_PER_TASK', '4'))
    timeout = int(os.environ.get('XTB_TIMEOUT_SECONDS', str(23 * 3600)))
    need(1 <= cpus <= 32 and 60 <= timeout <= 24 * 3600,
         'Invalid CPU count or xTB timeout')
    out = RESULTS / case
    out.parent.mkdir(parents=True, exist_ok=True)
    # Existing results (including failures) are immutable; a new version is required for reruns.
    need(not out.exists(), f'Output already exists; refusing overwrite: {out}')
    out.mkdir(exist_ok=False)
    dest = out / 'input.xyz'
    shutil.copyfile(source, dest)
    need(sha(dest) == row['xyz_sha256'], 'Input SHA mismatch after copying')
    control = out / 'xcontrol.inp'
    control.write_text('$scc\n  maxiterations=1000\n  broydamp=0.2\n$end\n',
                       encoding='utf-8')
    command = [str(XTB), 'input.xyz', '--gfn', '2',
               '--chrg', str(int(row['charge'])), '--uhf', '0',
               '--alpb', 'water', '--etemp', '300',
               '--input', 'xcontrol.inp', '--opt', 'tight',
               '--cycles', '3000', '--parallel', str(cpus)]
    record = {'status': 'STARTED', 'method': METHOD, 'case_id': case,
              'xtb_task_id': int(row['xtb_task_id']), 'peptide_id': pid,
              'cohort': row['cohort'], 'source_group': row['source_group'],
              'candidate': row['candidate'], 'group_size': int(row['group_size']),
              'charge': int(row['charge']), 'multiplicity': 1,
              'source_xyz': row['xyz'], 'source_xyz_sha256': row['xyz_sha256'],
              'manifest_sha256': EXPECTED_MANIFEST_SHA256,
              'runner_sha256': sha(Path(__file__)),
              'xtb_binary_sha256': sha(XTB),
              'input_xyz_sha256': sha(dest), 'xcontrol_sha256': sha(control),
              'command': command, 'timeout_seconds': timeout,
              'slurm_job_id': os.environ.get('SLURM_JOB_ID', ''),
              'slurm_array_task_id': os.environ.get('SLURM_ARRAY_TASK_ID', '')}
    write_json_atomic(out / 'result.json', record)
    env = os.environ.copy()
    env['OMP_NUM_THREADS'] = str(cpus)
    env['OPENBLAS_NUM_THREADS'] = '1'
    env['MKL_NUM_THREADS'] = '1'
    env['PYTHONDONTWRITEBYTECODE'] = '1'
    print(f'START {case} {pid} {row["candidate"]} charge={record["charge"]:+d} '
          f'atoms={len(elements)} timeout={timeout}s', flush=True)
    failure = None
    try:
        with (out / 'xtb_opt.out').open('xb') as stdout, \
                (out / 'xtb_opt.err').open('xb') as stderr:
            completed = subprocess.run(command, cwd=out, env=env,
                                       stdout=stdout, stderr=stderr,
                                       timeout=timeout, check=False)
        record['exit_code'] = completed.returncode
        need(completed.returncode == 0, f'xTB exit code {completed.returncode}')
        combined = (out / 'xtb_opt.out').read_text(errors='replace') + '\n' + \
                   (out / 'xtb_opt.err').read_text(errors='replace')
        need(re.search(r'^\s*normal termination of xtb\s*$', combined,
                       re.I | re.M) is not None, 'Normal xTB termination not confirmed')
        need(re.search(r'GEOMETRY\s+OPTIMIZATION\s+CONVERGED', combined, re.I)
             is not None, 'Geometry optimization convergence not confirmed')
        need(re.search(r'abnormal termination of xtb|geometry optimization did not converge|'
                       r'self consistent charge iterator did not converge|scf is not converged',
                       combined, re.I) is None, 'Convergence/failure marker present')
        optimized = out / 'xtbopt.xyz'
        need(optimized.is_file(), 'xtbopt.xyz missing')
        need(read_xyz(optimized) == elements, 'Output XYZ elements/order mismatch')
        record['xtbopt_xyz_sha256'] = sha(optimized)
        record['xtbopt_atom_count'] = len(elements)
        record['status'] = STATUS_PASS
        (out / 'XTB_CONVERGED_CHEMISTRY_QC_PENDING').touch(exist_ok=False)
    except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
        failure = f'{type(exc).__name__}: {exc}'
        record['status'] = 'XTB_FAIL_OR_REVIEW'
        record['failure_reason'] = failure
        (out / 'FAILED_REASON.txt').write_text(failure + '\n')
    finally:
        for name, key in [('xtb_opt.out', 'stdout_sha256'),
                          ('xtb_opt.err', 'stderr_sha256')]:
            if (out / name).is_file():
                record[key] = sha(out / name)
        write_json_atomic(out / 'result.json', record)
    print(f'{record["status"]} {case} {pid}' +
          (f' {failure}' if failure else ''), flush=True)
    return 0 if record['status'] == STATUS_PASS else 2


def collect(rows):
    counts = Counter()
    by_cohort = defaultdict(Counter)
    for row in rows:
        result = RESULTS / row['xtb_case_id'] / 'result.json'
        if not result.is_file():
            counts['NOT_RUN'] += 1
            continue
        obj = json.loads(result.read_text())
        need(obj['case_id'] == row['xtb_case_id'] and
             obj['manifest_sha256'] == EXPECTED_MANIFEST_SHA256 and
             obj['source_xyz_sha256'] == row['xyz_sha256'],
             f'Result provenance mismatch: {result}')
        status = obj['status']
        counts[status] += 1
        by_cohort[row['cohort']][status] += 1
    print('===== FULL-MSA xTB RESULT INVENTORY =====')
    print('TOTAL:', len(rows))
    for status, count in sorted(counts.items()):
        print(f'{status:<42} {count}')
    for cohort, entries in sorted(by_cohort.items()):
        print(cohort, dict(sorted(entries.items())))
    print('NO_AUTOMATIC_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    modes = p.add_mutually_exclusive_group(required=True)
    modes.add_argument('--preflight', action='store_true')
    modes.add_argument('--pilot-ids', action='store_true')
    modes.add_argument('--task-id', type=int)
    modes.add_argument('--collect', action='store_true')
    args = p.parse_args()
    rows = read_manifest()
    if args.pilot_ids:
        print(','.join(map(str, pilot_ids(rows))))
    elif args.preflight:
        for i, r in enumerate(rows):
            verify_case(r)
            if (i + 1) % 200 == 0:
                print(f'PREFLIGHT_VERIFIED {i + 1}/{len(rows)}', flush=True)
        ids = pilot_ids(rows)
        print('FULL_MSA_XTB_PREFLIGHT_PASS 1225/1225; NO_XTB_EXECUTED')
        print('PILOT_IDS:', ','.join(map(str, ids)))
    elif args.collect:
        collect(rows)
    else:
        need(0 <= args.task_id < 1225, 'Task ID out of range')
        sys.exit(run_job(rows[args.task_id]))


if __name__ == '__main__':
    main()
