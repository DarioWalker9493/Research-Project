#!/usr/bin/env python3
"""Freeze/restart Full-MSA ORCA TightOpt v2 for interrupted jobs only."""
import argparse
import csv
import json
import re
import subprocess
import sys
from pathlib import Path
from collections import Counter
import run_full_msa_xtb_gfn2_v1 as base
import run_full_msa_orca_native_gfn2_v1 as prod
import plan_run_full_msa_orca_recovery_v1 as v1

ROOT = base.ROOT
MANIFEST = ROOT / 'artifacts/qm_full_msa/full_msa_orca_native_recovery_v2.csv'
INPUTS = ROOT / 'data/qm/full_msa/orca_native/recovery_v2_inputs'
OUTPUTS = ROOT / 'data/qm/full_msa/orca_native/gfn2_alpb_water_recovery_v2'


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def read_result(folder, case, source):
    f = folder / case / 'result.json'
    if not f.is_file():
        return {}
    r = json.loads(f.read_text())
    need(r['case_id'] == case and r['peptide_id'] == source['peptide_id']
         and r['manifest_sha256'] == base.EXPECTED_MANIFEST_SHA256,
         f'Result provenance mismatch: {f}')
    return r


def sacct_v1():
    p = subprocess.run(['sacct','-X','-P','-n','-j','21787983',
                        '--format=JobID%40,State%30'],
                       text=True, capture_output=True, check=True)
    states = {}
    for line in p.stdout.splitlines():
        cols = line.split('|')
        m = re.fullmatch(r'21787983_(\d+)', cols[0].strip())
        if m:
            i = int(m.group(1))
            need(i not in states, f'Duplicate task: {i}')
            states[i] = cols[1].strip().split()[0].rstrip('+')
    need(set(states) == set(range(896)), f'Expected 896 v1 tasks, got {len(states)}')
    need(not {'RUNNING','PENDING','CONFIGURING'} & set(states.values()),
         'Recovery v1 has unfinished tasks')
    return states


def last_geometry(source, folder):
    original, atoms = base.verify_case(source)
    valid = []
    for name in ('orca_trj.xyz','orca.xyz'):
        p = folder / name
        xyz, frames = v1.saved_frames(p, atoms)
        if xyz is not None:
            valid.append((p.stat().st_mtime_ns, name == 'orca.xyz', p, xyz, frames))
    if valid:
        _, _, p, xyz, frames = max(valid)
        origin = p.name
    else:
        p = folder / 'input.xyz'
        if not p.is_file():
            p = original
        xyz, frames = v1.saved_frames(p, atoms)
        need(xyz is not None and frames == 1, f'No valid restart: {source["xtb_case_id"]}')
        origin = 'INPUT'
    return origin, p, xyz, frames


def plan():
    need(not MANIFEST.exists(), f'Refusing to overwrite {MANIFEST}')
    rows = base.read_manifest()
    v1rows = v1.read_plan()
    by_case = {r['case_id']: r for r in v1rows}
    need(len(by_case) == len(v1rows) == 896, 'Invalid v1 manifest')
    states = sacct_v1()
    counts = Counter()
    selected = []
    for i, source in enumerate(rows):
        case = source['xtb_case_id']
        a = read_result(prod.RESULTS, case, source)
        b = read_result(v1.OUTPUTS, case, source)
        if a.get('status') == prod.SUCCESS:
            counts['PASS_ORIGINAL'] += 1
            continue
        if b.get('status') == prod.SUCCESS:
            counts['PASS_V1'] += 1
            continue
        if case in by_case:
            state = states[int(by_case[case]['recovery_id'])]
            if state == 'TIMEOUT' and b.get('status') == 'STARTED':
                kind, stage, prev = 'V1_TIMEOUT', v1.OUTPUTS / case, 'STARTED'
            elif state == 'NODE_FAIL' and not b:
                kind, stage, prev = 'V1_NODE_FAIL', v1.OUTPUTS / case, 'NOT_RUN'
            else:
                counts['SEPARATE_REVIEW_V1'] += 1
                continue
        elif a.get('status') == prod.FAIL and 'TimeoutExpired' in a.get('failure_reason',''):
            kind, stage, prev, state = 'ORIGINAL_TIMEOUT', prod.RESULTS / case, prod.FAIL, 'TIMEOUT'
        else:
            counts['SEPARATE_REVIEW_ORIGINAL'] += 1
            continue
        origin, path, xyz, frames = last_geometry(source, stage)
        target = INPUTS / (case + '.xyz')
        row = dict(recovery_id=len(selected), xtb_task_id=i, case_id=case,
                   peptide_id=source['peptide_id'], cohort=source['cohort'],
                   slurm_state=state, previous_status=prev,
                   restart_origin=kind + ':' + origin, restart_frames=frames,
                   restart_source=str(path.relative_to(ROOT)),
                   restart_xyz=str(target.relative_to(ROOT)),
                   restart_sha256=v1.sha(xyz.encode()),
                   source_sha256=source['xyz_sha256'], charge=source['charge'],
                   multiplicity=source['multiplicity'], atom_count=source['atom_count'])
        selected.append((row, xyz))
        counts[kind] += 1
    print('===== RECOVERY V2 COHORT AUDIT =====')
    for k,n in sorted(counts.items()):
        print(f'{k:30s} {n:5d}')
    need(sum(counts.values()) == 1225 and
         counts['PASS_ORIGINAL'] == 320 and counts['PASS_V1'] == 626 and
         counts['V1_TIMEOUT'] == 177 and counts['V1_NODE_FAIL'] == 14 and
         counts['ORIGINAL_TIMEOUT'] == 1 and len(selected) == 192,
         'Counts changed: STOP and investigate')
    INPUTS.mkdir(parents=True, exist_ok=True)
    for row,xyz in selected:
        p = ROOT / row['restart_xyz']
        content = xyz.encode()
        if p.exists():
            need(p.read_bytes() == content, f'Changed frozen XYZ: {p}')
        else:
            with p.open('xb') as f:
                f.write(content)
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    with MANIFEST.open('x',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=v1.COLUMNS,lineterminator='\n')
        w.writeheader()
        w.writerows(row for row,_ in selected)
    MANIFEST.with_suffix('.sha256').write_text(
        f'{base.sha(MANIFEST)}  {MANIFEST.name}\n',encoding='utf-8')
    print('FROZEN_MANIFEST:', MANIFEST)
    print('ARRAY=0-191; NO_QM_EXECUTED; TIGHTOPT')


def setup_v2():
    # Existing tested v1 runner, redirected to an isolated v2 manifest/output.
    v1.MANIFEST = MANIFEST
    v1.OUTPUTS = OUTPUTS
    v1.OLD_JOB = '21787983'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument('--plan',action='store_true')
    group.add_argument('--preflight',action='store_true')
    group.add_argument('--collect',action='store_true')
    group.add_argument('--task-id',type=int)
    args=p.parse_args()
    if args.plan:
        plan()
        return 0
    setup_v2()
    rows=v1.read_plan()
    need(len(rows)==192, 'Unexpected recovery v2 manifest length')
    if args.preflight:
        allrows=base.read_manifest()
        for row in rows:
            src=allrows[int(row['xtb_task_id'])]
            _,atoms=base.verify_case(src)
            xyz=ROOT / row['restart_xyz']
            need(xyz.is_file() and base.sha(xyz)==row['restart_sha256']
                 and base.read_xyz(xyz)==atoms,
                 f'Invalid frozen geometry: {row["case_id"]}')
        print('RECOVERY_V2_PREFLIGHT_PASS 192/192; NO_QM_EXECUTED')
    elif args.collect:
        counts=Counter()
        for row in rows:
            r=read_result(OUTPUTS,row['case_id'],base.read_manifest()[int(row['xtb_task_id'])])
            if r:
                need(r['recovery_manifest_sha256']==base.sha(MANIFEST),
                     'Recovery manifest provenance mismatch')
            counts[r.get('status','NOT_RUN')]+=1
        print('===== ORCA RECOVERY V2 =====')
        print('TOTAL:',sum(counts.values()))
        for k,n in sorted(counts.items()): print(k,n)
        print('NO_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION')
    else:
        need(0 <= args.task_id < len(rows),'Invalid v2 array index')
        row=rows[args.task_id]
        src=base.read_manifest()[int(row['xtb_task_id'])]
        need(read_result(prod.RESULTS,row['case_id'],src).get('status') != prod.SUCCESS
             and read_result(ROOT/'data/qm/full_msa/orca_native/gfn2_alpb_water_recovery_v1',
                             row['case_id'],src).get('status') != prod.SUCCESS,
             'Previous job already converged')
        return v1.run(row)
    return 0


if __name__=='__main__':
    sys.exit(main())
