#!/usr/bin/env python3
"""Provenance-gated GFN2 electronic warmstart recovery for five AMD peptides.

Original and prior recovery outputs are read-only. 1000K and 300K refer to
xTB's electronic temperature; only converged 300K GFN2 OPT + chemistry QC
can be a preliminary success. Independent QC remains mandatory.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

from audit_amd28_restart_topology_v2 import ORIGINAL, read_xyz, check_candidate, sha
from run_amd9_non_scc_recovery_v1 import BASE, XTB, SOURCES, MANIFEST, load_context
from run_amd5_gfn1_warmstart_v1 import IDS, GOOD, CONV, BAD

ROOT = Path('/data/users/dwalker/Research-Project')
OLD9 = BASE / 'amd9_non_scc_recovery_v1'
OLD5 = BASE / 'amd5_gfn1_warmstart_v1'
DEST = BASE / 'amd5_gfn2_electronic_restart_v1'
PLAN = ROOT / 'artifacts/qm_xtb_recovery_20261009/amd5_gfn2_electronic_restart_plan_v1.json'
RESTARTED = re.compile(r'restarted\?\s*true', re.I)


def save(path, obj):
    temp = path.with_suffix('.json.tmp')
    temp.write_text(json.dumps(obj, indent=2) + '\n')
    temp.replace(path)


def context(pid):
    matches = [i for i, entry in enumerate(SOURCES) if entry[0] == pid]
    if len(matches) != 1:
        raise ValueError(f'Unknown/duplicate AMD source: {pid}')
    actual_pid, meta, top, elements, original, _ = load_context(matches[0])
    if actual_pid != pid:
        raise ValueError(f'Wrong context ID: {pid}')

    old9_path = OLD9 / pid / 'result.json'
    old5_path = OLD5 / pid / 'result.json'
    prev9 = json.loads(old9_path.read_text())
    prev5 = json.loads(old5_path.read_text())
    gfnff = prev9.get('preoptimizations', {}).get('gfnff', {})
    if not (prev9.get('pipeline_status') == 'NOT_FINAL_QM_RESULT'
            and gfnff.get('status') == 'RUN_OK'
            and gfnff.get('geometry_converged') is True
            and gfnff.get('chemistry_qc') == 'PASS_INTERMEDIATE_ONLY'
            and prev5.get('status') == 'NOT_FINAL_QM_RESULT'):
        raise ValueError(f'Unsafe existing recovery statuses: {pid}')

    source = OLD9 / pid / 'preopt_gfnff' / 'xtbopt.xyz'
    if (not source.is_file() or sha(source) != gfnff.get('xtbopt_sha256')
            or sha(source) != prev5.get('source_sha256')):
        raise ValueError(f'GFN-FF source/checksum mismatch: {pid}')
    actual_symbols, coords = read_xyz(source)
    if actual_symbols != elements:
        raise ValueError(f'Atom composition/order mismatch: {pid}')
    source_qc = check_candidate(top, elements, original, coords,
                                len(meta['sequence']))
    if not XTB.is_file():
        raise FileNotFoundError(XTB)
    return meta, top, elements, original, source, source_qc, sha(old9_path), sha(old5_path)


def snapshot(pid):
    meta, top, elems, original, source, qc, old9sha, old5sha = context(pid)
    return {
        'peptide_id': pid, 'group': 'amd_only',
        'charge': int(meta['charge']), 'sequence': meta['sequence'],
        'atom_count': len(elems),
        'source': str(source), 'source_sha256': sha(source),
        'original_sha256': sha(ORIGINAL / pid / 'input.xyz'),
        'old9_result_sha256': old9sha,
        'old5_result_sha256': old5sha,
    }


def prepare():
    if PLAN.exists():
        raise FileExistsError(f'Frozen plan exists: {PLAN}')
    if len(IDS) != 5 or len(set(IDS)) != 5:
        raise ValueError('Unexpected AMD5 cohort')
    tasks = []
    for index, pid in enumerate(IDS):
        if (DEST / pid).exists():
            raise FileExistsError(f'Existing output: {DEST / pid}')
        task = snapshot(pid)
        if task['charge'] < 0:
            raise ValueError(f'Unexpected charge: {pid}')
        tasks.append(task)
        print(f'READY {index}: {pid} charge={task["charge"]} atoms={task["atom_count"]}', flush=True)
    frozen = {
        'version': 1,
        'method': 'GFN2 1000K SP -> 300K restarted SP -> 300K restarted loose OPT',
        'runner_sha256': sha(Path(__file__).resolve()),
        'manifest_sha256': sha(MANIFEST),
        'tasks': tasks,
    }
    PLAN.parent.mkdir(parents=True, exist_ok=True)
    with PLAN.open('x') as f:
        json.dump(frozen, f, indent=2)
        f.write('\n')
    print('AMD5_PREPARE_PASS tasks=5', flush=True)
    print('PLAN:', PLAN, flush=True)


def run_step(folder, source, charge, *, temp, restart, optimize, deadline):
    folder.mkdir(exist_ok=False)
    shutil.copyfile(source, folder / 'input.xyz')
    input_restart_sha = None
    if restart is not None:
        if not restart.is_file() or restart.stat().st_size == 0:
            raise ValueError(f'No electronic restart: {restart}')
        input_restart_sha = sha(restart)
        shutil.copyfile(restart, folder / 'xtbrestart')
        if sha(folder / 'xtbrestart') != input_restart_sha:
            raise ValueError('Restart copy SHA mismatch')

    (folder / 'xcontrol').write_text(
        '$scc\n maxiterations=2000\n broydamp=0.2\n$end\n'
    )
    cmd = [str(XTB), 'input.xyz', '--gfn', '2', '--chrg', str(charge),
           '--uhf', '0', '--alpb', 'water', '--parallel',
           str(int(os.environ.get('SLURM_CPUS_PER_TASK', '4'))),
           '--etemp', str(temp), '--iterations', '2000', '--input', 'xcontrol']
    # No --norestart: the first SP must WRITE xtbrestart.
    if restart is not None:
        cmd += ['--restart']
    cmd += ['--opt', 'loose', '--cycles', '3000'] if optimize else ['--sp']
    (folder / 'command.json').write_text(json.dumps(cmd, indent=2) + '\n')
    remaining = int(deadline - time.monotonic())
    if remaining < 180:
        return {'status': 'NO_TIME', 'command': cmd}
    timeout = min((20 * 3600 if optimize else 45 * 60), remaining)
    started = time.monotonic()
    rc = None
    timed_out = False
    print(f'RUN {folder.name} temp={temp}K restart={restart is not None} opt={optimize} limit={timeout}s', flush=True)
    with (folder / 'xtb.out').open('x') as stdout, (folder / 'xtb.err').open('x') as stderr:
        try:
            rc = subprocess.run(cmd, cwd=folder, stdout=stdout, stderr=stderr,
                                check=False, timeout=timeout).returncode
        except subprocess.TimeoutExpired:
            timed_out = True
    log = ((folder / 'xtb.out').read_text(errors='replace') + '\n'
           + (folder / 'xtb.err').read_text(errors='replace'))
    normal = bool(GOOD.search(log))
    restarted = bool(RESTARTED.search(log))
    converged = bool(CONV.search(log)) if optimize else None
    negative = bool(BAD.search(log)) or (folder / 'NOT_CONVERGED').exists()
    restart_out = folder / 'xtbrestart'
    restart_present = restart_out.is_file() and restart_out.stat().st_size > 0
    final = folder / 'xtbopt.xyz'
    ok = (rc == 0 and not timed_out and normal and not negative
          and (restart is None or restarted)
          and (optimize and converged and final.is_file() or
               not optimize and restart_present))
    record = {
        'status': 'PASS' if ok else 'TIMEOUT' if timed_out else 'FAILED',
        'return_code': rc, 'elapsed_sec': round(time.monotonic() - started, 2),
        'timed_out': timed_out, 'normal_termination': normal,
        'geometry_converged': converged, 'restarted': restarted,
        'negative_markers': negative, 'restart_present': restart_present,
        'input_sha256': sha(folder / 'input.xyz'),
        'input_restart_sha256': input_restart_sha,
        'command': cmd,
    }
    if restart_present:
        record['output_restart_sha256'] = sha(restart_out)
    if final.is_file():
        record['optimized_sha256'] = sha(final)
    return record


def run(index):
    plan = json.loads(PLAN.read_text())
    if (plan['version'] != 1 or len(plan['tasks']) != 5
            or sha(Path(__file__).resolve()) != plan['runner_sha256']
            or sha(MANIFEST) != plan['manifest_sha256']
            or tuple(x['peptide_id'] for x in plan['tasks']) != IDS):
        raise ValueError('Frozen plan/runner mismatch')
    if not 0 <= index < len(IDS):
        raise IndexError(index)
    pid = IDS[index]
    job = plan['tasks'][index]
    if snapshot(pid) != job:
        raise ValueError(f'Frozen source/provenance mismatch: {pid}')
    meta, top, elements, original, source, qc, _, _ = context(pid)
    folder = DEST / pid
    folder.parent.mkdir(parents=True, exist_ok=True)
    folder.mkdir(exist_ok=False)
    report = {
        'peptide_id': pid, 'charge': job['charge'],
        'source': str(source), 'source_sha256': job['source_sha256'],
        'source_chemistry_qc': qc, 'status': 'STARTED', 'stages': {},
        'final_independent_qc_required': True,
    }
    report_path = folder / 'result.json'
    save(report_path, report)
    deadline = time.monotonic() + 22.5 * 3600

    def stage(name, temperature, restart=None, optimize=False):
        record = run_step(folder / name, source, job['charge'], temp=temperature,
                          restart=restart, optimize=optimize, deadline=deadline)
        record['chemistry_qc'] = 'NOT_CHECKED'
        if optimize and record['status'] == 'PASS':
            final = folder / name / 'xtbopt.xyz'
            try:
                actual, coords = read_xyz(final)
                if actual != elements:
                    raise ValueError('Optimized atom order/composition changed')
                record['chemistry_metrics'] = check_candidate(
                    top, elements, original, coords, len(meta['sequence']))
                record['chemistry_qc'] = 'PASS'
            except Exception as e:
                record['chemistry_qc'] = 'REVIEW'
                record['chemistry_reason'] = str(e)
        report['stages'][name] = record
        save(report_path, report)
        print(f'STAGE {pid} {name}: {record["status"]}, QC={record["chemistry_qc"]}', flush=True)
        return record

    warm = stage('gfn2_sp_1000K', 1000)
    if warm['status'] == 'PASS':
        cool = stage('gfn2_sp_300K_restart', 300,
                     restart=folder / 'gfn2_sp_1000K' / 'xtbrestart')
        if cool['status'] == 'PASS':
            opt = stage('gfn2_opt_300K_restart', 300,
                        restart=folder / 'gfn2_sp_300K_restart' / 'xtbrestart',
                        optimize=True)
            if opt['status'] == 'PASS' and opt['chemistry_qc'] == 'PASS':
                final = folder / 'gfn2_opt_300K_restart' / 'xtbopt.xyz'
                report.update({
                    'status': 'XTB_CONVERGED_QC_PASS',
                    'selected_arm': 'gfn2_opt_300K_restart',
                    'selected_final': str(final),
                    'selected_final_sha256': sha(final),
                })
                save(report_path, report)
                print(f'FINAL_RESULT={pid} XTB_CONVERGED_QC_PASS', flush=True)
                return 0
    report['status'] = 'NOT_FINAL_QM_RESULT'
    save(report_path, report)
    print(f'FINAL_RESULT={pid} NOT_FINAL_QM_RESULT', flush=True)
    return 3


if __name__ == '__main__':
    try:
        if len(sys.argv) != 2:
            raise ValueError('Usage: script.py --prepare | INDEX(0..4)')
        if sys.argv[1] == '--prepare':
            prepare()
        else:
            sys.exit(run(int(sys.argv[1])))
    except Exception as exc:
        print(f'FATAL {type(exc).__name__}: {exc}', file=sys.stderr, flush=True)
        sys.exit(2)
