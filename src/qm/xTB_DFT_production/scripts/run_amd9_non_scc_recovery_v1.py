#!/usr/bin/env python3
"""Uniform SCC-free preconditioning -> GFN2 AMD recovery on IBU.

All nine peptide IDs use the same deterministic source-selection policy.
Old trajectories and outputs are read only; each new peptide folder is exclusive.
GFN0 and GFN-FF are preparation methods, never final QM results.
"""
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from audit_amd28_restart_topology_v2 import build_topology, check_candidate, read_xyz, sha
from run_amd22_restart_last_v3 import recent_frames

ROOT = Path('/data/users/dwalker/Research-Project')
BASE = ROOT / 'data/qm/msa_free/xtb_recovery'
DEST = BASE / 'amd9_non_scc_recovery_v1'
XTB = Path('/data/users/dwalker/conda-envs/research-project/bin/xtb')
MANIFEST = ROOT / 'artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv'

# Frozen recovery cohort. Every ID follows the identical extraction/QC pipeline.
SOURCES = (
    ('dbaasps_10646', 'amd22_scc_opt_restart_v3_24h_loose', 'optimization'),
    ('dbaasps_10648', 'amd22_scc_opt_restart_v3_24h_loose', 'optimization'),
    ('dbaasps_18704', 'amd22_scc_opt_restart_v3_24h_loose', 'optimization'),
    ('dbaasps_5852',  'amd22_scc_opt_restart_v3_24h_loose', 'optimization'),
    ('dbaasps_5970',  'amd22_scc_opt_restart_v3_24h_loose', 'optimization'),
    ('dbaasps_10647', 'amd22_scc_opt_restart_v4_24h_loose', 'optimization'),
    ('dbaasps_14082', 'amd22_scc_opt_restart_v4_24h_loose', 'optimization'),
    ('dbaasps_10391', 'amd4_original_loose_scc_v1', '.'),
    ('dbaasps_10396', 'amd4_original_loose_scc_v1', '.'),
)

NUM = re.compile(r'\bTOTAL ENERGY\s+([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?)', re.I)
NORMAL = re.compile(r'normal termination of xtb', re.I)
CONVERGED = re.compile(r'GEOMETRY\s+OPTIMIZATION\s+CONVERGED', re.I)


def write_report(path, report):
    # The report is our own output; updating it does not touch old results.
    tmp = path.with_suffix('.json.tmp')
    tmp.write_text(json.dumps(report, indent=2) + '\n')
    tmp.replace(path)


def load_context(index):
    pid, folder, subdir = SOURCES[index]
    with MANIFEST.open(newline='') as f:
        hits = [r for r in csv.DictReader(f)
                if r['peptide_id'] == pid and r['group'] == 'amd_only']
    if len(hits) != 1 or int(hits[0]['multiplicity']) != 1:
        raise ValueError(f'Manifest/charge/spin mismatch: {pid}')
    meta = hits[0]
    top, elements, original = build_topology(pid, meta['sequence'])
    parent = BASE / folder / pid / subdir
    if not parent.is_dir():
        raise FileNotFoundError(parent)
    return pid, meta, top, elements, original, parent


def validate(path, top, elements, original, seq):
    actual, xyz = read_xyz(path)
    if actual != elements:
        raise ValueError('XYZ elements/atom order differs from audited topology')
    return check_candidate(top, elements, original, xyz, len(seq))


def select_source(parent, top, elements, original, seq):
    """Always use newest chemistry-QC-valid pre-pilot recovery geometry."""
    last = parent / 'xtblast.xyz'
    if last.is_file():
        try:
            metrics = validate(last, top, elements, original, seq)
            return last.read_text(), str(last), metrics
        except Exception as exc:
            print(f'  xtblast rejected by QC: {exc}', flush=True)

    trajectory = parent / 'xtbopt.log'
    if not trajectory.is_file():
        raise FileNotFoundError(f'No QC-valid xtblast and no trajectory: {parent}')
    total, frames = recent_frames(trajectory, elements)
    with tempfile.TemporaryDirectory() as td:
        trial = Path(td) / 'frame.xyz'
        for number, contents in reversed(frames):
            trial.write_text(contents)
            try:
                metrics = validate(trial, top, elements, original, seq)
                return contents, f'{trajectory}#frame_{number}_of_{total}', metrics
            except Exception:
                continue
    raise ValueError(f'No chemistry-QC-valid restart in {parent}')


def run_xtb(stage, input_xyz, *, method, charge, optimize, timeout_sec, deadline):
    stage.mkdir(exist_ok=False)
    shutil.copyfile(input_xyz, stage / 'input.xyz')
    (stage / 'xcontrol').write_text('$scc\n maxiterations=2000\n broydamp=0.2\n$end\n')
    cmd = [str(XTB), 'input.xyz', '--chrg', str(charge), '--uhf', '0',
           '--parallel', str(int(os.environ.get('SLURM_CPUS_PER_TASK', '4'))),
           '--norestart']
    if method == 'gfn0':
        cmd += ['--gfn', '0']  # ALPB is NOT parametrized for GFN0.
    elif method == 'gfnff':
        cmd += ['--gfnff', '--alpb', 'water']
    elif method == 'gfn2':
        cmd += ['--gfn', '2', '--alpb', 'water', '--etemp', '300',
                '--input', 'xcontrol', '--iterations', '2000']
    else:
        raise ValueError(f'Unknown method {method}')
    if optimize:
        cmd += ['--opt', 'loose', '--cycles', str(optimize)]
    else:
        cmd += ['--sp']
    (stage / 'command.json').write_text(json.dumps(cmd, indent=2) + '\n')
    remaining = int(deadline - time.monotonic())
    if remaining < 60:
        return {'status': 'NO_TIME_REMAINING', 'command': cmd}
    allowed = min(timeout_sec, remaining)
    print(f'  RUN {stage.name}: {method} {"OPT" if optimize else "SP"} limit={allowed}s', flush=True)
    t0 = time.monotonic()
    timed_out = False
    rc = None
    with (stage / 'xtb.out').open('x') as so, (stage / 'xtb.err').open('x') as se:
        try:
            proc = subprocess.run(cmd, cwd=stage, stdout=so, stderr=se,
                                  timeout=allowed, check=False)
            rc = proc.returncode
        except subprocess.TimeoutExpired:
            timed_out = True
    out = (stage / 'xtb.out').read_text(errors='replace')
    err = (stage / 'xtb.err').read_text(errors='replace')
    combined = out + '\n' + err
    result = {
        'command': cmd, 'return_code': rc, 'timeout': timed_out,
        'elapsed_sec': round(time.monotonic() - t0, 1),
        'normal_termination': bool(NORMAL.search(combined)),
        'geometry_converged': bool(CONVERGED.search(combined)) if optimize else None,
        'source_sha256': sha(stage / 'input.xyz'),
    }
    match = NUM.findall(combined)
    if match:
        result['total_energy_Eh'] = float(match[-1])
    xyz = stage / 'xtbopt.xyz'
    if xyz.is_file():
        result['xtbopt_sha256'] = sha(xyz)
    result['status'] = ('RUN_OK' if rc == 0 and result['normal_termination']
                        else 'TIMEOUT' if timed_out else 'RUN_FAILED')
    return result


def main(index):
    pid, meta, top, elements, original, parent = load_context(index)
    contents, source, source_qc = select_source(
        parent, top, elements, original, meta['sequence'])
    out = DEST / pid
    out.parent.mkdir(parents=True, exist_ok=True)
    out.mkdir(exist_ok=False)
    (out / 'source.xyz').write_text(contents)
    validate(out / 'source.xyz', top, elements, original, meta['sequence'])
    report = {
        'peptide_id': pid, 'charge': int(meta['charge']),
        'source': source, 'source_sha256': sha(out / 'source.xyz'),
        'source_chemistry_qc': source_qc, 'pipeline_status': 'STARTED',
        'preoptimizations': {}, 'singlepoints': {},
    }
    report_path = out / 'result.json'
    write_report(report_path, report)
    deadline = time.monotonic() + 22.5 * 3600
    candidates = []
    for method in ('gfn0', 'gfnff'):
        stage = out / f'preopt_{method}'
        result = run_xtb(stage, out / 'source.xyz', method=method,
                         charge=meta['charge'], optimize=600,
                         timeout_sec=2 * 3600, deadline=deadline)
        result['chemistry_qc'] = 'NOT_CHECKED'
        final = stage / 'xtbopt.xyz'
        if result['status'] == 'RUN_OK' and final.is_file():
            try:
                result['qc_metrics'] = validate(
                    final, top, elements, original, meta['sequence'])
                result['chemistry_qc'] = 'PASS_INTERMEDIATE_ONLY'
                candidates.append((method, final))
            except Exception as exc:
                result['chemistry_qc'] = 'REVIEW'
                result['qc_reason'] = str(exc)
        report['preoptimizations'][method] = result
        write_report(report_path, report)
        print(f'  PREOPT {method}: {result["status"]} QC={result["chemistry_qc"]}', flush=True)

    energies = []
    for method, xyz in candidates:
        stage = out / f'gfn2_sp_{method}'
        result = run_xtb(stage, xyz, method='gfn2', charge=meta['charge'],
                         optimize=0, timeout_sec=20 * 60, deadline=deadline)
        report['singlepoints'][method] = result
        write_report(report_path, report)
        if result['status'] == 'RUN_OK' and 'total_energy_Eh' in result:
            energies.append((result['total_energy_Eh'], method, xyz))
        print(f'  GFN2 SP {method}: {result["status"]}', flush=True)

    if not energies:
        report['pipeline_status'] = 'NO_QC_VALID_GFN2_START'
        write_report(report_path, report)
        print(f'FINAL_RESULT={pid} NO_QC_VALID_GFN2_START')
        return 3

    energy, method, candidate = min(energies)
    report['selected_arm'] = method
    report['selected_GFN2_SP_energy_Eh'] = energy
    write_report(report_path, report)

    stage = out / 'gfn2_final'
    result = run_xtb(stage, candidate, method='gfn2', charge=meta['charge'],
                     optimize=3000, timeout_sec=18 * 3600, deadline=deadline)
    result['chemistry_qc'] = 'NOT_CHECKED'
    final = stage / 'xtbopt.xyz'
    if final.is_file():
        try:
            result['qc_metrics'] = validate(
                final, top, elements, original, meta['sequence'])
            result['chemistry_qc'] = 'PASS'
        except Exception as exc:
            result['chemistry_qc'] = 'REVIEW'
            result['qc_reason'] = str(exc)
    report['final'] = result
    success = (result['status'] == 'RUN_OK'
               and result['geometry_converged']
               and result['chemistry_qc'] == 'PASS')
    report['pipeline_status'] = 'XTB_CONVERGED_QC_PASS' if success else 'NOT_FINAL_QM_RESULT'
    write_report(report_path, report)
    print(f'FINAL_RESULT={pid} {report["pipeline_status"]} '
          f'QC={result["chemistry_qc"]} ARM={method}', flush=True)
    return 0 if success else 3


if __name__ == '__main__':
    if len(sys.argv) == 2 and sys.argv[1] == '--check-all':
        problems = []
        for i in range(len(SOURCES)):
            try:
                pid, meta, top, elements, original, parent = load_context(i)
                _, path, _ = select_source(parent, top, elements, original, meta['sequence'])
                print(f'READY {i}: {pid}  {path}')
            except Exception as exc:
                problems.append((i, str(exc)))
                print(f'REVIEW {i}: {exc}')
        print(f'READY: {len(SOURCES) - len(problems)}/{len(SOURCES)}')
        sys.exit(1 if problems else 0)
    if len(sys.argv) != 2 or not sys.argv[1].isdigit():
        sys.exit('Usage: script.py --check-all | ARRAY_INDEX')
    index = int(sys.argv[1])
    if not 0 <= index < len(SOURCES):
        sys.exit('Array index must be 0..8')
    try:
        sys.exit(main(index))
    except Exception as exc:
        print(f'FATAL: {SOURCES[index][0]} {type(exc).__name__}: {exc}',
              file=sys.stderr, flush=True)
        sys.exit(2)
