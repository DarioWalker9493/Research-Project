#!/usr/bin/env python3
"""Read-only final audit of 17 recovered Full-MSA terminal-modified peptides.

Re-executes independent chemical QC on persisted recovery outputs and checks
frozen cohort, preparation provenance, recovery audit, deformation and source
integrity. This is an independent *execution* of the previously used chemistry
checker, with new cross-checks, not a completely separate chemistry algorithm.
No inputs are modified, and no xTB release is granted.
"""
import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBxFile

import qc_full_msa_terminal150_v1 as chemistry

ROOT = Path(__file__).resolve().parents[4]
MANIFEST = ROOT / 'src/qm/xTB_DFT_production/manifests/full_msa_qm_prescreen_v1.csv'
BASE = ROOT / 'data/qm/full_msa/terminal_modified_prepared_v1'
RECOVERY = ROOT / 'data/qm/full_msa/terminal150_recovery_v2'
AUDITS = ROOT / 'artifacts/qm_full_msa/terminal150_recovery_v2'
FROZEN = ROOT / 'artifacts/qm_full_msa/full_msa_terminal150_independent_qc_v1.csv'
RUNNER = ROOT / 'src/qm/xTB_DFT_production/scripts/recover_full_msa_terminal17_v2.py'
REPORT = ROOT / 'artifacts/qm_full_msa/full_msa_terminal17_recovery_independent_qc_v1.csv'
COLUMNS = ['task_id', 'peptide_id', 'qc_status', 'reason', 'selected_attempt',
           'n_terminus', 'c_terminus', 'atom_count', 'disulfide_count',
           'charge', 'source_ca_rmsd_A', 'source_ca_max_A', 'min_heavy_A',
           'original_xyz_sha256', 'recovered_xyz_sha256',
           'recovered_topology_sha256', 'recovery_audit_sha256']


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def frozen_cohort():
    token = FROZEN.with_suffix('.sha256').read_text().split()
    need(len(token) == 2 and token == [sha(FROZEN), FROZEN.name],
         'Frozen QC SHA256 mismatch')
    with MANIFEST.open(newline='', encoding='utf-8-sig') as f:
        manifest = [r for r in csv.DictReader(f)
                    if r['prescreen_status'] == 'PREP_TERMINAL_MODIFIED']
    with FROZEN.open(newline='') as f:
        qc_rows = list(csv.DictReader(f))
    need(len(manifest) == len(qc_rows) == 150, 'Cohort must contain 150 cases')
    need(all(int(q['task_id']) == i and
             q['peptide_id'].upper() == manifest[i]['peptide_id'].upper()
             for i, q in enumerate(qc_rows)), 'Manifest/frozen QC identity mismatch')
    counts = Counter(q['independent_qc_status'] for q in qc_rows)
    need(counts == {'QC_PASS_NOT_XTB_RELEASED': 132,
                    'GEOMETRY_REVIEW': 17, 'CHEMISTRY_HOLD': 1},
         f'Unexpected original QC classification {counts}')
    for row in qc_rows:
        if row['independent_qc_status'] != 'QC_PASS_NOT_XTB_RELEASED':
            continue
        folder = BASE / row['peptide_id'].lower()
        need(sha(folder/'input.xyz') == row['xyz_sha256'] and
             sha(folder/'topology.json') == row['topology_sha256'],
             f'Original QC PASS structure changed: {row["peptide_id"]}')
    return [(i, manifest[i], q) for i, q in enumerate(qc_rows)
            if q['independent_qc_status'] == 'GEOMETRY_REVIEW']


def xyz_positions(path):
    lines = path.read_text().splitlines()
    count = int(lines[0]); need(len(lines) == count + 2, 'XYZ row count mismatch')
    records = [line.split() for line in lines[2:]]
    need(all(len(record) == 4 for record in records), 'Malformed XYZ')
    return [line[0] for line in records], np.array(
        [[float(v) for v in line[1:]] for line in records], dtype=float)


def geometry_vs_af3(cif, topology, positions):
    ref = PDBxFile(str(cif))
    ref_pos = np.asarray(ref.positions.value_in_unit(unit.angstrom), dtype=float)
    original = {}
    for i, res in enumerate(ref.topology.residues(), 1):
        for atom in res.atoms():
            if atom.name == 'CA':
                need(i not in original, f'Duplicate AF3 CA in residue {i}')
                original[i] = ref_pos[atom.index]
    final = {}
    for atom in topology['atoms']:
        if atom['name'] == 'CA':
            res = atom['residue_index'] + 1
            need(res not in final, f'Duplicate recovered CA in residue {res}')
            final[res] = positions[atom['index']]
    need(original.keys() == final.keys() and original, 'Missing/mismatched C-alpha residues')
    displacements = np.array([np.linalg.norm(original[k] - final[k])
                              for k in sorted(original)])
    return float(np.sqrt(np.mean(displacements**2))), float(displacements.max())


def validate(task, row, frozen):
    pid = row['peptide_id'].upper()
    base = BASE / pid.lower()
    out = RECOVERY / pid.lower()
    audit_file = AUDITS / (pid.lower() + '.json')
    old = json.loads((base/'metadata.json').read_text())
    meta = json.loads((out/'metadata.json').read_text())
    audit = json.loads(audit_file.read_text())
    need(old['peptide_id'] == meta['peptide_id'] == audit['peptide_id'] == pid,
         'Inconsistent peptide identity')
    need(meta['task_id'] == audit['task_id'] == task, 'Task identity mismatch')
    need(old['status'] == 'PREPARATION_GEOMETRY_REVIEW',
         'Original not a geometry review')
    need(meta['status'] == 'PREPARATION_QC_PENDING_INDEPENDENT',
         'Unexpected recovered preparation state')
    need(meta['independent_chemistry_qc'] == 'PENDING_SEPARATE_FINAL_REVIEW' and
         meta['xtb_release'] == 'NO' and audit['xtb_release'] == 'NO',
         'Recovery incorrectly marked as released')
    need(audit['status'] == 'CANDIDATE_SCREEN_PASS_NOT_XTB_RELEASED',
         'Recovery did not pass candidate screen')
    need(audit['original_independent_qc_report_sha256'] == sha(FROZEN) and
         meta['notes']['original_qc_report_sha256'] == sha(FROZEN),
         'Frozen QC provenance mismatch')
    need(sha(base/'input.xyz') == old['input_xyz_sha256'] ==
         frozen['xyz_sha256'] == audit['original_xyz_sha256'] ==
         meta['notes']['original_preparation_sha256'],
         'Original preparation hash mismatch')
    need(sha(base/'topology.json') == old['topology_sha256'] ==
         frozen['topology_sha256'], 'Original topology hash mismatch')
    for filename, key in [('input.xyz', 'input_xyz_sha256'),
                          ('input.pdb', 'input_pdb_sha256'),
                          ('topology.json', 'topology_sha256')]:
        need(sha(out/filename) == meta[key], f'Recovery {filename} changed')
    need(meta['input_xyz_sha256'] == audit['recovered_xyz_sha256'],
         'Audit/recovery SHA mismatch')
    need(meta['runner_sha256'] == sha(RUNNER), 'Recovery runner hash mismatch')
    need(meta['source_cif_sha256'] == old['source_cif_sha256'] ==
         audit['original_source_af3_sha256'] == sha(Path(row['canonical_ibu_cif'])),
         'AF3 source mismatch')
    need(meta['raw_json_sha256'] == old['raw_json_sha256'],
         'Source DBAASP hash mismatch')
    need(meta['disulfide_pairs_1based'] == old['disulfide_pairs_1based'] and
         meta['charge'] == old['charge'] and
         meta['multiplicity'] == old['multiplicity'] == 1 and
         meta['n_terminus'] == old['n_terminus'] and
         meta['c_terminus'] == old['c_terminus'], 'Chemistry annotations altered')
    selected = audit['selected_attempt']
    need(isinstance(selected, int) and selected >= 1 and
         len(audit['attempts']) >= selected, 'Invalid selected attempt')
    attempt = audit['attempts'][selected-1]
    need(attempt['number'] == selected and
         attempt['status'] == 'CANDIDATE_SCREEN_PASS_NOT_XTB_RELEASED' and
         meta['notes']['try'] == selected and
         meta['notes']['torsions'] == attempt['torsions'],
         'Attempt/metadata mismatch')
    need(attempt['severe_contacts'] == 0 and
         meta['geometry_qc']['severe_heavy_contact_count'] == 0,
         'Recovered contacts remain')
    need(attempt['ca_rmsd_vs_af3_A'] <= 3.0 and
         attempt['max_ca_displacement_A'] <= 6.0 and
         abs(meta['notes']['ca_rmsd_vs_af3_A'] -
             attempt['ca_rmsd_vs_af3_A']) <= 0.002,
         'Recovery minimizer deformation limit exceeded')
    need((out/'_PREP_COMPLETE').exists() and
         int((out/'charge.txt').read_text()) == int(meta['charge']) and
         int((out/'multiplicity.txt').read_text()) == 1,
         'Incomplete output or auxiliary charge/multiplicity mismatch')

    # Fresh, read-only chemistry check of persisted results (separate from runner).
    previous = chemistry.PREP
    try:
        chemistry.PREP = RECOVERY
        q = chemistry.evaluate(task, row)
    finally:
        chemistry.PREP = previous
    need(q['independent_qc_status'] == 'QC_PASS_NOT_XTB_RELEASED',
         'Independent chemistry/geometry QC: '+q['independent_qc_status']+
         ' '+q['reason'])
    need(q['xyz_sha256'] == meta['input_xyz_sha256'] and
         q['topology_sha256'] == meta['topology_sha256'],
         'Chemistry QC hash mismatch')

    # Additional checks not performed by the recovery's chemistry screen:
    elements, xyz = xyz_positions(out/'input.xyz')
    top = json.loads((out/'topology.json').read_text())
    need(len(elements) == len(top['atoms']) == meta['atom_count'],
         'Atom count mismatch')
    need(np.isfinite(xyz).all(), 'Non-finite coordinates')
    source_rms, source_max = geometry_vs_af3(Path(row['canonical_ibu_cif']), top, xyz)
    need(source_rms <= 3.5 and source_max <= 6.5,
         f'AF3 backbone departure too large: RMS={source_rms:.3f}, max={source_max:.3f} A')
    need(abs(meta['geometry_qc']['min_nonbonded_heavy_A'] -
             q['min_nonbonded_heavy_A']) <= .002,
         'Independent nonbonded geometry mismatch')
    need(q['severe_contacts'] == 0 and q['ca_stereocenters_compared'] > 0,
         'Residual geometry/stereochemistry issue')
    return {'task_id': task, 'peptide_id': pid,
            'qc_status': 'INDEPENDENT_RECOVERY_QC_PASS_NOT_XTB_RELEASED',
            'reason': 'Chemistry/connectivity/SS/stereo/bonds/geometry/provenance verified',
            'selected_attempt': selected, 'n_terminus': meta['n_terminus'],
            'c_terminus': meta['c_terminus'], 'atom_count': meta['atom_count'],
            'disulfide_count': q['disulfide_count'], 'charge': meta['charge'],
            'source_ca_rmsd_A': round(source_rms, 4),
            'source_ca_max_A': round(source_max, 4),
            'min_heavy_A': q['min_nonbonded_heavy_A'],
            'original_xyz_sha256': frozen['xyz_sha256'],
            'recovered_xyz_sha256': meta['input_xyz_sha256'],
            'recovered_topology_sha256': meta['topology_sha256'],
            'recovery_audit_sha256': sha(audit_file)}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--all', action='store_true', required=True)
    p.add_argument('--write', action='store_true')
    args = p.parse_args()
    cohort = frozen_cohort()
    need(len(cohort) == 17, 'Wrong recovery cohort size')
    results = []
    counts = Counter()
    for task, row, frozen in cohort:
        try:
            result = validate(task, row, frozen)
        except Exception as exc:
            result = dict.fromkeys(COLUMNS, '')
            result.update(task_id=task, peptide_id=row['peptide_id'].upper(),
                          qc_status='INDEPENDENT_RECOVERY_QC_REVIEW',
                          reason=f'{type(exc).__name__}: {exc}')
        results.append(result)
        counts[result['qc_status']] += 1
        print(f"{result['qc_status']:44s} {task:3d} "
              f"{result['peptide_id']:17s} {result['reason']}", flush=True)
    print('\n===== FULL-MSA TERMINAL17 RECOVERY FINAL QC =====')
    print('Original independent QC passes (hash verified): 132')
    print('Recovered structures evaluated:', len(results))
    print('Recovered QC PASS:', counts['INDEPENDENT_RECOVERY_QC_PASS_NOT_XTB_RELEASED'])
    print('Recovered QC REVIEW:', counts['INDEPENDENT_RECOVERY_QC_REVIEW'])
    print('PEG HOLD: 1')
    if args.write:
        REPORT.parent.mkdir(parents=True, exist_ok=True)
        checksum = REPORT.with_suffix('.sha256')
        need(not REPORT.exists() and not checksum.exists(),
             'Final QC report already exists; refusing overwrite')
        with REPORT.open('x', newline='', encoding='utf-8') as f:
            writer = csv.DictWriter(f, fieldnames=COLUMNS)
            writer.writeheader()
            writer.writerows(results)
        with checksum.open('x') as f:
            f.write(f'{sha(REPORT)}  {REPORT.name}\n')
        print('REPORT:', REPORT)
        print('REPORT_SHA256:', sha(REPORT))
    print('ORIGINAL_STRUCTURES_UNCHANGED; NO_XTB_EXECUTED; NO_XTB_RELEASE')
    if counts['INDEPENDENT_RECOVERY_QC_REVIEW']:
        raise SystemExit(1)
    print('ALL_17_RECOVERIES_INDEPENDENTLY_QC_PASS_NOT_XTB_RELEASED')


if __name__ == '__main__':
    main()
