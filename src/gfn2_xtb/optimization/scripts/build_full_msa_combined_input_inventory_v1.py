#!/usr/bin/env python3
"""Freeze a verified Full-MSA INPUT INVENTORY (not xTB release).

1022 unmodified + 150 terminal-modified entries. Only uniquely validated
inputs receive a selected_xyz. Multiconformer and review cases remain blank.
No structure files are modified, no QM calculations are executed.
"""
import argparse
import csv
import hashlib
import io
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
PRESCREEN = ROOT / 'src/qm/xTB_DFT_production/manifests/full_msa_qm_prescreen_v1.csv'
ART = ROOT / 'artifacts/qm_full_msa'
UNMOD = ART / 'full_msa_unmodified_consolidated_qc_v1.csv'
TERM = ART / 'full_msa_terminal150_independent_qc_v1.csv'
REC = ART / 'full_msa_terminal17_recovery_independent_qc_v1.csv'
OUTPUT = ART / 'full_msa_combined_input_inventory_v1.csv'

FIELDS = [
    'peptide_id', 'cohort', 'sequence', 'disulfide_count',
    'n_terminus', 'c_terminus', 'source_group',
    'chemistry_qc', 'preparation_qc', 'selection_status',
    'validated_candidate_count', 'validated_candidates_json',
    'selected_candidate', 'selected_xyz', 'selected_xyz_sha256',
    'selected_pdb', 'selected_pdb_sha256', 'charge', 'multiplicity',
    'af3_source_cif', 'af3_source_sha256',
    'qc_report', 'qc_report_sha256', 'xtb_release', 'notes',
]


def require(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def verified_report(path):
    checksum = path.with_suffix('.sha256')
    values = checksum.read_text().split()
    require(values == [sha(path), path.name], f'Frozen report checksum invalid: {path}')
    return values[0]


def read_csv(path):
    with path.open(newline='', encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))


def resolved_relative(path):
    """Only accept project-local, existing, readable files."""
    path = Path(path)
    require(not path.is_absolute() and '..' not in path.parts,
            f'Non-project-relative input: {path}')
    actual = (ROOT / path).resolve(strict=True)
    require(actual.is_file() and actual.is_relative_to(ROOT.resolve()),
            f'Input outside project or not a file: {path}')
    return actual


def verify_candidate(candidate):
    for kind in ('xyz', 'pdb'):
        rel = candidate[kind]
        expected = candidate[f'{kind}_sha256']
        require(len(expected) == 64 and sha(resolved_relative(rel)) == expected,
                f'Candidate {kind} checksum mismatch: {rel}')


def unique(rows, label):
    ids = [r['peptide_id'].upper() for r in rows]
    require(len(ids) == len(set(ids)), f'Duplicate ID in {label}')
    return {r['peptide_id'].upper(): r for r in rows}


def base(pid, cohort, prescreen, source_sha):
    seq = prescreen['sequence'].upper()
    cif = Path(prescreen['canonical_ibu_cif'])
    require(cif.is_absolute() and cif.is_file(), f'Missing canonical AF3 source: {pid}')
    return dict.fromkeys(FIELDS, '') | {
        'peptide_id': pid,
        'cohort': cohort,
        'sequence': seq,
        'disulfide_count': str(int(prescreen['disulfide_bond_count'])),
        'validated_candidate_count': '0',
        'validated_candidates_json': '[]',
        'af3_source_cif': str(cif),
        'af3_source_sha256': sha(cif),
        'qc_report_sha256': source_sha,
        'multiplicity': '1',
        'xtb_release': 'NO',
    }


def single_select(out, candidate):
    out['selected_candidate'] = candidate['candidate']
    out['selected_xyz'] = candidate['xyz']
    out['selected_xyz_sha256'] = candidate['xyz_sha256']
    out['selected_pdb'] = candidate['pdb']
    out['selected_pdb_sha256'] = candidate['pdb_sha256']


def unmodified(pid, src, record, report_sha, extra_qc_hashes):
    out = base(pid, 'UNMODIFIED', src, report_sha)
    require(record['xtb_release'] == 'NO', f'Unmodified was marked released: {pid}')
    require(record['chemistry_qc_status'] in ('PASS', 'HOLD'), f'Bad chemistry state: {pid}')
    require(record['original_af3_cif'] == out['af3_source_cif'], f'AF3 source mismatch: {pid}')
    out['n_terminus'] = 'NONE'
    out['c_terminus'] = 'NONE'
    out['charge'] = str(out['sequence'].count('K') + out['sequence'].count('R')
                        - out['sequence'].count('D') - out['sequence'].count('E'))
    out['source_group'] = record['source_group']
    out['chemistry_qc'] = record['chemistry_qc_status']
    out['preparation_qc'] = record['preparation_qc_status']
    out['qc_report'] = 'artifacts/qm_full_msa/' + UNMOD.name
    out['notes'] = record.get('note', '')
    candidates = json.loads(record['validated_candidates_json'] or '[]')
    require(isinstance(candidates, list) and len(candidates) == int(record['validated_candidate_count']),
            f'Invalid validated candidate count: {pid}')
    require(len(candidates) in (0, 1, 3), f'Unexpected candidate count: {pid}')
    names = [c.get('candidate') for c in candidates]
    require(len(set(names)) == len(names), f'Duplicate candidate names: {pid}')
    for candidate in candidates:
        verify_candidate(candidate)
    out['validated_candidate_count'] = str(len(candidates))
    out['validated_candidates_json'] = json.dumps(candidates, separators=(',', ':'), sort_keys=True)

    # Verify the specific independent source QC report referenced by consolidation.
    old_report = record.get('qc_report', '')
    old_hash = record.get('qc_report_sha256', '')
    if old_report:
        source_qc_path = resolved_relative(old_report)
        require(str(source_qc_path.relative_to(ROOT)).startswith('artifacts/qm_full_msa/'),
                f'Unexpected source QC report: {pid}')
        if old_report not in extra_qc_hashes:
            extra_qc_hashes[old_report] = sha(source_qc_path)
        require(extra_qc_hashes[old_report] == old_hash,
                f'Underlying independent QC report changed: {pid}')

    status = record['consolidated_status']
    choice = record['candidate_selection_status']
    if status == 'FULL_PREPARATION_PASS':
        require(out['chemistry_qc'] == out['preparation_qc'] == 'PASS', f'Pass inconsistency: {pid}')
        if choice == 'SINGLE_VALIDATED_STRUCTURE':
            require(len(candidates) == 1 and record['single_validated_xyz'] == candidates[0]['xyz'],
                    f'Unique selection mismatch: {pid}')
            single_select(out, candidates[0])
            out['selection_status'] = 'UNIQUE_QC_INPUT_NOT_RELEASED'
        elif choice == 'NOT_SELECTED_THREE_VALIDATED':
            require(len(candidates) == 3 and not record['single_validated_xyz'],
                    f'Expected three unselected conformers: {pid}')
            out['selection_status'] = 'PENDING_CONFORMER_SELECTION'
        else:
            raise ValueError(f'Unexpected PASS selection state: {pid}: {choice}')
    elif status == 'CHEMISTRY_PASS_PREP_REVIEW':
        require(out['chemistry_qc'] == 'PASS' and out['preparation_qc'].startswith('REVIEW_'),
                f'Invalid preparation review: {pid}')
        require(len(candidates) in (1, 3), f'Unexpected review candidate count: {pid}')
        out['selection_status'] = 'HOLD_PREPARATION_REVIEW'
    elif status == 'HOLD_SEVERE_STRUCTURE':
        require(out['chemistry_qc'] == out['preparation_qc'] == 'HOLD'
                and len(candidates) == 0 and choice == 'NO_VALIDATED_STRUCTURE',
                f'Invalid severe-structure HOLD: {pid}')
        out['selection_status'] = 'HOLD_SEVERE_STRUCTURE'
    else:
        raise ValueError(f'Unknown consolidated state: {pid}: {status}')
    return out


def terminal(pid, src, original, recovery, original_sha, recovery_sha):
    out = base(pid, 'TERMINAL_MODIFIED', src, original_sha)
    original_status = original['independent_qc_status']
    out['n_terminus'] = original['n_terminus']
    out['c_terminus'] = original['c_terminus']
    out['source_group'] = 'TERMINAL150'
    out['preparation_qc'] = original['preparation_status']
    out['qc_report'] = 'artifacts/qm_full_msa/' + TERM.name

    old_dir = ROOT / 'data/qm/full_msa/terminal_modified_prepared_v1' / pid.lower()
    old_meta = json.loads((old_dir / 'metadata.json').read_text())
    require(old_meta['peptide_id'] == pid and old_meta.get('xtb_release', 'NO') == 'NO',
            f'Original terminal metadata unexpected: {pid}')
    require(old_meta['source_cif_sha256'] == out['af3_source_sha256'],
            f'Terminal AF3 hash mismatch: {pid}')
    if original_status == 'CHEMISTRY_HOLD':
        require(pid == 'DBAASPR_16474' and out['n_terminus'] == 'PEG 5000'
                and pid not in recovery and not (old_dir / 'input.xyz').exists(),
                'Incorrect PEG hold')
        out['selection_status'] = 'HOLD_UNDEFINED_PEG5000'
        out['chemistry_qc'] = 'HOLD'
        out['multiplicity'] = ''
        return out

    require(out['c_terminus'] in ('NONE', 'AMD'), f'Unexpected terminal chemistry: {pid}')
    require(sha(old_dir / 'input.xyz') == original['xyz_sha256'] == old_meta['input_xyz_sha256'],
            f'Original terminal XYZ mismatch: {pid}')
    require(sha(old_dir / 'topology.json') == original['topology_sha256'] == old_meta['topology_sha256'],
            f'Original terminal topology mismatch: {pid}')
    require(sha(old_dir / 'input.pdb') == old_meta['input_pdb_sha256'],
            f'Original terminal PDB mismatch: {pid}')

    target_dir = old_dir
    qc_status = 'QC_PASS_NOT_XTB_RELEASED'
    selected_tag = 'terminal_original'
    if original_status == 'GEOMETRY_REVIEW':
        require(pid in recovery, f'Missing terminal recovery QC: {pid}')
        rec = recovery[pid]
        require(rec['qc_status'] == 'INDEPENDENT_RECOVERY_QC_PASS_NOT_XTB_RELEASED',
                f'Recovery independent QC not PASS: {pid}')
        require(rec['original_xyz_sha256'] == original['xyz_sha256'],
                f'Recovery linked to wrong original XYZ: {pid}')
        require(rec['n_terminus'] == out['n_terminus'] and
                rec['c_terminus'] == out['c_terminus'],
                f'Recovery terminal chemistry mismatch: {pid}')
        target_dir = ROOT / 'data/qm/full_msa/terminal150_recovery_v2' / pid.lower()
        audit = ART / 'terminal150_recovery_v2' / (pid.lower() + '.json')
        require(sha(audit) == rec['recovery_audit_sha256'],
                f'Recovery audit hash mismatch: {pid}')
        audit_json = json.loads(audit.read_text())
        require(audit_json['status'] == 'CANDIDATE_SCREEN_PASS_NOT_XTB_RELEASED'
                and int(audit_json['selected_attempt']) == int(rec['selected_attempt']),
                f'Recovery audit selected attempt mismatch: {pid}')
        new_meta = json.loads((target_dir / 'metadata.json').read_text())
        require(new_meta['peptide_id'] == pid and new_meta['xtb_release'] == 'NO'
                and new_meta['source_cif_sha256'] == out['af3_source_sha256'],
                f'Recovery provenance mismatch: {pid}')
        require(new_meta['input_xyz_sha256'] == rec['recovered_xyz_sha256']
                and new_meta['topology_sha256'] == rec['recovered_topology_sha256']
                and audit_json['recovered_xyz_sha256'] == rec['recovered_xyz_sha256'],
                f'Recovery output hash mismatch: {pid}')
        out['qc_report'] = 'artifacts/qm_full_msa/' + REC.name
        out['qc_report_sha256'] = recovery_sha
        out['source_group'] = 'TERMINAL_RECOVERY_V2'
        out['preparation_qc'] = 'RECOVERED_INDEPENDENT_QC_PASS'
        selected_tag = f"recovery_v2_attempt_{rec['selected_attempt']}"
        out['notes'] = 'Original terminal structure retained for provenance; never use it for xTB'
        qc_status = rec['qc_status']
    else:
        require(original_status == 'QC_PASS_NOT_XTB_RELEASED' and pid not in recovery,
                f'Unexpected terminal status: {pid}: {original_status}')

    meta = json.loads((target_dir / 'metadata.json').read_text())
    candidate = {
        'candidate': selected_tag,
        'xyz': str((target_dir / 'input.xyz').relative_to(ROOT)),
        'xyz_sha256': meta['input_xyz_sha256'],
        'pdb': str((target_dir / 'input.pdb').relative_to(ROOT)),
        'pdb_sha256': meta['input_pdb_sha256'],
    }
    verify_candidate(candidate)
    require(sha(target_dir / 'topology.json') == meta['topology_sha256'],
            f'Selected terminal topology changed: {pid}')
    require(int(meta['charge']) == int((recovery[pid]['charge'] if pid in recovery else original['charge'])),
            f'Terminal charge mismatch: {pid}')
    require(int(meta['multiplicity']) == 1 and int(meta['atom_count']) > 0,
            f'Unexpected terminal atom count/multiplicity: {pid}')
    out['charge'] = str(meta['charge'])
    out['chemistry_qc'] = qc_status
    out['validated_candidate_count'] = '1'
    out['validated_candidates_json'] = json.dumps([candidate], separators=(',', ':'), sort_keys=True)
    out['selection_status'] = 'UNIQUE_QC_INPUT_NOT_RELEASED'
    single_select(out, candidate)
    return out


def build():
    manifest_sha = verified_report(PRESCREEN)
    unmodified_sha = verified_report(UNMOD)
    original_sha = verified_report(TERM)
    recovery_sha = verified_report(REC)
    prescreen = read_csv(PRESCREEN)
    require(len(prescreen) == 1482, 'Unexpected Full-MSA prescreen size')
    groups = Counter(r['prescreen_status'] for r in prescreen)
    unmodified_rows = [r for r in prescreen if r['prescreen_status'] == 'PREP_UNMODIFIED']
    terminal_rows = [r for r in prescreen if r['prescreen_status'] == 'PREP_TERMINAL_MODIFIED']
    require(len(unmodified_rows) == 1022 and len(terminal_rows) == 150,
            'Unexpected Full-MSA preparation cohort sizes')
    source = unique(unmodified_rows + terminal_rows, 'prescreen cohorts')
    urows, trows, recrows = read_csv(UNMOD), read_csv(TERM), read_csv(REC)
    require(len(urows) == 1022 and len(trows) == 150 and len(recrows) == 17,
            'Frozen QC report row count mismatch')
    umap, tmap, rmap = unique(urows, 'unmodified QC'), unique(trows, 'terminal QC'), unique(recrows, 'recovery QC')
    require(set(umap) == {r['peptide_id'].upper() for r in unmodified_rows},
            'Unmodified QC/prescreen membership mismatch')
    require(set(tmap) == {r['peptide_id'].upper() for r in terminal_rows},
            'Terminal QC/prescreen membership mismatch')
    require(set(rmap) == {r['peptide_id'].upper() for r in trows
                         if r['independent_qc_status'] == 'GEOMETRY_REVIEW'},
            'Recovery QC membership does not match original geometry reviews')
    require(Counter(r['consolidated_status'] for r in urows) ==
            {'FULL_PREPARATION_PASS': 1012, 'CHEMISTRY_PASS_PREP_REVIEW': 5,
             'HOLD_SEVERE_STRUCTURE': 5}, 'Unmodified consolidated counts changed')
    require(Counter(r['independent_qc_status'] for r in trows) ==
            {'QC_PASS_NOT_XTB_RELEASED': 132, 'GEOMETRY_REVIEW': 17,
             'CHEMISTRY_HOLD': 1}, 'Terminal QC counts changed')
    require(all(r['qc_status'] == 'INDEPENDENT_RECOVERY_QC_PASS_NOT_XTB_RELEASED'
                for r in recrows), 'Not all recovery QC cases PASS')
    other_qc = {}
    records = []
    for p in sorted(source.values(), key=lambda r: r['peptide_id'].upper()):
        pid = p['peptide_id'].upper()
        if pid in umap:
            row = unmodified(pid, p, umap[pid], unmodified_sha, other_qc)
        else:
            row = terminal(pid, p, tmap[pid], rmap, original_sha, recovery_sha)
        records.append(row)
    require(len(records) == 1172 and len({r['peptide_id'] for r in records}) == 1172,
            'Unexpected combined manifest size/duplicates')
    counts = Counter(r['selection_status'] for r in records)
    required_counts = {
        'UNIQUE_QC_INPUT_NOT_RELEASED': 1129,
        'PENDING_CONFORMER_SELECTION': 32,
        'HOLD_PREPARATION_REVIEW': 5,
        'HOLD_SEVERE_STRUCTURE': 5,
        'HOLD_UNDEFINED_PEG5000': 1,
    }
    require(counts == required_counts, f'Combined cohort classification mismatch: {counts}')
    selected = [r for r in records if r['selection_status'] == 'UNIQUE_QC_INPUT_NOT_RELEASED']
    require(all(r['selected_xyz'] and r['selected_xyz_sha256'] and r['charge'] != ''
                and r['multiplicity'] == '1' for r in selected),
            'Incomplete uniquely selected candidate')
    require(all(not r['selected_xyz'] and not r['selected_pdb'] and not r['selected_candidate']
                for r in records if r['selection_status'] != 'UNIQUE_QC_INPUT_NOT_RELEASED'),
            'Unresolved candidate accidentally selected')
    require(all(r['xtb_release'] == 'NO' for r in records), 'Unexpected xTB release')
    return records, counts, {'prescreen_sha256': manifest_sha,
                             'unmodified_qc_sha256': unmodified_sha,
                             'terminal_qc_sha256': original_sha,
                             'recovery_qc_sha256': recovery_sha,
                             'excluded_from_current_preparation_cohorts': len(prescreen) - 1172,
                             'prescreen_statuses': dict(sorted(groups.items()))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    g = parser.add_mutually_exclusive_group(required=True)
    g.add_argument('--check', action='store_true', help='Verify source files; do not write')
    g.add_argument('--write', action='store_true', help='Create immutable CSV and SHA256')
    args = parser.parse_args()
    records, counts, provenance = build()
    print('===== COMBINED FULL-MSA INPUT INVENTORY =====')
    for k, v in sorted(counts.items()):
        print(f'{k:38s} {v:4d}')
    print('TOTAL:', len(records))
    print('NOT IN CURRENT PREPARATION COHORTS:',
          provenance['excluded_from_current_preparation_cohorts'])
    print('XTB_RELEASE: NO for all')
    print('NO_XTB_EXECUTED')
    if args.check:
        print('READ_ONLY_CHECK_PASS; NO_FILES_MODIFIED')
        return
    require(not OUTPUT.exists() and not OUTPUT.with_suffix('.sha256').exists(),
            'Output inventory exists; refusing overwrite')
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open('x', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS, lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
    checksum = sha(OUTPUT)
    OUTPUT.with_suffix('.sha256').write_text(f'{checksum}  {OUTPUT.name}\n')
    print('WROTE:', OUTPUT)
    print('SHA256:', checksum)
    print('INVENTORY_FROZEN; NO_XTB_RELEASE')


if __name__ == '__main__':
    main()
