#!/usr/bin/env python3
"""Build a frozen 1225-entry Full-MSA candidate-level xTB planning manifest.

Reads the immutable combined QC input inventory and expands 32 multiconformer
unmodified peptides to three xTB jobs each. NO xTB computations or release.
Uses source SHA256 and original independent QC; not a fresh chemistry-QC pass.
"""
import argparse
import csv
import hashlib
import io
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
ART = ROOT / 'artifacts/qm_full_msa'
SOURCE = ART / 'full_msa_combined_input_inventory_v1.csv'
DEST = ART / 'full_msa_xtb_candidate_manifest_v1.csv'

COLUMNS = [
    'xtb_task_id', 'xtb_case_id', 'peptide_id', 'cohort', 'source_group',
    'candidate', 'conformer_policy', 'group_size', 'xyz', 'xyz_sha256',
    'pdb', 'pdb_sha256', 'atom_count', 'element_formula',
    'charge', 'multiplicity', 'disulfide_count', 'n_terminus', 'c_terminus',
    'af3_source_cif', 'af3_source_sha256', 'source_qc_report',
    'source_qc_sha256', 'inventory_sha256', 'input_qc_status',
    'xtb_release', 'xtb_status',
]
# Sufficient for the atoms in this peptide preparation cohort. Explicitly
# stop if an unexpected element appears instead of guessing electron parity.
ATOMIC_NUMBERS = {
    'H': 1, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'P': 15,
    'S': 16, 'Cl': 17, 'Br': 35, 'I': 53,
}
EXPECTED = {
    'UNIQUE_QC_INPUT_NOT_RELEASED': 1129,
    'PENDING_CONFORMER_SELECTION': 32,
    'HOLD_PREPARATION_REVIEW': 5,
    'HOLD_SEVERE_STRUCTURE': 5,
    'HOLD_UNDEFINED_PEG5000': 1,
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def verify_frozen_csv(path):
    sidecar = path.with_suffix('.sha256')
    require(path.is_file() and sidecar.is_file(),
            f'Missing frozen manifest/checksum: {path}')
    expected = sidecar.read_text(encoding='utf-8').split()
    actual = sha(path)
    require(expected == [actual, path.name],
            f'Frozen manifest hash mismatch: {path}')
    return actual


def relative_file(name, expected_hash):
    p = Path(name)
    require(name and not p.is_absolute() and '..' not in p.parts,
            f'Unsafe input path: {name}')
    target = (ROOT / p).resolve(strict=True)
    require(target.is_file() and target.is_relative_to(ROOT.resolve()),
            f'Input missing or outside project: {name}')
    require(len(expected_hash) == 64 and sha(target) == expected_hash,
            f'SHA256 mismatch: {name}')
    return target


def xyz_signature(path):
    # Only atom identity/composition is needed; coordinates passed through as-is.
    # This does NOT replace independently performed chemical/geometry QC.
    with path.open(encoding='utf-8') as stream:
        first = stream.readline().strip()
        require(first.isdecimal(), f'Invalid XYZ atom count: {path}')
        n = int(first)
        require(n > 0 and stream.readline() != '', f'Invalid XYZ header: {path}')
        symbols = []
        for i in range(n):
            tokens = stream.readline().split()
            require(len(tokens) == 4 and tokens[0] in ATOMIC_NUMBERS,
                    f'Unsupported/malformed XYZ atom {i + 1}: {path}')
            require(all(math.isfinite(float(x)) for x in tokens[1:]),
                    f'Nonfinite XYZ coordinates: {path}')
            symbols.append(tokens[0])
        require(not stream.read().strip(), f'Extra XYZ atoms/lines: {path}')
    counts = Counter(symbols)
    formula = ''.join(f'{elem}{counts[elem]}' for elem in sorted(counts))
    return n, formula, counts


def verify_metadata(xyz_path, pid, charge, multiplicity, candidate, cohort):
    folder = xyz_path.parent
    metadata_file = folder / 'metadata.json'
    require(metadata_file.is_file(), f'Missing structure metadata: {folder}')
    meta = json.loads(metadata_file.read_text(encoding='utf-8'))
    require(str(meta.get('peptide_id', '')).upper() == pid,
            f'Metadata peptide ID mismatch: {pid} / {folder}')
    if 'candidate' in meta:
        require(meta['candidate'] == candidate,
                f'Conformer metadata mismatch: {pid} {candidate}')
    stored_charge = meta.get('charge', meta.get('total_charge'))
    require(stored_charge is not None and
            math.isfinite(float(stored_charge)) and
            abs(float(stored_charge) - charge) < 0.01,
            f'Charge mismatch: {pid} {candidate}')
    if 'multiplicity' in meta:
        require(int(meta['multiplicity']) == multiplicity,
                f'Multiplicity mismatch: {pid}')
    release = meta.get('xtb_release', 'NO')
    require(release is False or release == 'NO',
            f'Unexpected xTB release state: {pid}')
    # Standard prepared structures have these sidecars; recovery conformers
    # are QC-validated by the consolidated report but do not require them.
    for filename, expected in [('charge.txt', charge),
                               ('multiplicity.txt', multiplicity)]:
        sidecar = folder / filename
        if sidecar.is_file():
            require(int(sidecar.read_text().strip()) == expected,
                    f'Incorrect {filename}: {pid}')
    if cohort == 'TERMINAL_MODIFIED':
        require((folder / '_PREP_COMPLETE').is_file(),
                f'Incomplete terminal preparation: {pid}')


def parse_inventory():
    source_sha = verify_frozen_csv(SOURCE)
    with SOURCE.open(newline='', encoding='utf-8-sig') as stream:
        items = list(csv.DictReader(stream))
    require(len(items) == 1172, f'Expected 1172 peptide inventory rows, got {len(items)}')
    require(len({r['peptide_id'] for r in items}) == 1172,
            'Duplicate peptide IDs in inventory')
    counts = Counter(r['selection_status'] for r in items)
    require(counts == EXPECTED, f'Unexpected frozen inventory states: {counts}')
    require(all(r['xtb_release'] == 'NO' for r in items),
            'Previously released input found')
    return sorted(items, key=lambda r: r['peptide_id']), source_sha


def build():
    inventory, source_sha = parse_inventory()
    jobs = []
    selected_by_group = defaultdict(list)
    skip = Counter()
    for row in inventory:
        pid, state = row['peptide_id'], row['selection_status']
        cohort = row['cohort']
        require(cohort in ('UNMODIFIED', 'TERMINAL_MODIFIED'),
                f'Unexpected cohort: {pid}')
        if state not in ('UNIQUE_QC_INPUT_NOT_RELEASED',
                         'PENDING_CONFORMER_SELECTION'):
            skip[state] += 1
            require(not row['selected_xyz'] and not row['selected_candidate'],
                    f'Excluded input has a selected geometry: {pid}')
            continue
        candidates = json.loads(row['validated_candidates_json'])
        count = 1 if state == 'UNIQUE_QC_INPUT_NOT_RELEASED' else 3
        require(len(candidates) == int(row['validated_candidate_count']) == count,
                f'Candidate cardinality mismatch: {pid}')
        if count == 3:
            require(cohort == 'UNMODIFIED' and
                    {c['candidate'] for c in candidates} ==
                    {'candidate_01', 'candidate_02', 'candidate_03'} and
                    not row['selected_xyz'] and not row['selected_candidate'],
                    f'Invalid three-conformer group or premature selection: {pid}')
        else:
            require(candidates[0]['candidate'] == row['selected_candidate'] and
                    candidates[0]['xyz'] == row['selected_xyz'] and
                    candidates[0]['xyz_sha256'] == row['selected_xyz_sha256'] and
                    candidates[0]['pdb'] == row['selected_pdb'] and
                    candidates[0]['pdb_sha256'] == row['selected_pdb_sha256'],
                    f'Single conformer differs from inventory selection: {pid}')
        require(row['chemistry_qc'] in
                ('PASS', 'QC_PASS_NOT_XTB_RELEASED',
                 'INDEPENDENT_RECOVERY_QC_PASS_NOT_XTB_RELEASED'),
                f'Chemistry QC not accepted: {pid}')
        require(row['charge'] != '' and row['multiplicity'] == '1',
                f'Missing/unsupported charge or multiplicity: {pid}')
        q, mult = int(row['charge']), int(row['multiplicity'])
        require(int(row['disulfide_count']) > 0, f'Expected disulfide bonds: {pid}')
        if cohort == 'UNMODIFIED':
            require(row['preparation_qc'] == 'PASS', f'Unmodified preparation review: {pid}')
        else:
            require(row['source_group'] in ('TERMINAL150', 'TERMINAL_RECOVERY_V2'),
                    f'Unexpected terminal source: {pid}')
        # Source QC report and source AF3 CIF have already been independently
        # checked by the frozen inventory creator. Verify them again here.
        relative_file(row['qc_report'], row['qc_report_sha256'])
        cif = Path(row['af3_source_cif'])
        require(cif.is_absolute() and cif.is_file() and
                sha(cif) == row['af3_source_sha256'],
                f'AF3 source changed: {pid}')
        if row['source_group'] == 'TERMINAL_RECOVERY_V2':
            require(count == 1 and candidates[0]['xyz'].startswith(
                'data/qm/full_msa/terminal150_recovery_v2/'),
                f'Terminal recovery points to wrong structure: {pid}')
        signatures = []
        for c in sorted(candidates, key=lambda c: c['candidate']):
            path = relative_file(c['xyz'], c['xyz_sha256'])
            relative_file(c['pdb'], c['pdb_sha256'])
            n, formula, elements = xyz_signature(path)
            require((sum(ATOMIC_NUMBERS[k] * v for k, v in elements.items()) - q) % 2 == 0,
                    f'Non-singlet electron parity: {pid} {c["candidate"]}')
            verify_metadata(path, pid, q, mult, c['candidate'], cohort)
            signatures.append((n, formula))
            job = dict.fromkeys(COLUMNS, '')
            job.update({
                'xtb_task_id': str(len(jobs)),
                'xtb_case_id': f'fullmsa_{len(jobs):04d}',
                'peptide_id': pid,
                'cohort': cohort,
                'source_group': row['source_group'],
                'candidate': c['candidate'],
                'conformer_policy': 'LOWEST_VALID_GFN2_XTB_FINAL_ENERGY'
                    if count == 3 else 'ONLY_VALIDATED_CONFORMER',
                'group_size': str(count),
                'xyz': c['xyz'], 'xyz_sha256': c['xyz_sha256'],
                'pdb': c['pdb'], 'pdb_sha256': c['pdb_sha256'],
                'atom_count': str(n), 'element_formula': formula,
                'charge': str(q), 'multiplicity': str(mult),
                'disulfide_count': row['disulfide_count'],
                'n_terminus': row['n_terminus'],
                'c_terminus': row['c_terminus'],
                'af3_source_cif': row['af3_source_cif'],
                'af3_source_sha256': row['af3_source_sha256'],
                'source_qc_report': row['qc_report'],
                'source_qc_sha256': row['qc_report_sha256'],
                'inventory_sha256': source_sha,
                'input_qc_status': 'INDEPENDENT_QC_VALIDATED',
                'xtb_release': 'NO', 'xtb_status': 'PENDING_PREFLIGHT',
            })
            jobs.append(job)
            selected_by_group[cohort].append(job)
        require(len(set(signatures)) == 1,
                f'Conformers differ in chemical composition: {pid} {signatures}')
    require(len(jobs) == 1225, f'Expected 1225 candidate jobs, got {len(jobs)}')
    by_cohort = Counter(j['cohort'] for j in jobs)
    require(by_cohort == {'UNMODIFIED': 1076, 'TERMINAL_MODIFIED': 149},
            f'Invalid candidate cohort counts: {by_cohort}')
    by_peptide = Counter(j['peptide_id'] for j in jobs)
    require(len(by_peptide) == 1161 and
            Counter(by_peptide.values()) == {1: 1129, 3: 32},
            'Unexpected peptide/conformer multiplicities')
    require(Counter(j['source_group'] for j in jobs
                    if j['cohort'] == 'TERMINAL_MODIFIED') ==
            {'TERMINAL150': 132, 'TERMINAL_RECOVERY_V2': 17},
            'Incorrect terminal original/recovery paths')
    require(skip == {'HOLD_PREPARATION_REVIEW': 5,
                     'HOLD_SEVERE_STRUCTURE': 5,
                     'HOLD_UNDEFINED_PEG5000': 1},
            f'Incorrect exclusions: {skip}')
    return jobs, skip


def serialize(rows):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=COLUMNS, lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode('utf-8')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check', action='store_true', help='Read-only source verification')
    mode.add_argument('--write', action='store_true', help='Write immutable manifest and SHA256')
    mode.add_argument('--verify', action='store_true', help='Reproduce and verify frozen output')
    args = p.parse_args()
    rows, exclusions = build()
    content = serialize(rows)
    checksum = hashlib.sha256(content).hexdigest()
    print('===== FULL-MSA xTB CANDIDATE PREFLIGHT =====')
    print('Unique unmodified inputs: 980')
    print('Unmodified multiconformer inputs: 32 x 3 = 96')
    print('Terminal original inputs: 132')
    print('Terminal recovered v2 inputs: 17')
    print('TOTAL xTB CANDIDATES:', len(rows))
    print('UNIQUE PEPTIDES:', len({r['peptide_id'] for r in rows}))
    print('EXCLUDED:', dict(sorted(exclusions.items())))
    print('XTB_RELEASE: NO; NO_XTB_EXECUTED')
    if args.check:
        print('CANDIDATE_MANIFEST_READ_ONLY_CHECK_PASS; NO_FILES_MODIFIED')
        return
    if args.verify:
        require(DEST.is_file() and DEST.read_bytes() == content,
                'Frozen candidate manifest does not match source reconstruction')
        require(verify_frozen_csv(DEST) == checksum,
                'Candidate manifest checksum mismatch')
        print('FROZEN_CANDIDATE_MANIFEST_REPRODUCIBLE_PASS')
        return
    require(not DEST.exists() and not DEST.with_suffix('.sha256').exists(),
            'Refusing to overwrite existing candidate manifest')
    DEST.parent.mkdir(parents=True, exist_ok=True)
    with DEST.open('xb') as stream:
        stream.write(content)
    DEST.with_suffix('.sha256').write_text(
        f'{checksum}  {DEST.name}\n', encoding='utf-8')
    print('WROTE:', DEST)
    print('SHA256:', checksum)
    print('CANDIDATE_MANIFEST_FROZEN; NO_XTB_RELEASE')


if __name__ == '__main__':
    main()
