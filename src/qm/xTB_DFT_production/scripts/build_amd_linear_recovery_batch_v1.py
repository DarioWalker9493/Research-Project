#!/usr/bin/env python3
"""Build an immutable, targeted AMD-only linear conformer recovery cohort.

Select *failed original xTB geometry optimizations* with an extremely short
N-terminal N -> C-terminal amide N distance, excluding completed pilot 11379.
No structure or QM results are modified by this inventory step.
"""
import csv
import hashlib
import math
from pathlib import Path

PROJECT = Path('/data/users/dwalker/Research-Project')
META = PROJECT / 'src/qm/xTB_DFT_production/manifests/terminal_amd_only_manifest.csv'
XTB = PROJECT / 'data/qm/msa_free/xtb/gfn2_alpb_water'
RECOVERY = PROJECT / 'data/qm/msa_free/conformer_recovery'
DEST = PROJECT / 'artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv'
PILOT = 'dbaasps_11379'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def terminal_amide_n_distance(path):
    with path.open() as fh:
        n = int(fh.readline().strip())
        fh.readline()  # XYZ comment
        data = [fh.readline().split() for _ in range(n)]
    if len(data) != n or any(len(row) < 4 for row in data):
        raise ValueError(f'Malformed XYZ: {path}')
    if data[0][0].upper() != 'N' or [r[0].upper() for r in data[-3:]] != ['N', 'H', 'H']:
        return None  # Different chemical signature: requires separate investigation
    a, b = data[0], data[-3]
    return math.dist(tuple(float(v) for v in a[1:4]),
                     tuple(float(v) for v in b[1:4]))


def main():
    if DEST.exists():
        raise FileExistsError(f'Refusing to overwrite cohort manifest: {DEST}')
    rows = []
    with META.open(newline='') as fh:
        metadata = list(csv.DictReader(fh))
    assert len({r['peptide_id'] for r in metadata}) == len(metadata), 'Duplicate peptide IDs'

    for r in sorted(metadata, key=lambda r: r['peptide_id']):
        pid = r['peptide_id']
        if pid == PILOT:
            continue
        folder = XTB / pid
        log = folder / 'xtb_opt.out'
        if (folder / '_XTB_COMPLETE').exists() or not log.is_file():
            continue
        text = log.read_text(errors='replace').lower()
        if not ('geometry optimization did not converge' in text
                and 'abnormal termination of xtb' in text):
            continue

        original_xyz = folder / 'input.xyz'
        if not original_xyz.is_file():
            raise FileNotFoundError(original_xyz)
        nn = terminal_amide_n_distance(original_xyz)
        if nn is None or nn >= 1.0:
            continue

        af3 = Path(r['af3_model_cif'])
        if not af3.is_absolute():
            af3 = PROJECT / af3
        if not af3.is_file():
            raise FileNotFoundError(af3)
        for version in ('linear_v1', 'linear_relaxed_v1'):
            if (RECOVERY / pid / version).exists():
                raise FileExistsError(f'Existing output requires review: {pid}/{version}')
        rows.append({
            'array_index': len(rows),
            'peptide_id': pid,
            'sequence': r['sequence'],
            'input_terminal_nn_angstrom': f'{nn:.5f}',
            'original_xtb_input_sha256': sha(original_xyz),
            'original_af3_sha256': sha(af3),
        })

    print(f'Identified {len(rows)} additional AMD-only overlap failures (pilot {PILOT} excluded).')
    if len(rows) != 47:
        raise RuntimeError(f'Expected 47 after previous audit, got {len(rows)}; review before scheduling')
    DEST.parent.mkdir(parents=True, exist_ok=True)
    with DEST.open('x', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(f'Immutable cohort manifest: {DEST}')
    print('Index range: 0-46')
    print('First IDs:', ', '.join(r['peptide_id'] for r in rows[:5]))


if __name__ == '__main__':
    main()
