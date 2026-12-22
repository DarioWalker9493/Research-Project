#!/usr/bin/env python3
"""Read-only independent chemistry/geometry QC of Full-MSA terminal150.

The optional --write creates ONLY a new CSV report and SHA256 checksum.
It does not modify preparation outputs and NEVER approves xTB release.
"""
import argparse
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBxFile
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path(__file__).resolve().parents[4]
MANIFEST = ROOT / 'src/qm/xTB_DFT_production/manifests/full_msa_qm_prescreen_v1.csv'
RAW = ROOT / 'data/raw/dbaasp/peptides'
PREP = ROOT / 'data/qm/full_msa/terminal_modified_prepared_v1'
REPORT = ROOT / 'artifacts/qm_full_msa/full_msa_terminal150_independent_qc_v1.csv'
FIELDS = ['task_id','peptide_id','n_terminus','c_terminus','preparation_status',
          'independent_qc_status','reason','atoms','charge','disulfide_count',
          'ca_stereocenters_compared','min_nonbonded_heavy_A','severe_contacts',
          'xyz_sha256','topology_sha256']


def need(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def name(value):
    if isinstance(value, dict):
        value = value.get('name')
    return str(value or 'NONE').strip().upper()


def formula_counter(formula):
    return +Counter({k: int(v or 1) for k, v in
                     re.findall(r'([A-Z][a-z]?)(\d*)', formula)})


def expected_elements(seq, ncap, ccap, nss):
    mol = Chem.MolFromFASTA(seq)
    need(mol is not None, 'Cannot build independent FASTA formula')
    atoms = formula_counter(rdMolDescriptors.CalcMolFormula(mol))
    atoms['H'] += seq.count('K') + seq.count('R') - seq.count('D') - seq.count('E') - 2*nss
    if ncap == 'NONE':
        atoms['H'] += 1
    elif ncap in ('ACT','C14','C16'):
        n = {'ACT': 2, 'C14': 14, 'C16': 16}[ncap]
        atoms['C'] += n
        atoms['O'] += 1
        atoms['H'] += 2*n - 2
    elif ncap == 'FMOC':
        atoms['C'] += 15
        atoms['O'] += 2
        atoms['H'] += 10
    else:
        raise ValueError('Unsupported N cap '+ncap)
    if ccap == 'AMD':
        atoms['N'] += 1
        atoms['O'] -= 1
        atoms['H'] += 1
    elif ccap == 'NONE':
        atoms['H'] -= 1
    else:
        raise ValueError('Unsupported C cap '+ccap)
    need(all(n>=0 for n in atoms.values()), 'Negative formula counter')
    return +atoms


def expect_fmoc_graph(atoms, adjacency, n_idx, first_res):
    """Compare complete Fmoc heavy-atom connectivity to independent RDKit graph.

    Template methyl C is only an anchor proxy for peptide CA and is omitted.
    Bond orders are deliberately ignored: topology bond orders may be unspecified.
    """
    f_atoms = [a['index'] for a in atoms if a['residue_index'] == first_res
               and re.fullmatch(r'F\d+', a['name']) and a['element'] != 'H']
    nodes = [n_idx] + f_atoms
    need(len(nodes) == 18, f'FMOC expected 17 new heavy atoms, got {len(f_atoms)}')
    need(Counter(atoms[i]['element'] for i in f_atoms) == Counter({'C':15,'O':2}),
         'FMOC elemental fragment mismatch')
    node_set = set(nodes)
    a_el = {i: atoms[i]['element'] for i in nodes}
    a_adj = {i: adjacency[i] & node_set for i in nodes}

    template = Chem.MolFromSmiles('CNC(=O)OCC1c2ccccc2-c2ccccc21')
    need(template is not None, 'Invalid FMOC reference')
    ref_nodes = [a.GetIdx() for a in template.GetAtoms() if a.GetIdx() != 0]
    ref_set = set(ref_nodes)
    r_el = {i: template.GetAtomWithIdx(i).GetSymbol() for i in ref_nodes}
    r_adj = {i: {j.GetIdx() for j in template.GetAtomWithIdx(i).GetNeighbors()}
             & ref_set for i in ref_nodes}
    need(len(ref_nodes) == len(nodes), 'FMOC graph size mismatch')
    # N is a fixed anchor in both graphs; all other nodes use element/degree signatures.
    def signature(i, el, adj):
        return (el[i], len(adj[i]), tuple(sorted(el[j] for j in adj[i])))
    order = sorted(ref_nodes, key=lambda i: (i != 1, -len(r_adj[i]), r_el[i]))
    candidates = {i: [j for j in nodes if signature(i,r_el,r_adj) ==
                       signature(j,a_el,a_adj)] for i in ref_nodes}
    candidates[1] = [n_idx]
    mapping = {}
    used = set()
    def match(k):
        if k == len(order):
            return True
        i = order[k]
        for j in candidates[i]:
            if j in used:
                continue
            if any(((old in r_adj[i]) != (new in a_adj[j]))
                   for old,new in mapping.items()):
                continue
            mapping[i] = j
            used.add(j)
            if match(k+1):
                return True
            used.remove(j)
            del mapping[i]
        return False
    need(match(0), 'FMOC heavy-atom graph does not match exact reference')


def signed_ca_volume(coords, idx):
    keys = [(idx, n) for n in ('CA','N','C','CB')]
    if not all(k in coords for k in keys):
        return None
    ca,n,c,cb = (coords[k] for k in keys)
    return float(np.linalg.det(np.stack([n-ca,c-ca,cb-ca])))


def reference_ca(path):
    ref = PDBxFile(str(path))
    residues = list(ref.topology.residues())
    xyz = np.asarray(ref.positions.value_in_unit(unit.angstrom), float)
    coords = {}
    for idx, residue in enumerate(residues, 1):
        for atom in residue.atoms():
            if atom.name in ('CA','N','C','CB'):
                key = (idx,atom.name)
                need(key not in coords, 'Duplicate AF3 backbone atom')
                coords[key] = xyz[atom.index]
    return coords


def evaluate(task, row):
    pid = row['peptide_id'].upper()
    seq = row['sequence'].upper()
    source = RAW / f'{pid}.json'
    raw = json.loads(source.read_text())
    ncap, ccap = name(raw.get('nTerminus')), name(raw.get('cTerminus'))
    folder = PREP / pid.lower()
    meta = json.loads((folder/'metadata.json').read_text())
    status = meta['status']
    record = {'task_id':task,'peptide_id':pid,'n_terminus':ncap,'c_terminus':ccap,
              'preparation_status':status,'independent_qc_status':'', 'reason':'',
              'atoms':'','charge':'','disulfide_count':'', 'ca_stereocenters_compared':'',
              'min_nonbonded_heavy_A':'','severe_contacts':'',
              'xyz_sha256':'','topology_sha256':''}
    need(meta['peptide_id'] == pid and meta['task_id'] == task,
         'Metadata peptide/task mismatch')
    need(meta['source_cif_sha256'] == sha(Path(row['canonical_ibu_cif'])),
         'AF3 source checksum mismatch')
    need(meta['raw_json_sha256'] == sha(source), 'DBAASP source checksum mismatch')
    need(raw['sequence'].upper() == seq, 'DBAASP sequence mismatch')
    if ncap == 'PEG 5000':
        need(ccap == 'AMD' and pid == 'DBAASPR_16474' and status == 'CHEMISTRY_HOLD',
             'Incorrect PEG HOLD metadata')
        need(not any((folder/f).exists() for f in ('input.xyz','input.pdb','topology.json')),
             'PEG must not have atomistic structure')
        record['independent_qc_status'] = 'CHEMISTRY_HOLD'
        record['reason'] = 'PEG_5000_UNDEFINED_POLYMER_MW'
        return record
    need((meta['n_terminus'],meta['c_terminus']) == (ncap,ccap),
         'Terminal modification mismatch')
    need(status in ('PREPARATION_QC_PENDING_INDEPENDENT','PREPARATION_GEOMETRY_REVIEW'),
         'Invalid preparation status')
    need((folder/'_PREP_COMPLETE').exists(), 'Missing preparation marker')
    for filename, field in (('input.xyz','input_xyz_sha256'),
                            ('input.pdb','input_pdb_sha256'),
                            ('topology.json','topology_sha256')):
        need(sha(folder/filename) == meta[field], f'SHA mismatch: {filename}')
    record['xyz_sha256'] = meta['input_xyz_sha256']
    record['topology_sha256'] = meta['topology_sha256']
    top = json.loads((folder/'topology.json').read_text())
    atoms, bonds = top['atoms'], top['bonds']
    n = len(atoms)
    need(n == meta['atom_count'], 'Atom count mismatch')
    need([a['index'] for a in atoms] == list(range(n)), 'Invalid topology atom indices')
    need(all(0 <= a['residue_index'] < len(seq) for a in atoms),
         'Residue indices invalid')
    record['atoms'] = n
    xyzlines = (folder/'input.xyz').read_text().splitlines()
    need(int(xyzlines[0]) == n and len(xyzlines) == n+2, 'XYZ length mismatch')
    splits = [x.split() for x in xyzlines[2:]]
    need(all(len(x) == 4 for x in splits), 'XYZ record invalid')
    need([s[0] for s in splits] == [a['element'] for a in atoms],
         'XYZ element mismatch')
    xyz = np.asarray([[float(v) for v in s[1:]] for s in splits])
    need(np.isfinite(xyz).all(), 'Non-finite XYZ coordinates')
    pdb_lines = [line for line in (folder/'input.pdb').read_text().splitlines()
                 if line.startswith(('ATOM  ','HETATM'))]
    need(len(pdb_lines) == n, 'PDB atom count mismatch')
    need([line[12:16].strip() for line in pdb_lines] == [a['name'] for a in atoms],
         'PDB atom-name/order mismatch')
    pdb_xyz = np.asarray([[float(line[j:j+8]) for j in (30,38,46)]
                          for line in pdb_lines])
    need(np.max(abs(pdb_xyz-xyz)) < .003, 'XYZ/PDB coordinates disagree')

    # All covalent edges and element counts reconstructed from saved topology.
    adj = [set() for _ in atoms]
    for bond in bonds:
        i,j = bond['atom1_index'],bond['atom2_index']
        need(0 <= i < n and 0 <= j < n and i != j and j not in adj[i],
             'Invalid/duplicate bond')
        adj[i].add(j)
        adj[j].add(i)
    need(all(adj), 'Disconnected atom')
    need(all(len(adj[a['index']]) == 1 for a in atoms if a['element'] == 'H'),
         'Hydrogen valence not 1')
    need(all(a['element'] in {'C','H','N','O','S'} for a in atoms),
         'Unexpected element')
    observed = Counter(a['element'] for a in atoms)
    expected_ss = set()
    for bond in raw.get('intrachainBonds') or []:
        need(name(bond.get('type')) == 'DSB', 'Non-DSB intrachain chemistry')
        i,j = sorted((int(bond['position1']),int(bond['position2'])))
        need(1 <= i < j <= len(seq) and seq[i-1] == seq[j-1] == 'C',
             'Bad raw disulfide annotation')
        expected_ss.add((i,j))
    need(len(expected_ss) == int(row['disulfide_bond_count']),
         'Disulfide count vs manifest mismatch')
    need({tuple(p) for p in meta['disulfide_pairs_1based']} == expected_ss,
         'Metadata disulfide pairs mismatch')
    actual_ss = set()
    for b in bonds:
        i,j = b['atom1_index'],b['atom2_index']
        ai,aj = atoms[i],atoms[j]
        if ai['name'] == aj['name'] == 'SG' and ai['element'] == aj['element'] == 'S':
            actual_ss.add(tuple(sorted((ai['residue_index']+1,aj['residue_index']+1))))
    need(actual_ss == expected_ss, 'Disulfide connectivity mismatch')
    for a in atoms:
        if a['name'] == 'SG' and a['residue_index']+1 in {x for p in expected_ss for x in p}:
            need(all(atoms[j]['element'] != 'H' for j in adj[a['index']]),
                 'Disulfide sulfur still carries H')
    record['disulfide_count'] = len(expected_ss)
    need(observed == expected_elements(seq,ncap,ccap,len(expected_ss)),
         f'Independent formula mismatch expected={expected_elements(seq,ncap,ccap,len(expected_ss))} actual={observed}')
    charge = seq.count('K') + seq.count('R') - seq.count('D') - seq.count('E') + (ccap=='AMD') - (ncap!='NONE')
    need(int(meta['charge']) == charge and int(meta['multiplicity']) == 1,
         'Independent charge/multiplicity mismatch')
    record['charge'] = charge

    # Independently inspect terminal bond identities.
    first, last = 0, len(seq)-1
    def names(res):
        a = [x for x in atoms if x['residue_index'] == res]
        need(len({x['name'] for x in a}) == len(a), 'Duplicate atom name in residue')
        return {x['name']:x['index'] for x in a}
    a0, aL = names(first), names(last)
    need('N' in a0 and 'C' in aL and 'O' in aL, 'Terminal backbone missing')
    if ccap == 'AMD':
        need('OXT' not in aL and all(k in aL for k in ('NT','HT1','HT2')),
             'C-terminal amide atom identity incorrect')
        nt = aL['NT']
        need(adj[nt] == {aL['C'],aL['HT1'],aL['HT2']},
             'C-terminal amide N connectivity incorrect')
    else:
        need('OXT' in aL and 'NT' not in aL and aL['OXT'] in adj[aL['C']],
             'Standard C-terminus topology incorrect')
    if ncap == 'NONE':
        need('AC' not in a0 and not any(re.fullmatch(r'F\d+',s) for s in a0),
             'Unmodified N terminus has cap atoms')
    elif ncap in ('ACT','C14','C16'):
        need('AC' in a0 and 'AO' in a0 and a0['AC'] in adj[a0['N']]
             and a0['AO'] in adj[a0['AC']], 'N-acyl carbonyl attachment incorrect')
        ncarb = {'ACT':2,'C14':14,'C16':16}[ncap]
        last_cap = a0['AC']
        for k in range(1,ncarb):
            need(f'C{k}' in a0 and a0[f'C{k}'] in adj[last_cap],
                 f'N-acyl carbon chain broken at {k}')
            last_cap = a0[f'C{k}']
    elif ncap == 'FMOC':
        expect_fmoc_graph(atoms,adj,a0['N'],first)

    # Every original C-alpha stereocenter must retain handedness.
    base = reference_ca(Path(row['canonical_ibu_cif']))
    prepared = {(a['residue_index']+1,a['name']):xyz[a['index']]
                for a in atoms if a['name'] in ('CA','N','C','CB')}
    checked = 0
    for idx,aa in enumerate(seq,1):
        if aa == 'G':
            continue
        old,new = signed_ca_volume(base,idx),signed_ca_volume(prepared,idx)
        if old is None or new is None:
            continue
        need(abs(old) > .20 and abs(new) > .20 and old*new > 0,
             f'C-alpha stereochemistry changed/degenerate at residue {idx}')
        checked += 1
    need(checked > 0,'No stereocenters compared')
    record['ca_stereocenters_compared'] = checked

    # Bond geometry and independent 1-3-excluded heavy-atom contact screen.
    for i in range(n):
        for j in adj[i]:
            if i >= j:
                continue
            elements = {atoms[i]['element'],atoms[j]['element']}
            d = float(np.linalg.norm(xyz[i]-xyz[j]))
            if 'H' in elements:
                lower,upper = .65,1.45
            elif elements == {'S'}:
                lower,upper = 1.70,2.50
            else:
                lower,upper = .85,2.25
            need(lower <= d <= upper,
                 f'Abnormal covalent bond {i}-{j} {d:.3f} A')
    heavy = [i for i,a in enumerate(atoms) if a['element']!='H']
    closest = float('inf')
    contacts = []
    for k,i in enumerate(heavy):
        near = adj[i] | {i}
        for j in adj[i]:
            near.update(adj[j])
        for j in heavy[k+1:]:
            if j in near:
                continue
            d = float(np.linalg.norm(xyz[i]-xyz[j]))
            closest = min(closest,d)
            if d < 1.65:
                contacts.append((i,j,round(d,4)))
    need(len(contacts) == meta['geometry_qc']['severe_heavy_contact_count'],
         'Independent contact count disagrees with preparation')
    need(abs(closest-meta['geometry_qc']['min_nonbonded_heavy_A']) <= .002,
         'Independent minimum heavy distance disagrees')
    record['min_nonbonded_heavy_A'] = round(closest,4)
    record['severe_contacts'] = len(contacts)
    if contacts or status == 'PREPARATION_GEOMETRY_REVIEW':
        record['independent_qc_status'] = 'GEOMETRY_REVIEW'
        worst = sorted(contacts,key=lambda x:x[2])[:3]
        record['reason'] = f'{len(contacts)} severe contacts; nearest={worst}; preparation={status}'
    else:
        record['independent_qc_status'] = 'QC_PASS_NOT_XTB_RELEASED'
        record['reason'] = 'Formula/connectivity/SS/CA-stereo/bonds/geometry verified'
    return record


def main():
    p = argparse.ArgumentParser()
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument('--pilot', action='store_true')
    g.add_argument('--all', action='store_true')
    p.add_argument('--write', action='store_true', help='Create immutable CSV+SHA only (requires --all)')
    args = p.parse_args()
    need(not args.write or args.all, '--write requires --all')
    rows = [r for r in csv.DictReader(MANIFEST.open(newline=''))
            if r['prescreen_status']=='PREP_TERMINAL_MODIFIED']
    need(len(rows)==150, 'Expected exactly 150 records')
    selected = (list(range(150)) if args.all else
                [8,12,16,36,43,48,62,96,122,146])
    results=[]
    count=Counter()
    for task in selected:
        row = rows[task]
        try:
            r = evaluate(task,row)
        except Exception as exc:
            r = dict.fromkeys(FIELDS,'')
            r.update(task_id=task,peptide_id=row['peptide_id'].upper(),
                     independent_qc_status='CHEMISTRY_OR_INTEGRITY_REVIEW',
                     reason=f'{type(exc).__name__}: {exc}')
        count[r['independent_qc_status']]+=1
        results.append(r)
        print(f"{r['independent_qc_status']:30s} task={task:3d} "
              f"id={r['peptide_id']:17s} {r['reason']}",flush=True)
    print('\n===== FULL-MSA TERMINAL150 INDEPENDENT QC =====')
    print('Checked:',len(results),'of 150')
    for key,n in sorted(count.items()):
        print(f'{key:30s}: {n}')
    if args.write:
        REPORT.parent.mkdir(parents=True,exist_ok=True)
        need(not REPORT.exists() and not REPORT.with_suffix('.sha256').exists(),
             'Report already exists: refusing overwrite')
        with REPORT.open('x',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=FIELDS)
            w.writeheader()
            w.writerows(results)
        REPORT.with_suffix('.sha256').write_text(
            f'{sha(REPORT)}  {REPORT.name}\n')
        print('SAVED_REPORT:',REPORT)
    print('INPUT_FILES_UNCHANGED')
    print('NO_XTB_EXECUTED')
    print('XTB_RELEASE_NOT_GRANTED')


if __name__ == '__main__':
    main()
