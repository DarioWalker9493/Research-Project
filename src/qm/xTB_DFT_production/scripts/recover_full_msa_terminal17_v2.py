#!/usr/bin/env python3
"""Version 2: one-runner, disulfide-aware Full-MSA terminal17 recovery.

Reads the immutable independent QC cohort; never alters existing AF3 or
terminal150 preparation data. Uses separate v2 outputs; corrects the
OpenMM Vec3/NumPy interface exposed by v1 pilot. No xTB/DFT.

Use --plan or --array-list on the login node. Use --task-id on a compute node.
"""
import argparse
import csv
import hashlib
import json
import os
import tempfile
from collections import Counter
from itertools import combinations, product
from pathlib import Path

import numpy as np
from openmm import (Context, Vec3, CustomBondForce, CustomExternalForce,
                    LocalEnergyMinimizer, Platform, VerletIntegrator, unit)
from openmm.app import ForceField, NoCutoff, PDBFile
from pdbfixer import PDBFixer

import prepare_full_msa_unmodified_v1 as ss
import prepare_full_msa_terminal150_v1 as prep
import qc_full_msa_terminal150_v1 as qc
from prepare_one_terminal_amd import amidate_c_terminus
from prepare_one_terminal_n_acyl import modify_structure

ROOT = Path(__file__).resolve().parents[4]
SRC = ROOT / 'data/qm/full_msa/terminal_modified_prepared_v1'
DEST = ROOT / 'data/qm/full_msa/terminal150_recovery_v2'
AUDITS = ROOT / 'artifacts/qm_full_msa/terminal150_recovery_v2'
REPORT = ROOT / 'artifacts/qm_full_msa/full_msa_terminal150_independent_qc_v1.csv'
MANIFEST = ROOT / 'src/qm/xTB_DFT_production/manifests/full_msa_qm_prescreen_v1.csv'
RAW = ROOT / 'data/raw/dbaasp/peptides'


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rows():
    sha_path = REPORT.with_suffix('.sha256')
    token = sha_path.read_text().split()
    need(len(token) == 2 and token[0] == digest(REPORT)
         and token[1] == REPORT.name, 'Frozen independent-QC SHA mismatch')
    with MANIFEST.open(newline='') as f:
        all_rows = [r for r in csv.DictReader(f)
                    if r['prescreen_status'] == 'PREP_TERMINAL_MODIFIED']
    need(len(all_rows) == 150, 'Expected 150 terminal cases')
    with REPORT.open(newline='') as f:
        results = list(csv.DictReader(f))
    need(len(results) == 150, 'QC report incomplete')
    need(all(int(r['task_id']) == i and
             r['peptide_id'].upper() == all_rows[i]['peptide_id'].upper()
             for i, r in enumerate(results)), 'QC report/manifest mismatch')
    chosen = [(i, all_rows[i], r) for i, r in enumerate(results)
              if r['independent_qc_status'] == 'GEOMETRY_REVIEW']
    need(len(chosen) == 17, 'Expected 17 geometry reviews')
    need(Counter(r['independent_qc_status'] for r in results) == {
        'QC_PASS_NOT_XTB_RELEASED': 132,
        'GEOMETRY_REVIEW': 17,
        'CHEMISTRY_HOLD': 1,
    }, 'Unexpected frozen QC classification')
    return chosen


def atom_index(residue, name):
    match = [a.index for a in residue.atoms() if a.name == name]
    need(len(match) == 1, f'{residue.index+1}:{name} not unique')
    return match[0]


def graph(top):
    atoms = list(top.atoms())
    adj = [set() for _ in atoms]
    for a, b in top.bonds():
        adj[a.index].add(b.index)
        adj[b.index].add(a.index)
    return atoms, adj


def moving_side(adj, a, b):
    """Only rotate a bond if deleting it disconnects the graph (not in S-S ring)."""
    need(b in adj[a], 'Not a bonded torsion axis')
    seen = {b}
    stack = [b]
    while stack:
        v = stack.pop()
        for nxt in adj[v]:
            if {v, nxt} == {a, b}:
                continue
            if nxt not in seen:
                seen.add(nxt)
                stack.append(nxt)
    if a in seen:
        return None  # graph still connected: cycle/ring; NO torsion
    return np.asarray(sorted(seen), dtype=int)


def rotate(x, a, b, indices, angle):
    y = x.copy()
    origin = y[a].copy()
    axis = y[b] - origin
    axis /= np.linalg.norm(axis)
    v = y[indices] - origin
    theta = np.deg2rad(angle)
    y[indices] = origin + (v*np.cos(theta)
        + np.cross(axis, v)*np.sin(theta)
        + np.outer(v @ axis, axis)*(1-np.cos(theta)))
    return y


def starting_conformers(top, x, tries):
    atoms, adj = graph(top)
    residues = list(top.residues())
    n = len(residues)
    first_n = atom_index(residues[0], 'N')
    last_c = atom_index(residues[-1], 'C')
    last_oxt = atom_index(residues[-1], 'OXT')
    need(last_c not in adj[first_n], 'Explicit head-to-tail bond: HOLD')

    specs = []
    for k in range(max(0, n-4), n):
        if k > 0:
            specs.append((k, 'N', 'CA', 'C'))
        if k < n-1:
            specs.append((k, 'CA', 'C', 'C'))
    if n > 1:
        specs.extend([(0, 'CA', 'C', 'N'), (1, 'N', 'CA', 'N')])
    axes = []
    for k, na, nb, side in specs:
        a = atom_index(residues[k], na)
        b = atom_index(residues[k], nb)
        move = moving_side(adj, a, b) if side == 'C' else moving_side(adj, b, a)
        if move is None:
            continue
        # The selected terminal must actually move when this torsion rotates.
        target = last_c if side == 'C' else first_n
        if target not in set(move):
            continue
        axes.append((a, b, move, f'{k+1}:{na}-{nb}:{side}'))

    heavy = np.array([a.index for a in atoms if a.element.symbol != 'H'
                      and a.index not in {last_c,last_oxt}], dtype=int)
    def score(y, ops):
        nc = float(np.linalg.norm(y[first_n]-y[last_c])*10)
        direction = y[last_oxt]-y[last_c]
        direction /= max(1.e-12, np.linalg.norm(direction))
        proposed_nt = y[last_c]+0.133*direction
        clearance = float(np.linalg.norm(y[heavy]-proposed_nt, axis=1).min()*10)
        # Avoid unnecessary distortions of AF3, prioritize physical separation.
        return min(nc, 4.5) + min(clearance, 3.0) - 0.003*sum(abs(v) for _,v in ops)

    trials = [(score(x, []), [], x)]
    angles = (-120, -60, 60, 120, 180)
    for axis in axes:
        for angle in angles:
            a,b,move,label = axis
            y = rotate(x,a,b,move,angle)
            trials.append((score(y, [(label,angle)]), [(label,angle)], y))
    # Two-axis sweep when isolated rotations are insufficient.
    for axis1, axis2 in combinations(axes, 2):
        for a1, a2 in product((-120,-60,60,120), repeat=2):
            i,j,m,label1 = axis1
            y = rotate(x,i,j,m,a1)
            i,j,m,label2 = axis2
            y = rotate(y,i,j,m,a2)
            trials.append((score(y, [(label1,a1),(label2,a2)]),
                           [(label1,a1),(label2,a2)], y))
    trials.sort(key=lambda t: t[0], reverse=True)
    chosen = []
    seen = {()}
    # Try strongest legal torsions first; keep the original as a fallback.
    for _,ops,y in trials:
        sig = tuple(ops)
        if not sig or sig in seen:
            continue
        seen.add(sig)
        if all(float(np.linalg.norm(y-z)) > 0.025 for _,z in chosen):
            chosen.append((ops,y))
        if len(chosen) >= max(0, tries-1):
            break
    chosen.append(([],x.copy()))
    return chosen, len(axes)


def make_context(top, original):
    ff = ForceField('amber14-all.xml', 'implicit/gbn2.xml')
    system = ff.createSystem(top, nonbondedMethod=NoCutoff, constraints=None)
    residues = list(top.residues())
    first_n = atom_index(residues[0],'N')
    last_c = atom_index(residues[-1],'C')

    pull = CustomBondForce('0.5*k*max(0,r0-r)^2')
    pull.addPerBondParameter('r0')
    pull.addPerBondParameter('k')
    pull.addBond(first_n, last_c, [0.40, 3500.0])  # nm, kJ/mol/nm2
    system.addForce(pull)

    rest = CustomExternalForce('0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)')
    for field in ('x0','y0','z0','k'):
        rest.addPerParticleParameter(field)
    nres = len(residues)
    for atom in top.atoms():
        r = atom.residue.index
        if atom.name == 'CA':
            k = 200. if 2 <= r < nres-2 else 50.
        elif atom.name == 'SG':
            k = 100.
        else:
            continue
        rest.addParticle(atom.index, [*original[atom.index], k])
    system.addForce(rest)

    integrator = VerletIntegrator(0.001*unit.picoseconds)
    ctx = Context(system, integrator, Platform.getPlatformByName('CPU'),
                  {'Threads': '2'})
    return ctx, integrator


def apply_terminal(top, pos, ncap, ccap):
    if ncap == 'NONE' and ccap == 'AMD':
        return (*amidate_c_terminus(top, pos), {})
    if ncap in ('ACT','C14','C16'):
        n = {'ACT':2,'C14':14,'C16':16}[ncap]
        return (*modify_structure(top,pos,acyl_carbons=n,
                                  c_terminal_amd=(ccap=='AMD')), {})
    if ncap == 'FMOC' and ccap == 'AMD':
        t,p,notes = prep.add_fmoc(top,pos)
        return (*amidate_c_terminus(t,p), notes)
    raise ValueError(f'Unsupported cap {ncap}/{ccap}')


def save_candidate(folder, task, row, original_meta, top, pos, gqc, notes):
    pid = row['peptide_id'].upper()
    seq = row['sequence'].upper()
    ncap, ccap = original_meta['n_terminus'],original_meta['c_terminus']
    atoms = list(top.atoms())
    xyz = folder/'input.xyz'
    pdb = folder/'input.pdb'
    ss.write_xyz(xyz,top,pos.value_in_unit(unit.angstrom),
                 f'{pid} recovered, XTB_NOT_RELEASED')
    with pdb.open('w') as f:
        PDBFile.writeFile(top,pos,f,keepIds=True)
    record = {
        'atoms': [{'index':a.index,'name':a.name,'element':a.element.symbol,
                   'residue_index':a.residue.index,'residue_name':a.residue.name}
                  for a in atoms],
        'bonds': [{'atom1_index':a.index,'atom2_index':b.index,'order':bond.order}
                  for bond in top.bonds() for a,b in [tuple(bond)]]
    }
    tp = folder/'topology.json'
    tp.write_text(json.dumps(record, indent=2)+'\n')
    meta = {
        'peptide_id':pid, 'task_id':task, 'sequence':seq,
        'n_terminus':ncap,'c_terminus':ccap,
        'source_cif':str(row['canonical_ibu_cif']),
        'source_cif_sha256':original_meta['source_cif_sha256'],
        'raw_json_sha256':original_meta['raw_json_sha256'],
        'prescreen_manifest_sha256':digest(MANIFEST),
        'runner_sha256':digest(Path(__file__)),
        'disulfide_pairs_1based':original_meta['disulfide_pairs_1based'],
        'atom_count':len(atoms),
        'hydrogen_count':sum(a.element.symbol=='H' for a in atoms),
        'charge':original_meta['charge'], 'multiplicity':1,
        'input_xyz_sha256':digest(xyz), 'input_pdb_sha256':digest(pdb),
        'topology_sha256':digest(tp), 'geometry_qc':gqc,
        'notes':notes,
        'status':'PREPARATION_QC_PENDING_INDEPENDENT',
        'independent_chemistry_qc':'PENDING_SEPARATE_FINAL_REVIEW',
        'xtb_release':'NO'
    }
    (folder/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    (folder/'charge.txt').write_text(f"{meta['charge']}\n")
    (folder/'multiplicity.txt').write_text('1\n')
    (folder/'_PREP_COMPLETE').write_text(meta['status']+'\n')
    (folder/'input.sha256').write_text(
        f"{meta['input_xyz_sha256']}  input.xyz\n"
        f"{meta['input_pdb_sha256']}  input.pdb\n"
        f"{meta['topology_sha256']}  topology.json\n")


def write_new(path, obj):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('x') as f:
        json.dump(obj,f,indent=2)
        f.write('\n')


def task_run(task, row, qc_row, tries):
    pid = row['peptide_id'].upper()
    source = SRC/pid.lower()
    output = DEST/pid.lower()
    audit_path = AUDITS/f'{pid.lower()}.json'
    if output.exists():
        meta = json.loads((output/'metadata.json').read_text())
        need(meta['xtb_release'] == 'NO' and
             digest(output/'input.xyz') == meta['input_xyz_sha256'] and
             digest(output/'topology.json') == meta['topology_sha256'],
             'Existing recovery changed; do not overwrite')
        print(f'SKIP_VERIFIED {pid}',flush=True)
        return
    if audit_path.exists():
        previous = json.loads(audit_path.read_text())
        need(previous['peptide_id'] == pid and previous['task_id'] == task,
             'Existing audit identity mismatch')
        print(f"SKIP_VERIFIED_AUDIT {pid} {previous['status']}",flush=True)
        return
    old = json.loads((source/'metadata.json').read_text())
    need(old['status']=='PREPARATION_GEOMETRY_REVIEW', 'Source not in geometry review')
    need(old['xtb_release']=='NO', 'Source was xTB released')
    need(digest(source/'input.xyz')==old['input_xyz_sha256']==qc_row['xyz_sha256'],
         'Original XYZ provenance mismatch')
    need(digest(source/'topology.json')==old['topology_sha256']==qc_row['topology_sha256'],
         'Original topology provenance mismatch')
    need(digest(Path(row['canonical_ibu_cif']))==old['source_cif_sha256'],
         'AF3 source changed')
    raw = RAW/f'{pid}.json'
    need(digest(raw)==old['raw_json_sha256'], 'DBAASP chemistry source changed')
    seq = row['sequence'].upper()
    ss_pairs=ss.disulfide_pairs(json.loads(raw.read_text()),seq,
                               int(row['disulfide_bond_count']))
    fixer = PDBFixer(filename=str(row['canonical_ibu_cif']))
    ss.residues(fixer.topology,seq)
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    need(not fixer.nonstandardResidues,'Non-standard residues')
    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    ss.ensure_disulfides(fixer,seq,ss_pairs)
    fixer.addMissingHydrogens(7.4)
    ss.validate_hydrogens(fixer.topology,seq,ss_pairs)
    top = fixer.topology
    base = np.asarray(fixer.positions.value_in_unit(unit.nanometer),float)
    candidates, axes = starting_conformers(top,base,tries)
    old_pilot_audit = ROOT / 'artifacts/qm_full_msa/terminal150_recovery_v1' / f'{pid.lower()}.json'
    pilot_v1_hash = digest(old_pilot_audit) if old_pilot_audit.is_file() else None
    log = {'v1_pilot_audit_sha256':pilot_v1_hash,
           'peptide_id':pid,'task_id':task,'status':'RECOVERY_REVIEW',
           'original_xyz_sha256':qc_row['xyz_sha256'],
           'original_independent_qc_report_sha256':digest(REPORT),
           'original_source_af3_sha256':old['source_cif_sha256'],
           'original_min_heavy_A':old['geometry_qc']['min_nonbonded_heavy_A'],
           'available_acyclic_torsion_axes':axes,'attempts':[],
           'original_data_modified':False,'xtb_release':'NO'}
    try:
        ctx, integrator = make_context(top,base)
        try:
            DEST.mkdir(parents=True,exist_ok=True)
            for index,(rotations,initial) in enumerate(candidates,1):
                trial = {'number':index,'torsions':rotations}
                try:
                    ctx.setPositions(unit.Quantity(initial,unit.nanometer))
                    LocalEnergyMinimizer.minimize(ctx,tolerance=20.0,maxIterations=1500)
                    st = ctx.getState(getPositions=True,getEnergy=True)
                    minim = st.getPositions(asNumpy=True)
                    x = np.asarray(minim.value_in_unit(unit.nanometer),float)
                    need(np.isfinite(x).all(),'Minimization nonfinite')
                    ca = np.array([a.index for a in top.atoms() if a.name=='CA'])
                    rms = float(np.sqrt(np.mean(np.sum((x[ca]-base[ca])**2,axis=1)))*10)
                    max_ca = float(np.linalg.norm(x[ca]-base[ca],axis=1).max()*10)
                    trial['ca_rmsd_vs_af3_A'] = round(rms,4)
                    trial['max_ca_displacement_A'] = round(max_ca,4)
                    need(rms <= 3.0 and max_ca <= 6.0,
                         f'Excessive CA deformation: rms={rms:.2f}, max={max_ca:.2f} A')
                    # Terminal builders expect a Quantity of Vec3, not ndarray rows.
                    # Preserve the minimised coordinates without modifying them.
                    coords = unit.Quantity(
                        [Vec3(float(p[0]),float(p[1]),float(p[2])) for p in x],
                        unit.nanometer)
                    ss.check_terminal(top,coords.value_in_unit(unit.angstrom),seq)
                    t,p,extra = apply_terminal(top,coords,old['n_terminus'],old['c_terminus'])
                    need(ss.topology_ss_pairs(t,seq)==ss_pairs,'Disulfide topology lost')
                    ss.validate_hydrogens(t,seq,ss_pairs)
                    gqc = prep.graph_geometry_qc(t,p)
                    trial['min_heavy_A'] = gqc['min_nonbonded_heavy_A']
                    trial['severe_contacts'] = gqc['severe_heavy_contact_count']
                    need(trial['severe_contacts']==0,'Steric contacts remain')
                    with tempfile.TemporaryDirectory(dir=DEST,prefix=f'.{pid.lower()}_') as td:
                        tmp_root=Path(td)
                        folder=tmp_root/pid.lower()
                        folder.mkdir()
                        notes={'recovery_method':'DISULFIDE_AWARE_TORSION_RESTRAINED_OPENMM',
                               'original_preparation_sha256':old['input_xyz_sha256'],
                               'original_qc_report_sha256':digest(REPORT),
                               'try':index,'torsions':rotations,
                               'ca_rmsd_vs_af3_A':round(rms,4),**extra}
                        save_candidate(folder,task,row,old,t,p,gqc,notes)
                        # Reuse existing independent checker without modifying its source.
                        # This is a screening gate; final stand-alone QC still required.
                        previous_qc_prep = qc.PREP
                        try:
                            qc.PREP = tmp_root
                            result = qc.evaluate(task,row)
                        finally:
                            qc.PREP = previous_qc_prep
                        need(result['independent_qc_status']=='QC_PASS_NOT_XTB_RELEASED',
                             'Independent-code screening did not pass')
                        need(not output.exists(),'Output appeared concurrently')
                        os.rename(folder,output)
                    trial['status']='CANDIDATE_SCREEN_PASS_NOT_XTB_RELEASED'
                    log['attempts'].append(trial)
                    log['status']='CANDIDATE_SCREEN_PASS_NOT_XTB_RELEASED'
                    log['selected_attempt']=index
                    log['recovered_xyz_sha256']=digest(output/'input.xyz')
                    break
                except Exception as exc:
                    trial['status']='REVIEW'
                    trial['reason']=f'{type(exc).__name__}: {exc}'
                    log['attempts'].append(trial)
                    print(f'REVIEW {pid} try={index}: {trial["reason"]}',flush=True)
        finally:
            del ctx, integrator
    except Exception as exc:
        log['setup_error']=f'{type(exc).__name__}: {exc}'
    write_new(audit_path,log)
    print(f"{log['status']} task={task} id={pid} "
          f"tries={len(log['attempts'])} axes={axes}",flush=True)
    print('NO_XTB_EXECUTED; ORIGINAL_PREPARATIONS_UNCHANGED',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--plan',action='store_true')
    mode.add_argument('--array-list',action='store_true')
    mode.add_argument('--task-id',type=int)
    mode.add_argument('--collect',action='store_true')
    p.add_argument('--tries',type=int,default=4)
    args=p.parse_args()
    need(1<=args.tries<=10,'Allowed --tries: 1..10')
    selected=rows()
    if args.array_list:
        print(','.join(str(i) for i,_,_ in selected))
        return
    if args.plan:
        print('FULL_MSA_TERMINAL17_RECOVERY_PLAN')
        for i,r,q in selected:
            print(f"{i:3d} {r['peptide_id']:17s} minHeavy={q['min_nonbonded_heavy_A']}A")
        print('TOTAL=17; FROZEN_QC_VERIFIED; NO_XTB; NO_FILES_MODIFIED')
        return
    if args.collect:
        counts=Counter()
        for i,r,_ in selected:
            f=AUDITS/f"{r['peptide_id'].lower()}.json"
            if not f.is_file():
                status='NOT_RUN'
            else:
                status=json.loads(f.read_text())['status']
            counts[status]+=1
            print(f"{i:3d} {r['peptide_id']:17s} {status}")
        print('SUMMARY',dict(counts))
        print('NO_XTB_EXECUTED')
        return
    matches=[(i,r,q) for i,r,q in selected if i==args.task_id]
    need(len(matches)==1,'Task ID not in frozen 17-review cohort')
    task_run(*matches[0],tries=args.tries)


if __name__=='__main__':
    main()
