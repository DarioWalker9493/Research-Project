#!/usr/bin/env python3
"""Manifest-driven preparation of Full-MSA terminal-modified disulfide peptides.

One 150-task cohort; PEG 5000 documented HOLD, no artificial structure.
Reuses audited Full-MSA S-S and existing MSA-free terminal builders.
Preparation only, no xTB; independent chemistry QC is still mandatory.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
from pdbfixer import PDBFixer
from openmm import unit, Vec3
from openmm.app import PDBFile, Topology, element
from rdkit import Chem
from rdkit.Chem import AllChem

import prepare_full_msa_unmodified_v1 as ss
from prepare_one_terminal_amd import amidate_c_terminus
from prepare_one_terminal_n_acyl import modify_structure

ROOT = Path(__file__).resolve().parents[4]
MANIFEST = ROOT / "src/qm/xTB_DFT_production/manifests/full_msa_qm_prescreen_v1.csv"
RAW = ROOT / "data/raw/dbaasp/peptides"
OUT = ROOT / "data/qm/full_msa/terminal_modified_prepared_v1"
PATTERNS = {
    ("NONE", "AMD"): 130,
    ("ACT", "AMD"): 9,
    ("C16", "AMD"): 6,
    ("FMOC", "AMD"): 2,
    ("PEG 5000", "AMD"): 1,
    ("ACT", "NONE"): 1,
    ("C14", "NONE"): 1,
}


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def mod_name(value):
    if isinstance(value, dict):
        value = value.get("name")
    return str(value or "NONE").strip().upper()


def rows_and_raw():
    token = MANIFEST.with_suffix(".sha256").read_text().split()
    need(len(token) == 2 and token[0] == sha(MANIFEST) and token[1] == MANIFEST.name,
         "Frozen prescreen SHA256 mismatch")
    with MANIFEST.open(newline="", encoding="utf-8-sig") as f:
        rows = [r for r in csv.DictReader(f)
                if r["prescreen_status"] == "PREP_TERMINAL_MODIFIED"]
    need(len(rows) == 150, "Expected 150 terminal-modified peptides")
    need(len({r["peptide_id"].upper() for r in rows}) == 150, "Duplicate peptide")
    patterns = Counter()
    for row in rows:
        pid = row["peptide_id"].upper()
        raw = json.loads((RAW / f"{pid}.json").read_text())
        need(raw["sequence"].upper() == row["sequence"].upper(), f"{pid}: sequence mismatch")
        pat = (mod_name(raw.get("nTerminus")), mod_name(raw.get("cTerminus")))
        need(pat in PATTERNS, f"Unsupported chemistry for {pid}: {pat}")
        patterns[pat] += 1
        row["terminal_pattern"] = pat
    need(dict(patterns) == PATTERNS, f"Cohort pattern mismatch: {patterns}")
    return rows


def align_vector(a, b):
    """Proper rotation that maps unit direction a to b."""
    a = a / np.linalg.norm(a)
    b = b / np.linalg.norm(b)
    cross = np.cross(a, b)
    d = float(np.dot(a, b))
    if d > 1.0 - 1e-10:
        return np.eye(3)
    if d < -1.0 + 1e-10:
        pivot = np.array([1., 0., 0.])
        if abs(a[0]) > .9:
            pivot = np.array([0., 1., 0.])
        axis = np.cross(a, pivot)
        axis /= np.linalg.norm(axis)
        return 2 * np.outer(axis, axis) - np.eye(3)
    k = np.array([[0, -cross[2], cross[1]],
                  [cross[2], 0, -cross[0]],
                  [-cross[1], cross[0], 0]])
    return np.eye(3) + k + k @ k * (1 / (1 + d))


def rotate_axis(points, axis, angle):
    """Rodrigues rotation of row vectors around unit axis."""
    u = axis / np.linalg.norm(axis)
    theta = math.radians(angle)
    c, s = math.cos(theta), math.sin(theta)
    return points*c + np.cross(u, points)*s + np.outer(points @ u, u)*(1-c)


def add_fmoc(topology, positions):
    """Build exact Fmoc carbamate with RDKit; scan cap orientation, no peptide relaxation.

    Template CNC(=O)OCH2-fluorene: methyl carbon is proxy for peptide CA;
    template N is proxy for peptide N. Proxy methyl and original terminal
    N-hydrogens are removed. Both disulfides and backbone atoms are untouched.
    """
    mol = Chem.AddHs(Chem.MolFromSmiles("CNC(=O)OCC1c2ccccc2-c2ccccc21"))
    need(mol is not None, "Invalid Fmoc chemistry template")
    opts = AllChem.ETKDGv3()
    opts.randomSeed = 20261123
    need(AllChem.EmbedMolecule(mol, opts) == 0, "Fmoc conformer embedding failed")
    need(AllChem.MMFFOptimizeMolecule(mol, maxIters=1000) == 0,
         "Fmoc reference geometry did not converge")

    residues = list(topology.residues())
    first = residues[0]
    atoms_by_name = {a.name: a for a in first.atoms()}
    n, ca = atoms_by_name["N"], atoms_by_name["CA"]
    old_atoms = list(topology.atoms())
    old_nm = np.asarray(positions.value_in_unit(unit.nanometer))
    old_a = old_nm * 10
    old_n = old_a[n.index]
    old_ca = old_a[ca.index]
    adj = {a.index: set() for a in old_atoms}
    for a,b in topology.bonds():
        adj[a.index].add(b.index)
        adj[b.index].add(a.index)
    remove = {i for i in adj[n.index] if old_atoms[i].element == element.hydrogen}
    n_heavy = [i for i in adj[n.index] if old_atoms[i].element != element.hydrogen]
    need(len(n_heavy) in (1, 2), "Unexpected N heavy-atom connectivity")
    want_nh = 2 - len(n_heavy)  # non-Pro 1, Pro 0

    rdcoords = np.asarray(mol.GetConformer().GetPositions(), dtype=float)
    template_ca, template_n = 0, 1
    exclude = {template_ca, template_n}
    # Remove proxy methyl hydrogens and the optional N-H for proline.
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "H":
            continue
        parent = atom.GetNeighbors()[0].GetIdx()
        if parent == template_ca or (parent == template_n and want_nh == 0):
            exclude.add(atom.GetIdx())

    rotation = align_vector(rdcoords[1] - rdcoords[0], old_n - old_ca)
    placed = (rdcoords - rdcoords[1]) @ rotation.T
    target_axis = old_n - old_ca
    mask_new_heavy = np.array([a.GetAtomicNum() > 1 and a.GetIdx() not in exclude
                               for a in mol.GetAtoms()])
    # Exclude direct bonded anchor atoms N, CA from clearance ranking.
    old_heavy = np.array([old_a[a.index] for a in old_atoms
                          if a.element.symbol != "H" and a not in (n, ca)])
    need(len(old_heavy) > 0, "No peptide heavy atoms for orientation screen")
    choices = []
    for angle in range(0, 360, 10):
        candidates = rotate_axis(placed, target_axis, angle) + old_n
        cap = candidates[mask_new_heavy]
        distances = np.linalg.norm(cap[:,None,:]-old_heavy[None,:,:], axis=2)
        choices.append((float(distances.min()), -angle, candidates))
    clearance, neg_angle, chosen = max(choices, key=lambda x: (x[0], x[1]))

    new_top = Topology()
    new_positions = []
    old_map = {}
    f_map = {}
    counter = 0

    for old_chain in topology.chains():
        ch = new_top.addChain(old_chain.id)
        for old_res in old_chain.residues():
            res = new_top.addResidue(old_res.name, ch, id=old_res.id,
                                     insertionCode=old_res.insertionCode)
            for atom in old_res.atoms():
                if atom.index in remove:
                    continue
                newatom = new_top.addAtom(atom.name, atom.element, res)
                old_map[atom] = newatom
                new_positions.append(Vec3(*old_nm[atom.index]))
                if atom == n:
                    f_map[template_n] = newatom
                    for i, src_atom in enumerate(mol.GetAtoms()):
                        if i in exclude:
                            continue
                        counter += 1
                        symbol = src_atom.GetSymbol()
                        a = new_top.addAtom(f"F{counter:02d}", {"C": element.carbon, "H": element.hydrogen, "N": element.nitrogen, "O": element.oxygen}[symbol], res)
                        f_map[i] = a
                        new_positions.append(Vec3(*(chosen[i]/10)))
    f_map[template_ca] = old_map[ca]

    for a,b in topology.bonds():
        if a in old_map and b in old_map:
            new_top.addBond(old_map[a], old_map[b])
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i == template_ca and j == template_n or j == template_ca and i == template_n:
            continue
        if i in f_map and j in f_map:
            new_top.addBond(f_map[i], f_map[j], order=(2 if bond.GetBondTypeAsDouble()==2 else 1))

    return (new_top, unit.Quantity(new_positions, unit.nanometer),
            {"fmoc_rotational_screen_degrees": -neg_angle,
             "fmoc_initial_heavy_clearance_A": round(clearance, 4),
             "fmoc_template_smiles": Chem.MolToSmiles(Chem.RemoveHs(mol))})


def graph_geometry_qc(topology, positions):
    atoms = list(topology.atoms())
    xyz = np.asarray(positions.value_in_unit(unit.angstrom), dtype=float)
    heavy = [a.index for a in atoms if a.element.symbol != "H"]
    adj = {a.index: set() for a in atoms}
    for a,b in topology.bonds():
        adj[a.index].add(b.index)
        adj[b.index].add(a.index)
    minimum = float("inf")
    contacts = []
    for k, i in enumerate(heavy):
        near = adj[i] | {i}
        for j in adj[i]:
            near.update(adj[j])
        for j in heavy[k+1:]:
            if j in near:
                continue
            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            minimum = min(minimum, d)
            if d < 1.65:
                contacts.append([i, j, round(d, 4)])
    return {"min_nonbonded_heavy_A": round(minimum, 4),
            "severe_heavy_contact_count": len(contacts),
            "severe_heavy_contacts_first20": contacts[:20]}


def run_task(task_id, row):
    pid = row["peptide_id"].upper()
    seq = row["sequence"].upper()
    ncap, ccap = row["terminal_pattern"]
    cif = Path(row["canonical_ibu_cif"])
    rawpath = RAW / f"{pid}.json"
    source_sha = sha(cif)
    raw_sha = sha(rawpath)
    dest = OUT / pid.lower()

    if dest.exists():
        meta = json.loads((dest / "metadata.json").read_text())
        need(meta["source_cif_sha256"] == source_sha and
             meta["raw_json_sha256"] == raw_sha and
             meta["runner_sha256"] == sha(Path(__file__)),
             f"Existing provenance mismatch: {pid}")
        if ncap == "PEG 5000":
            need(meta["status"] == "CHEMISTRY_HOLD" and
                 not (dest / "input.xyz").exists(),
                 f"Unexpected PEG HOLD files: {pid}")
            print(f"SKIP_VERIFIED_HOLD task={task_id} id={pid}", flush=True)
            return
        need((dest / "input.xyz").is_file() and
             sha(dest / "input.xyz") == meta["input_xyz_sha256"] and
             (dest / "input.pdb").is_file() and
             sha(dest / "input.pdb") == meta["input_pdb_sha256"] and
             (dest / "topology.json").is_file() and
             sha(dest / "topology.json") == meta["topology_sha256"],
             f"Existing result changed: {pid}")
        print(f"SKIP_VERIFIED task={task_id} id={pid}", flush=True)
        return

    OUT.mkdir(parents=True, exist_ok=True)
    if ncap == "PEG 5000":
        # A named average-MW polymer is not a unique chemical graph.
        with tempfile.TemporaryDirectory(dir=OUT, prefix=".peg_hold_") as tmp:
            t = Path(tmp)
            (t / "metadata.json").write_text(json.dumps({
                "peptide_id": pid, "task_id": task_id,
                "status": "CHEMISTRY_HOLD", "reason": "PEG_5000_POLYDISPERSE_UNDEFINED_ATOMISTIC_STRUCTURE",
                "n_terminus": ncap, "c_terminus": ccap,
                "source_cif_sha256": source_sha, "raw_json_sha256": raw_sha,
                "runner_sha256": sha(Path(__file__))}, indent=2)+"\n")
            os.rename(t, dest)
        print(f"CHEMISTRY_HOLD task={task_id} id={pid} PEG_5000", flush=True)
        return

    raw = json.loads(rawpath.read_text())
    ss_pairs = ss.disulfide_pairs(raw, seq, int(row["disulfide_bond_count"]))
    fixer = PDBFixer(filename=str(cif))
    ss.residues(fixer.topology, seq)
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    need(not fixer.nonstandardResidues, f"Nonstandard residues: {pid}")
    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    ss.residues(fixer.topology, seq)
    ss.ensure_disulfides(fixer, seq, ss_pairs)  # BEFORE adding hydrogens
    fixer.addMissingHydrogens(7.4)
    ss.validate_hydrogens(fixer.topology, seq, ss_pairs)
    old_n = len(list(fixer.topology.atoms()))
    # Task 62: preserve the original C-OXT geometry deviation.
    # No automatic geometry correction or global tolerance change.
    need(task_id == 62, "v2 is restricted to task 62")

    last = {
        a.name: a
        for a in ss.residues(fixer.topology, seq)[-1].atoms()
    }
    need({"C", "O", "OXT"} <= set(last), "Terminal atoms missing")

    coords = ss.positions_angstrom(fixer)
    d_coxt = ss.sg_distance(coords, last["C"], last["OXT"])
    d_ooxt = ss.sg_distance(coords, last["O"], last["OXT"])

    need(
        1.125 <= d_coxt < 1.150,
        f"Unexpected task 62 C-OXT distance: {d_coxt:.3f} A"
    )
    need(
        1.8 <= d_ooxt <= 2.8,
        f"Unexpected task 62 O-OXT distance: {d_ooxt:.3f} A"
    )

    notes = {
        "source_terminal_geometry_review": {
            "reason": "ORIGINAL_V1_C_OXT_BELOW_1_150_A",
            "c_oxt_distance_A": round(d_coxt, 4),
            "o_oxt_distance_A": round(d_ooxt, 4),
            "original_v1_minimum_A": 1.150,
            "exception_applies_only_to_task_id": 62,
            "source_geometry_modified": False,
            "independent_chemistry_qc_required": True,
        }
    }
    if ncap == "NONE":
        need(ccap == "AMD", "Unsupported terminal pattern")
        top, pos = amidate_c_terminus(fixer.topology, fixer.positions)
        expected_delta = 2
    elif ncap in ("ACT", "C14", "C16"):
        carbon_count = {"ACT": 2, "C14": 14, "C16": 16}[ncap]
        top, pos = modify_structure(fixer.topology, fixer.positions,
                                    acyl_carbons=carbon_count,
                                    c_terminal_amd=ccap == "AMD")
        expected_delta = 3*carbon_count - 2 + (2 if ccap == "AMD" else 0)
    elif ncap == "FMOC":
        fm_top, fm_pos, fmoc_notes = add_fmoc(fixer.topology, fixer.positions)
        notes.update(fmoc_notes)
        top, pos = amidate_c_terminus(fm_top, fm_pos)
        expected_delta = None
    else:
        raise ValueError(f"Unsupported chemistry: {ncap} {ccap}")

    final_atoms = list(top.atoms())
    need(expected_delta is None or len(final_atoms) == old_n + expected_delta,
         "Unexpected terminal-modification atom count")
    need(len(final_atoms) == len(pos), "Topology/XYZ atom count mismatch")
    ss.residues(top, seq)
    ss.validate_hydrogens(top, seq, ss_pairs)
    need(ss.topology_ss_pairs(top, seq) == ss_pairs, "S-S topology changed")
    gqc = graph_geometry_qc(top, pos)
    status = ("PREPARATION_GEOMETRY_REVIEW" if
              (gqc["severe_heavy_contact_count"] or
               notes.get("source_terminal_geometry_review"))
              else "PREPARATION_QC_PENDING_INDEPENDENT")
    charge = ss.nominal_charge(seq) + (ccap == "AMD") - (ncap != "NONE")

    with tempfile.TemporaryDirectory(dir=OUT, prefix=f".{pid.lower()}_") as tmp:
        t = Path(tmp)
        xyz = t / "input.xyz"
        pdb = t / "input.pdb"
        ss.write_xyz(xyz, top, pos.value_in_unit(unit.angstrom),
                     f"{pid} charge={charge:+d} mult=1 N={ncap} C={ccap}")
        with pdb.open("w") as f:
            PDBFile.writeFile(top, pos, f, keepIds=True)
        topology_record = {
            "atoms": [{
                "index": a.index,
                "name": a.name,
                "element": a.element.symbol,
                "residue_index": a.residue.index,
                "residue_name": a.residue.name,
            } for a in final_atoms],
            "bonds": [{
                "atom1_index": a.index,
                "atom2_index": b.index,
                "order": bond.order,
            } for bond in top.bonds() for a, b in [tuple(bond)]],
        }
        topology_path = t / "topology.json"
        topology_path.write_text(json.dumps(topology_record, indent=2) + "\n")
        metadata = {
            "peptide_id": pid, "task_id": task_id,
            "sequence": seq, "n_terminus": ncap, "c_terminus": ccap,
            "source_cif": str(cif), "source_cif_sha256": source_sha,
            "raw_json_sha256": raw_sha,
            "prescreen_manifest_sha256": sha(MANIFEST),
            "runner_sha256": sha(Path(__file__)),
            "disulfide_pairs_1based": sorted(ss_pairs),
            "atom_count": len(final_atoms),
            "hydrogen_count": sum(a.element.symbol == "H" for a in final_atoms),
            "charge": charge, "multiplicity": 1,
            "input_xyz_sha256": sha(xyz), "input_pdb_sha256": sha(pdb),
            "topology_sha256": sha(topology_path),
            "geometry_qc": gqc, "notes": notes,
            "status": status, "independent_chemistry_qc": "PENDING",
            "xtb_release": "NO",
        }
        (t / "metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")
        (t / "input.sha256").write_text(
            f'{metadata["input_xyz_sha256"]}  input.xyz\n'
            f'{metadata["input_pdb_sha256"]}  input.pdb\n'
            f'{metadata["topology_sha256"]}  topology.json\n')
        (t / "_PREP_COMPLETE").write_text(status + "\n")
        os.rename(t, dest)

    print(f"{status} task={task_id} id={pid} N={ncap} C={ccap} "
          f"atoms={len(final_atoms)} charge={charge:+d} "
          f"SS={len(ss_pairs)} minHeavy={gqc['min_nonbonded_heavy_A']:.3f}", flush=True)


def main():
    p = argparse.ArgumentParser()
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--plan", action="store_true")
    g.add_argument("--task-id", type=int)
    args = p.parse_args()
    rows = rows_and_raw()
    if args.plan:
        print("FULL_MSA_TERMINAL150_INVENTORY_VERIFIED")
        for pattern, count in PATTERNS.items():
            print(f"  N={pattern[0]:8s} C={pattern[1]:5s}: {count}")
        pilots = []
        for pattern in PATTERNS:
            candidates = [(i, r) for i, r in enumerate(rows)
                          if r["terminal_pattern"] == pattern]
            idx, selected = min(candidates, key=lambda x: (len(x[1]["sequence"]), x[1]["peptide_id"]))
            pilots.append(idx)
            print(f"PILOT {idx:3d} {selected['peptide_id']:16s} {pattern[0]}/{pattern[1]}")
        print("PILOT_ARRAY_IDS=" + ",".join(map(str, sorted(pilots))))
        print("NO_FILES_MODIFIED; NO_XTB_EXECUTED")
        return
    need(args.task_id == 62, "v2 permits only --task-id 62")
    run_task(args.task_id, rows[args.task_id])
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
