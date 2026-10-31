#!/usr/bin/env python3
"""Independent read-only QC: four 3R-hydroxy-fatty-acyl peptides."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from pdbfixer import PDBFixer
from openmm import unit
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Geometry import Point3D

ROOT = Path(__file__).resolve().parents[4]
COHORT = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
PREP = ROOT / "data/qm/msa_free/exotic_hydroxyacyl4_prepared_v1"

EXPECTED = {
    "dbaaspn_18514": ("LELL", "3-OH-11-Me-C13", 13, (11,)),
    "dbaaspn_5449": ("ELLVDLL", "3-OH-11-Me-C13", 13, (11,)),
    "dbaaspn_5507": ("EL", "3-OH-11-Me-C13", 13, (11,)),
    "dbaaspn_5514": ("ELLL", "3-OH-8,10-Me-C12", 12, (8, 10)),
}


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def distance(a, b):
    return float(np.linalg.norm(a - b))


def reference(seq, chain_length, branches):
    """Build an independent, explicit-ionization molecular graph."""
    rw = Chem.RWMol(Chem.MolFromSequence(seq))

    def find(residue, name):
        found = [
            a for a in rw.GetAtoms()
            if a.GetPDBResidueInfo()
            and a.GetPDBResidueInfo().GetResidueNumber() == residue
            and a.GetPDBResidueInfo().GetName().strip() == name
        ]
        need(len(found) == 1, f"Reference missing {residue}:{name}")
        return found[0]

    # N-terminal nitrogen is neutral after N-acylation.
    # The terminal carboxylate and Asp/Glu are deprotonated.
    find(len(seq), "OXT").SetFormalCharge(-1)

    for i, aa in enumerate(seq, 1):
        for symbol, name, charge in (
            ("K", "NZ", +1),
            ("R", "NH1", +1),
            ("D", "OD2", -1),
            ("E", "OE2", -1),
        ):
            if aa == symbol:
                find(i, name).SetFormalCharge(charge)

    first_n = find(1, "N").GetIdx()
    cap = {}

    def add(symbol, name):
        i = rw.AddAtom(Chem.Atom(symbol))
        cap[i] = name
        return i

    carbonyl_c = add("C", "AC")
    carbonyl_o = add("O", "AO")

    rw.AddBond(first_n, carbonyl_c, Chem.BondType.SINGLE)
    rw.AddBond(carbonyl_c, carbonyl_o, Chem.BondType.DOUBLE)

    previous = carbonyl_c
    backbone = {}

    for pos in range(2, chain_length + 1):
        i = add("C", f"FC{pos:02d}")
        rw.AddBond(previous, i, Chem.BondType.SINGLE)
        backbone[pos] = i
        previous = i

    hydroxyl = add("O", "FO3")
    rw.AddBond(backbone[3], hydroxyl, Chem.BondType.SINGLE)

    for pos in branches:
        methyl = add("C", f"FB{pos:02d}")
        rw.AddBond(backbone[pos], methyl, Chem.BondType.SINGLE)

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)

    center = mol.GetAtomWithIdx(backbone[3])
    center.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    if center.GetProp("_CIPCode") != "R":
        center.InvertChirality()
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    need(center.GetProp("_CIPCode") == "R", "Reference C3 not R")

    for pos in branches:
        branch = mol.GetAtomWithIdx(backbone[pos])
        need(
            branch.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED,
            f"Unresolved branch {pos} unexpectedly specified"
        )

    return mol, cap, backbone[3]


def read_saved(pid):
    folder = PREP / pid
    pdb = folder / f"{pid}_pH7.4.pdb"
    xyz_file = folder / f"{pid}_pH7.4.xyz"

    for path in (
        pdb, xyz_file, folder / "metadata.json",
        folder / "charge.txt", folder / "multiplicity.txt",
        folder / "_PREP_COMPLETE",
    ):
        need(path.is_file(), f"Missing {path}")

    meta = json.loads((folder / "metadata.json").read_text())
    need(sha(xyz_file) == meta["xyz_sha256"], "XYZ checksum mismatch")

    lines = xyz_file.read_text().splitlines()
    count = int(lines[0])
    rows = [line.split() for line in lines[2:] if line.strip()]
    need(len(rows) == count, "XYZ atom count mismatch")

    elements = [r[0].capitalize() for r in rows]
    xyz = np.asarray([list(map(float, r[1:4])) for r in rows])

    need(np.isfinite(xyz).all(), "Nonfinite XYZ")

    pdb_atoms = []
    residue_ids = {}

    for line in pdb.read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue

        residue = (line[21], line[22:26], line[26])
        if residue not in residue_ids:
            residue_ids[residue] = len(residue_ids)

        pdb_atoms.append((
            residue_ids[residue],
            line[12:16].strip(),
            line[76:78].strip().capitalize(),
            np.array([
                float(line[k:k+8]) for k in (30, 38, 46)
            ]),
        ))

    need(len(pdb_atoms) == count, "PDB/XYZ atom count mismatch")
    need(
        [a[2] for a in pdb_atoms] == elements,
        "PDB/XYZ element ordering mismatch"
    )

    delta = max(
        distance(a[3], xyz[i])
        for i, a in enumerate(pdb_atoms)
    )
    need(delta < 0.015, f"PDB/XYZ displacement {delta:.4f} A")

    indices = {}

    for i, (res, name, _, _) in enumerate(pdb_atoms):
        key = (res, name)
        need(key not in indices, f"Duplicate PDB atom {key}")
        indices[key] = i

    return meta, elements, xyz, indices, len(residue_ids)


def check(row):
    pid = row["peptide_id"]
    seq, code, chain_length, branches = EXPECTED[pid]
    last = len(seq) - 1
    folder = PREP / pid

    need(
        (
            row["sequence"], row["n_terminus"],
            row["c_terminus"]
        ) == (seq, code, "NONE"),
        "Manifest mismatch"
    )

    meta, elements, xyz, indices, n_res = read_saved(pid)
    need(n_res == len(seq), "Residue count mismatch")

    cif = Path(row["af3_model_cif"])
    raw = ROOT / "data/raw/dbaasp/peptides" / f"{pid.upper()}.json"

    need(sha(cif) == meta["source_cif_sha256"], "AF3 source changed")
    need(sha(raw) == meta["source_raw_sha256"], "DBAASP source changed")

    original = json.loads(raw.read_text())
    need(original["nTerminus"]["name"] == code, "Wrong original N-cap")
    need(not original.get("cTerminus"), "Unexpected C-terminal cap")

    for field in (
        "intrachainBonds", "interchainBonds", "coordinationBonds"
    ):
        need(not original.get(field), f"Unexpected {field}")

    need(
        (
            meta["peptide_id"], meta["sequence"],
            meta["n_terminus"], meta["c_terminus"]
        ) == (pid, seq, code, "NONE"),
        "Metadata identity mismatch"
    )
    need(meta["fatty_acid_formula"] == "C14H28O3", "Acid formula mismatch")
    need(meta["fatty_acid_C3_stereochemistry"] == "R", "C3 metadata mismatch")
    need(
        meta["distal_branch_stereochemistry"] == "unspecified",
        "Branch stereo not documented as unresolved"
    )
    need(
        meta["peptide_stereochemistry"] == "All-L AF3/GNN modeling convention",
        "Peptide stereo modeling policy mismatch"
    )
    need(
        meta["acid_main_chain_carbons"] == chain_length
        and tuple(meta["acid_methyl_branch_positions"]) == branches,
        "Branch-position mismatch"
    )

    if pid == "dbaaspn_5449":
        need(
            "all-L" in meta["gageostatin_A_stereo_caveat"],
            "Gageostatin All-L literature caveat missing"
        )

    ref, cap_names, c3_idx = reference(
        seq, chain_length, branches
    )

    # Reference heavy atoms -> saved PDB/XYZ atoms.
    mapping = {}

    for atom in ref.GetAtoms():
        i = atom.GetIdx()
        if i in cap_names:
            key = (0, cap_names[i])
        else:
            info = atom.GetPDBResidueInfo()
            need(info is not None, f"Reference atom {i} not identified")

            key = (
                info.GetResidueNumber() - 1,
                info.GetName().strip()
            )

        need(key in indices, f"Missing atom {key}")
        j = indices[key]
        need(
            elements[j] == atom.GetSymbol(),
            f"Incorrect element at {key}"
        )
        mapping[i] = j

    all_heavy = {
        i for i, e in enumerate(elements) if e != "H"
    }
    need(
        set(mapping.values()) == all_heavy,
        "Heavy-atom inventory mismatch"
    )

    reference_h = Chem.AddHs(ref)
    expected_formula = Counter(
        a.GetSymbol() for a in reference_h.GetAtoms()
    )
    actual_formula = Counter(elements)

    need(
        actual_formula == expected_formula,
        f"Formula mismatch {actual_formula} != {expected_formula}"
    )

    q = (
        seq.count("K") + seq.count("R")
        - seq.count("D") - seq.count("E") - 1
    )

    need(Chem.GetFormalCharge(ref) == q, "Reference charge mismatch")
    need(
        int((folder / "charge.txt").read_text()) == q
        and meta["charge"] == q,
        "Saved charge mismatch"
    )
    need(
        int((folder / "multiplicity.txt").read_text()) == 1
        and meta["multiplicity"] == 1,
        "Multiplicity mismatch"
    )
    need(
        (
            sum(a.GetAtomicNum() for a in reference_h.GetAtoms()) - q
        ) % 2 == 0,
        "Electron parity mismatch"
    )

    # Independent heavy-atom bond geometry.
    for bond in ref.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        length = distance(xyz[mapping[a]], xyz[mapping[b]])
        need(
            1.10 <= length <= 2.05,
            f"Heavy bond {a}-{b} invalid: {length:.3f} A"
        )

    first_n = indices[(0, "N")]
    ac = indices[(0, "AC")]
    ao = indices[(0, "AO")]
    c3 = indices[(0, "FC03")]
    oh = indices[(0, "FO3")]

    nc = distance(xyz[first_n], xyz[ac])
    co = distance(xyz[ac], xyz[ao])
    c3oh = distance(xyz[c3], xyz[oh])

    need(1.25 <= nc <= 1.50, f"N-acyl C-N={nc:.3f} A")
    need(1.17 <= co <= 1.34, f"Cap C=O={co:.3f} A")
    need(1.30 <= c3oh <= 1.55, f"C3-OH={c3oh:.3f} A")

    u = xyz[first_n] - xyz[ac]
    v = xyz[ao] - xyz[ac]
    angle = float(np.degrees(np.arccos(np.clip(
        np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)),
        -1.0, 1.0
    ))))
    need(110 <= angle <= 135, f"Amide angle={angle:.2f}")

    # Independently derive absolute stereochemistry from XYZ.
    stereo = Chem.Mol(ref)
    conf = Chem.Conformer(stereo.GetNumAtoms())

    for i, j in mapping.items():
        conf.SetAtomPosition(
            i, Point3D(*map(float, xyz[j]))
        )
    stereo.AddConformer(conf)

    expected_cip = {
        a.GetIdx(): a.GetProp("_CIPCode")
        for a in ref.GetAtoms()
        if a.HasProp("_CIPCode")
    }
    need(expected_cip.get(c3_idx) == "R", "Reference C3 not R")

    for atom in stereo.GetAtoms():
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)

    Chem.AssignAtomChiralTagsFromStructure(
        stereo, replaceExistingTags=True
    )
    Chem.AssignStereochemistry(
        stereo, cleanIt=True, force=True
    )

    for i, expected in expected_cip.items():
        atom = stereo.GetAtomWithIdx(i)
        observed = (
            atom.GetProp("_CIPCode")
            if atom.HasProp("_CIPCode") else "UNASSIGNED"
        )
        need(
            observed == expected,
            f"Stereochemistry atom {i}: {observed} != {expected}"
        )

    # Cap inventory and covalent topology.
    recorded_names = {
        int(i): name
        for i, name in meta["fragment_atom_names"].items()
    }

    heavy_cap_names = set(cap_names.values())
    recorded_set = set(recorded_names.values())

    need(
        len(heavy_cap_names) == 16,
        "Expected 14 cap carbons and two oxygens"
    )
    need(
        heavy_cap_names.issubset(recorded_set),
        "Cap heavy-atom names incomplete"
    )
    need(
        sum(name.startswith("FH") for name in recorded_set) == 27,
        "Expected 27 fatty-acyl hydrogens"
    )
    need(len(recorded_set) == 43, "Expected 43 cap atoms")
    need(
        all((0, name) in indices for name in recorded_set),
        "Cap atoms missing from PDB"
    )

    recorded_bonds = meta["fragment_bonds"]

    expected_heavy_bonds = {
        (
            tuple(sorted((
                cap_names[b.GetBeginAtomIdx()],
                cap_names[b.GetEndAtomIdx()]
            ))),
            str(b.GetBondType())
        )
        for b in ref.GetBonds()
        if b.GetBeginAtomIdx() in cap_names
        and b.GetEndAtomIdx() in cap_names
    }

    observed_heavy_bonds = {
        (
            tuple(sorted((b["atom1"], b["atom2"]))),
            b["bond_type"]
        )
        for b in recorded_bonds
        if b["atom1"] in heavy_cap_names
        and b["atom2"] in heavy_cap_names
    }

    need(
        expected_heavy_bonds == observed_heavy_bonds,
        "Cap heavy-atom connectivity mismatch"
    )

    # Expected attached H count for every cap heavy atom.
    attached_expected = {}
    for i, name in cap_names.items():
        attached_expected[name] = sum(
            neighbor.GetSymbol() == "H"
            for neighbor in reference_h.GetAtomWithIdx(i).GetNeighbors()
        )

    attached_observed = Counter()
    seen_h = []

    for bond in recorded_bonds:
        a, b = bond["atom1"], bond["atom2"]
        if not (a.startswith("FH") or b.startswith("FH")):
            continue

        need(bond["bond_type"] == "SINGLE", "Hydrogen bond not single")

        if a.startswith("FH"):
            hydrogen, heavy_atom = a, b
        else:
            hydrogen, heavy_atom = b, a

        need(
            hydrogen in recorded_set
            and heavy_atom in heavy_cap_names,
            "Invalid cap hydrogen attachment"
        )

        length = distance(
            xyz[indices[(0, hydrogen)]],
            xyz[indices[(0, heavy_atom)]]
        )
        need(
            0.70 <= length <= 1.30,
            f"Cap H bond {hydrogen}-{heavy_atom}: {length:.3f} A"
        )

        attached_observed[heavy_atom] += 1
        seen_h.append(hydrogen)

    need(
        len(seen_h) == 27 and len(set(seen_h)) == 27,
        "Missing/duplicate cap H bonds"
    )

    for name, count in attached_expected.items():
        need(
            attached_observed[name] == count,
            f"Hydrogen count wrong on {name}: "
            f"{attached_observed[name]} != {count}"
        )

    # Verify original AF3 heavy coordinates were preserved.
    af3 = PDBFixer(filename=str(cif))
    source_xyz = np.array([
        [p.x, p.y, p.z]
        for p in af3.positions.value_in_unit(unit.angstrom)
    ])

    deviations = []
    for atom in af3.topology.atoms():
        if atom.element.symbol == "H":
            continue

        key = (atom.residue.index, atom.name)
        need(key in indices, f"Missing AF3 atom {key}")
        deviations.append(distance(
            source_xyz[atom.index], xyz[indices[key]]
        ))

    max_dev = max(deviations)
    need(
        max_dev < 0.015,
        f"AF3 heavy-atom displacement {max_dev:.4f} A"
    )

    need(
        meta["af3_heavy_coordinates_preserved"] is True,
        "AF3 preservation metadata mismatch"
    )

    ca = indices[(0, "CA")]
    nca = distance(xyz[first_n], xyz[ca])
    need(
        abs(nca - meta["source_N_CA_A"]) < 0.02,
        "Original N-CA geometry metadata mismatch"
    )

    # Independent steric clearance.
    cap_heavy_indices = [
        indices[(0, name)]
        for name in heavy_cap_names
    ]
    peptide_heavy_indices = [
        i for i in all_heavy if i not in cap_heavy_indices
        and i != first_n
    ]

    clearance = min(
        distance(xyz[i], xyz[j])
        for i in cap_heavy_indices
        for j in peptide_heavy_indices
    )

    need(
        clearance >= 1.65,
        f"Cap-peptide steric clash {clearance:.3f} A"
    )
    need(
        abs(
            clearance - meta["min_cap_peptide_heavy_distance_A"]
        ) < 0.02,
        "Cap clearance metadata mismatch"
    )

    return (
        f"PASS {pid} q={q:+d} atoms={len(xyz)} "
        f"acid_C14=PASS C3=R "
        f"stereo={len(expected_cip)}_PASS "
        f"C-N={nc:.3f}A "
        f"N-CA={nca:.3f}A "
        f"clearance={clearance:.2f}A "
        f"formula={rdMolDescriptors.CalcMolFormula(ref)}"
    )


def main():
    with COHORT.open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))

    need(len(rows) == 41, "Cohort size mismatch")

    selected = {
        r["peptide_id"]: r
        for r in rows
        if r["peptide_id"] in EXPECTED
    }

    need(
        set(selected) == set(EXPECTED),
        "Hydroxy-acyl group mismatch"
    )

    passed = 0

    for pid, row in sorted(selected.items()):
        try:
            print(check(row), flush=True)
            passed += 1
        except Exception as exc:
            print(
                f"FAIL {pid}: {type(exc).__name__}: {exc}",
                flush=True
            )

    print(
        f"\nHYDROXYACYL4_INDEPENDENT_INPUT_QC: {passed}/4 PASS"
    )
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")

    if passed != 4:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
