#!/usr/bin/env python3
"""Independent read-only input QC of N-C10 / C-spermine peptide."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Geometry import Point3D
from pdbfixer import PDBFixer
from openmm import unit

ROOT = Path(__file__).resolve().parents[4]
PID = "dbaasps_22082"
SEQ = "PRPRPPR"
LAST = len(SEQ) - 1

COHORT = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
FOLDER = (
    ROOT / "data/qm/msa_free/"
    "exotic_c10_spr1_prepared_v1" / PID
)

DEC_PROXY = "NC(=O)CCCCCCCCC"
SPR_PROXY = "CC(=O)NCCC[NH2+]CCCC[NH2+]CCC[NH3+]"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def distance(a, b):
    return float(np.linalg.norm(a - b))


def reference():
    """Build full charged molecular graph without using preparation code."""
    rw = Chem.RWMol(Chem.MolFromSequence(SEQ))

    def find(residue, name):
        matches = [
            a for a in rw.GetAtoms()
            if a.GetPDBResidueInfo()
            and a.GetPDBResidueInfo().GetResidueNumber() == residue
            and a.GetPDBResidueInfo().GetName().strip() == name
        ]
        require(
            len(matches) == 1,
            f"Reference atom missing: {residue}:{name}"
        )
        return matches[0]

    # All three arginine guanidinium groups protonated.
    for residue, aa in enumerate(SEQ, 1):
        if aa == "R":
            find(residue, "NH1").SetFormalCharge(+1)

    rw.RemoveAtom(find(len(SEQ), "OXT").GetIdx())

    first_n = find(1, "N").GetIdx()
    last_c = find(len(SEQ), "C").GetIdx()

    additions = {}

    def add(symbol, res, name, charge=0):
        a = Chem.Atom(symbol)
        a.SetFormalCharge(charge)
        idx = rw.AddAtom(a)
        additions[idx] = (res, name)
        return idx

    # N-decanoyl: Pro-N-C(=O)-(CH2)8-CH3.
    ac = add("C", 0, "AC")
    ao = add("O", 0, "AO")
    rw.AddBond(first_n, ac, Chem.BondType.SINGLE)
    rw.AddBond(ac, ao, Chem.BondType.DOUBLE)

    previous = ac
    for number in range(1, 10):
        ci = add("C", 0, f"DC{number:02d}")
        rw.AddBond(previous, ci, Chem.BondType.SINGLE)
        previous = ci

    # C-spermine:
    # Peptide-C(=O)-NH-(CH2)3-NH2+-
    # (CH2)4-NH2+-(CH2)3-NH3+.
    sn = add("N", LAST, "SN1")
    rw.AddBond(last_c, sn, Chem.BondType.SINGLE)
    previous = sn
    cnumber = 0

    for carbon_count, nnumber in ((3, 2), (4, 3), (3, 4)):
        for _ in range(carbon_count):
            cnumber += 1
            ci = add("C", LAST, f"SC{cnumber:02d}")
            rw.AddBond(previous, ci, Chem.BondType.SINGLE)
            previous = ci

        ni = add("N", LAST, f"SN{nnumber}", charge=+1)
        rw.AddBond(previous, ni, Chem.BondType.SINGLE)
        previous = ni

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    require(
        rdMolDescriptors.CalcMolFormula(mol)
        == "C58H114N20O8+6",
        "Independent molecular formula mismatch"
    )
    require(
        Chem.GetFormalCharge(mol) == 6,
        "Independent formal charge mismatch"
    )
    require(
        Chem.AddHs(mol).GetNumAtoms() == 200,
        "Independent atom count mismatch"
    )

    return mol, additions


def read_saved():
    paths = {
        "pdb": FOLDER / f"{PID}_pH7.4.pdb",
        "xyz": FOLDER / f"{PID}_pH7.4.xyz",
        "metadata": FOLDER / "metadata.json",
        "charge": FOLDER / "charge.txt",
        "multiplicity": FOLDER / "multiplicity.txt",
        "complete": FOLDER / "_PREP_COMPLETE",
    }

    for path in paths.values():
        require(path.is_file(), f"Missing file: {path}")

    meta = json.loads(paths["metadata"].read_text())
    require(
        sha(paths["xyz"]) == meta["xyz_sha256"],
        "Saved XYZ checksum mismatch"
    )

    lines = paths["xyz"].read_text().splitlines()
    count = int(lines[0])
    entries = [
        line.split() for line in lines[2:]
        if line.strip()
    ]

    require(
        count == len(entries) == 200,
        "XYZ atom count mismatch"
    )

    symbols = [e[0].capitalize() for e in entries]
    xyz = np.asarray([
        list(map(float, e[1:4]))
        for e in entries
    ])

    require(
        np.isfinite(xyz).all(),
        "Nonfinite XYZ coordinates"
    )

    pdb_rows = []
    residue_ids = {}

    for line in paths["pdb"].read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue

        res_id = (line[21], line[22:26], line[26])
        if res_id not in residue_ids:
            residue_ids[res_id] = len(residue_ids)

        pdb_rows.append((
            residue_ids[res_id],
            line[12:16].strip(),
            line[76:78].strip().capitalize(),
            np.asarray([
                float(line[k:k+8])
                for k in (30, 38, 46)
            ])
        ))

    require(
        len(pdb_rows) == count,
        "PDB/XYZ atom count mismatch"
    )
    require(
        [r[2] for r in pdb_rows] == symbols,
        "PDB/XYZ element order mismatch"
    )

    maximum = max(
        distance(r[3], xyz[i])
        for i, r in enumerate(pdb_rows)
    )
    require(
        maximum < 0.015,
        f"PDB/XYZ geometry mismatch {maximum:.4f} A"
    )

    index = {}
    for i, (res, name, _, _) in enumerate(pdb_rows):
        key = (res, name)
        require(key not in index, f"Duplicate atom name: {key}")
        index[key] = i

    require(
        len(residue_ids) == len(SEQ),
        "Peptide residue count mismatch"
    )

    return meta, symbols, xyz, index


def check_fragment(
    proxy_smiles, saved_names, saved_bonds,
    discard, residue, index, symbols, xyz,
    expected_atoms
):
    """Verify cap atom inventory, all cap bonds and hydrogen geometry."""
    frag = Chem.AddHs(Chem.MolFromSmiles(proxy_smiles))
    keep = set(range(frag.GetNumAtoms())) - discard

    names = {
        int(k): v for k, v in saved_names.items()
    }

    require(
        set(names) == keep,
        f"{proxy_smiles}: cap inventory mismatch"
    )

    observed = Counter()
    for i, name in names.items():
        key = (residue, name)
        require(key in index, f"Missing cap atom {key}")

        symbol = frag.GetAtomWithIdx(i).GetSymbol()
        require(
            symbols[index[key]] == symbol,
            f"Cap atom element mismatch {key}"
        )
        observed[symbol] += 1

    require(
        observed == expected_atoms,
        f"Cap formula mismatch: {observed} != {expected_atoms}"
    )

    expected_bonds = {
        (
            tuple(sorted((
                names[b.GetBeginAtomIdx()],
                names[b.GetEndAtomIdx()]
            ))),
            str(b.GetBondType())
        )
        for b in frag.GetBonds()
        if b.GetBeginAtomIdx() in keep
        and b.GetEndAtomIdx() in keep
    }

    actual_bonds = {
        (tuple(sorted((a, b))), kind)
        for a, b, kind in saved_bonds
    }

    require(
        actual_bonds == expected_bonds,
        "Fragment covalent connectivity mismatch"
    )
    require(
        len(saved_bonds) == len(expected_bonds),
        "Duplicate fragment bond"
    )

    for bond in frag.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a not in keep or b not in keep:
            continue

        length = distance(
            xyz[index[(residue, names[a])]],
            xyz[index[(residue, names[b])]]
        )

        is_hydrogen = (
            frag.GetAtomWithIdx(a).GetSymbol() == "H"
            or frag.GetAtomWithIdx(b).GetSymbol() == "H"
        )

        low, high = (
            (0.70, 1.30)
            if is_hydrogen else (1.10, 1.95)
        )

        require(
            low <= length <= high,
            f"Cap bond {names[a]}-{names[b]} = {length:.3f} A"
        )

    return frag, names


def check():
    with COHORT.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = list(csv.DictReader(f))

    require(len(rows) == 41, "Frozen cohort mismatch")

    selected = [
        r for r in rows if r["peptide_id"] == PID
    ]
    require(len(selected) == 1, "Cohort ID mismatch")
    row = selected[0]

    require(
        (
            row["sequence"],
            row["n_terminus"],
            row["c_terminus"]
        ) == (SEQ, "C10", "Spr"),
        "Manifest chemistry mismatch"
    )

    cif = Path(row["af3_model_cif"])
    raw = (
        ROOT / "data/raw/dbaasp/peptides"
        / f"{PID.upper()}.json"
    )

    meta, symbols, xyz, index = read_saved()
    source = json.loads(raw.read_text())

    require(
        source["nTerminus"]["name"] == "C10"
        and source["cTerminus"]["name"] == "Spr",
        "Original terminal chemistry mismatch"
    )

    for field in (
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
        "unusualAminoAcids"
    ):
        require(
            not source.get(field),
            f"Unexpected source chemistry: {field}"
        )

    require(
        meta["peptide_id"] == PID
        and meta["sequence"] == SEQ
        and meta["gnn_split"] == row["gnn_split"]
        and meta["n_terminus"] == "C10"
        and meta["c_terminus"] == "Spr",
        "Metadata identity mismatch"
    )

    require(
        sha(cif) == meta["source_cif_sha256"]
        and sha(raw) == meta["source_raw_sha256"],
        "AF3 / DBAASP provenance mismatch"
    )

    require(
        meta["decanoyl_proxy_smiles"] == DEC_PROXY
        and meta["spermine_proxy_smiles"] == SPR_PROXY,
        "Unexpected fragment interpretation"
    )

    ref, additions = reference()
    mapping = {}

    for atom in ref.GetAtoms():
        i = atom.GetIdx()

        if i in additions:
            key = additions[i]
        else:
            info = atom.GetPDBResidueInfo()
            require(
                info is not None,
                f"Reference atom {i} unidentified"
            )
            key = (
                info.GetResidueNumber() - 1,
                info.GetName().strip()
            )

        require(key in index, f"Missing heavy atom {key}")
        mapped = index[key]

        require(
            symbols[mapped] == atom.GetSymbol(),
            f"Element mismatch: {key}"
        )
        mapping[i] = mapped

    heavy = {
        i for i, symbol in enumerate(symbols)
        if symbol != "H"
    }
    require(
        set(mapping.values()) == heavy,
        "Missing/unexpected heavy atoms"
    )

    ref_h = Chem.AddHs(ref)
    expected_formula = Counter(
        a.GetSymbol() for a in ref_h.GetAtoms()
    )
    observed_formula = Counter(symbols)

    require(
        observed_formula == expected_formula,
        f"Formula mismatch: {observed_formula}"
    )
    require(
        dict(observed_formula) == meta["atom_counts"],
        "Metadata formula mismatch"
    )

    charge = Chem.GetFormalCharge(ref)

    require(
        charge == meta["charge"]
        == int((FOLDER / "charge.txt").read_text()) == 6,
        "Charge mismatch"
    )
    require(
        meta["multiplicity"]
        == int((FOLDER / "multiplicity.txt").read_text()) == 1,
        "Multiplicity mismatch"
    )

    electron_count = sum(
        a.GetAtomicNum() for a in ref_h.GetAtoms()
    ) - charge
    require(
        electron_count % 2 == 0,
        "Invalid singlet electron parity"
    )

    require(
        (LAST, "OXT") not in index,
        "Original C-terminal OXT not removed"
    )

    # All independently reconstructed heavy covalent bonds.
    for bond in ref.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        length = distance(
            xyz[mapping[i]], xyz[mapping[j]]
        )
        require(
            1.10 <= length <= 2.05,
            f"Heavy bond {i}-{j} = {length:.3f} A"
        )

    pro_n = index[(0, "N")]
    dec_c = index[(0, "AC")]
    dec_o = index[(0, "AO")]
    term_c = index[(LAST, "C")]
    term_o = index[(LAST, "O")]
    spr_n = index[(LAST, "SN1")]

    dec_cn = distance(xyz[pro_n], xyz[dec_c])
    dec_co = distance(xyz[dec_c], xyz[dec_o])
    spr_cn = distance(xyz[term_c], xyz[spr_n])
    spr_co = distance(xyz[term_c], xyz[term_o])

    for label, value, low, high in (
        ("Decanoyl C-N", dec_cn, 1.25, 1.50),
        ("Decanoyl C=O", dec_co, 1.17, 1.34),
        ("Spermine C-N", spr_cn, 1.25, 1.50),
        ("C-terminal C=O", spr_co, 1.17, 1.34),
    ):
        require(
            low <= value <= high,
            f"{label}: {value:.3f} A"
        )

    require(
        abs(dec_cn - meta["decanoyl_CN_A"]) < 0.02
        and abs(spr_cn - meta["spermine_CN_A"]) < 0.02,
        "Amide geometry metadata mismatch"
    )

    # N-terminal proline must be tertiary amide, with zero N-H.
    pro_n_h = [
        i for i, symbol in enumerate(symbols)
        if symbol == "H"
        and distance(xyz[i], xyz[pro_n]) < 1.20
    ]
    require(
        not pro_n_h,
        "Acylated N-terminal proline retains N-H"
    )
    require(
        meta["n_terminal_proline_original_h_removed"] == 2,
        "Proline hydrogen-removal metadata mismatch"
    )

    # Validate all attached C10 and spermine atoms/hydrogens.
    dec_frag = Chem.AddHs(Chem.MolFromSmiles(DEC_PROXY))
    dec_discard = {0} | {
        a.GetIdx() for a in dec_frag.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() == 0
    }

    dec_frag, dec_names = check_fragment(
        DEC_PROXY, meta["decanoyl_atom_names"],
        meta["decanoyl_bonds"], dec_discard,
        0, index, symbols, xyz,
        Counter({"C": 10, "O": 1, "H": 19})
    )

    spr_frag = Chem.AddHs(Chem.MolFromSmiles(SPR_PROXY))
    spr_discard = {0, 1, 2} | {
        a.GetIdx() for a in spr_frag.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() == 0
    }

    spr_frag, spr_names = check_fragment(
        SPR_PROXY, meta["spermine_atom_names"],
        meta["spermine_bonds"], spr_discard,
        LAST, index, symbols, xyz,
        Counter({"C": 10, "N": 4, "H": 28})
    )

    # Correct spermine N identities/protonation microstate.
    for i, name, expected_charge, expected_h in (
        (3, "SN1", 0, 1),
        (7, "SN2", 1, 2),
        (12, "SN3", 1, 2),
        (16, "SN4", 1, 3),
    ):
        atom = spr_frag.GetAtomWithIdx(i)

        require(
            spr_names[i] == name
            and atom.GetFormalCharge() == expected_charge,
            f"Incorrect spermine N identity: {name}"
        )

        h_count = sum(
            neighbour.GetSymbol() == "H"
            for neighbour in atom.GetNeighbors()
        )
        require(
            h_count == expected_h,
            f"Wrong proton count at {name}"
        )

    # Recompute stereochemistry from the actual XYZ.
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
    require(
        len(expected_cip) == 7,
        "Expected seven peptide stereocenters"
    )

    for atom in stereo.GetAtoms():
        atom.SetChiralTag(
            Chem.ChiralType.CHI_UNSPECIFIED
        )

    Chem.AssignAtomChiralTagsFromStructure(
        stereo, replaceExistingTags=True
    )
    Chem.AssignStereochemistry(
        stereo, cleanIt=True, force=True
    )

    for i, expected_cip_code in expected_cip.items():
        atom = stereo.GetAtomWithIdx(i)
        code = (
            atom.GetProp("_CIPCode")
            if atom.HasProp("_CIPCode")
            else "UNASSIGNED"
        )
        require(
            code == expected_cip_code,
            f"Stereo atom {i}: {code} != {expected_cip_code}"
        )

    # Verify exact preservation of original AF3 heavy coordinates.
    af3 = PDBFixer(filename=str(cif))
    original_xyz = np.asarray([
        [p.x, p.y, p.z]
        for p in af3.positions.value_in_unit(
            unit.angstrom
        )
    ])

    deviations = []

    for atom in af3.topology.atoms():
        if atom.element.symbol == "H":
            continue
        if (
            atom.residue.index == LAST
            and atom.name == "OXT"
        ):
            continue

        key = (atom.residue.index, atom.name)
        require(key in index, f"AF3 atom missing: {key}")

        deviations.append(distance(
            original_xyz[atom.index],
            xyz[index[key]]
        ))

    require(
        max(deviations) < 0.015,
        "Original AF3 heavy coordinates displaced"
    )
    require(
        meta["af3_heavy_coordinates_preserved"] is True
        and meta["c_terminal_oxt_removed"] is True,
        "AF3 preservation metadata mismatch"
    )

    # Independent cap / peptide steric clearances.
    dec_heavy = [
        index[(0, name)]
        for i, name in dec_names.items()
        if dec_frag.GetAtomWithIdx(i).GetSymbol() != "H"
    ]
    spr_heavy = [
        index[(LAST, name)]
        for i, name in spr_names.items()
        if spr_frag.GetAtomWithIdx(i).GetSymbol() != "H"
    ]

    peptide_heavy = [
        index[(
            a.GetPDBResidueInfo().GetResidueNumber() - 1,
            a.GetPDBResidueInfo().GetName().strip()
        )]
        for a in ref.GetAtoms()
        if a.GetPDBResidueInfo()
    ]

    dec_clear = min(
        distance(xyz[i], xyz[j])
        for i in dec_heavy
        for j in peptide_heavy
        if j != pro_n
    )

    spr_clear = min(
        distance(xyz[i], xyz[j])
        for i in spr_heavy
        for j in peptide_heavy
        if j not in (term_c, term_o)
    )

    intercap_clear = min(
        distance(xyz[i], xyz[j])
        for i in dec_heavy
        for j in spr_heavy
    )

    for label, value in (
        ("Decanoyl-peptide", dec_clear),
        ("Spermine-peptide", spr_clear),
        ("Decanoyl-spermine", intercap_clear),
    ):
        require(
            value >= 1.65,
            f"Steric clash: {label} = {value:.3f} A"
        )

    for value, key in (
        (dec_clear, "decanoyl_peptide_clearance_A"),
        (spr_clear, "spermine_peptide_clearance_A"),
        (intercap_clear, "intercap_clearance_A"),
    ):
        require(
            abs(value - meta[key]) < 0.02,
            f"Steric clearance metadata mismatch: {key}"
        )

    print(
        f"PASS {PID} "
        f"q={charge:+d} "
        f"atoms={len(xyz)} "
        f"decanoyl_CN={dec_cn:.3f}A "
        f"spermine_CN={spr_cn:.3f}A "
        f"spermine_N_protonation=0,+1,+1,+1 "
        f"stereo={len(expected_cip)}_PASS "
        f"formula={rdMolDescriptors.CalcMolFormula(ref)}"
    )
    print("C10_SPR1_INDEPENDENT_INPUT_QC: 1/1 PASS")
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    check()
