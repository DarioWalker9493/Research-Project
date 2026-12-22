#!/usr/bin/env python3
"""Independent read-only input QC: trimethylammonium-FP-C14 amide."""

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
PID = "dbaasps_6157"
SEQ = "FP"
LAST = 1

MANIFEST = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
OUT = (
    ROOT / "data/qm/msa_free/"
    "exotic_3meacl_c14amide1_prepared_v1" / PID
)

Q_PROXY = "C[N+](C)(C)C"
C_PROXY = "CC(=O)N" + "C" * 14


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def distance(a, b):
    return float(np.linalg.norm(a - b))


def independent_reference():
    """Rebuild complete charged FP derivative from basic atom operations."""
    rw = Chem.RWMol(Chem.MolFromSequence(SEQ))

    def find(residue, name):
        found = [
            a for a in rw.GetAtoms()
            if a.GetPDBResidueInfo()
            and a.GetPDBResidueInfo().GetResidueNumber() == residue
            and a.GetPDBResidueInfo().GetName().strip() == name
        ]
        require(
            len(found) == 1,
            f"Reference atom not found: {residue}:{name}"
        )
        return found[0]

    rw.RemoveAtom(find(2, "OXT").GetIdx())

    first_n = find(1, "N")
    first_n.SetFormalCharge(+1)
    first_n.SetNoImplicit(True)

    first_n_idx = first_n.GetIdx()
    last_c_idx = find(2, "C").GetIdx()

    additions = {}

    # Quaternary N: Phe-N+(CH3)3.
    for number in range(1, 4):
        idx = rw.AddAtom(Chem.Atom("C"))
        rw.AddBond(
            first_n_idx, idx, Chem.BondType.SINGLE
        )
        additions[idx] = (0, f"QC{number}")

    # Terminal Pro-C(=O)-NH-(CH2)13-CH3.
    terminal_n = rw.AddAtom(Chem.Atom("N"))
    rw.AddBond(
        last_c_idx, terminal_n, Chem.BondType.SINGLE
    )
    additions[terminal_n] = (LAST, "TN")

    previous = terminal_n
    for number in range(1, 15):
        idx = rw.AddAtom(Chem.Atom("C"))
        rw.AddBond(
            previous, idx, Chem.BondType.SINGLE
        )
        additions[idx] = (LAST, f"TC{number:02d}")
        previous = idx

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    require(
        Chem.GetFormalCharge(mol) == 1,
        "Reference charge must be +1"
    )
    require(
        rdMolDescriptors.CalcMolFormula(mol)
        == "C31H54N3O2+",
        "Independent molecular formula mismatch"
    )
    require(
        Chem.AddHs(mol).GetNumAtoms() == 90,
        "Independent reference must contain 90 atoms"
    )

    require(
        first_n.GetIdx() == first_n_idx,
        "Unexpected N-terminal atom index"
    )

    qn = mol.GetAtomWithIdx(first_n_idx)
    require(
        qn.GetFormalCharge() == 1
        and qn.GetDegree() == 4
        and qn.GetTotalNumHs() == 0,
        "Incorrect quaternary ammonium valence"
    )

    tn = mol.GetAtomWithIdx(terminal_n)
    require(
        tn.GetFormalCharge() == 0
        and tn.GetDegree() == 2
        and tn.GetTotalNumHs() == 1,
        "Incorrect C-terminal secondary amide"
    )

    expected_cip = {
        a.GetIdx(): a.GetProp("_CIPCode")
        for a in mol.GetAtoms()
        if a.HasProp("_CIPCode")
    }
    require(
        len(expected_cip) == 2
        and set(expected_cip.values()) == {"S"},
        "Expected two L-amino-acid stereocenters"
    )

    return mol, additions, expected_cip


def load_structure():
    pdb = OUT / f"{PID}_pH7.4.pdb"
    xyz_file = OUT / f"{PID}_pH7.4.xyz"
    metadata = OUT / "metadata.json"

    for path in (
        pdb, xyz_file, metadata,
        OUT / "charge.txt",
        OUT / "multiplicity.txt",
        OUT / "_PREP_COMPLETE",
    ):
        require(path.is_file(), f"Missing file: {path}")

    meta = json.loads(metadata.read_text())

    require(
        sha(xyz_file) == meta["xyz_sha256"],
        "XYZ SHA256 mismatch"
    )

    lines = xyz_file.read_text().splitlines()
    count = int(lines[0])

    entries = [
        line.split()
        for line in lines[2:]
        if line.strip()
    ]

    require(
        count == len(entries) == 90,
        "XYZ atom count mismatch"
    )

    symbols = [e[0].capitalize() for e in entries]
    xyz = np.asarray([
        list(map(float, e[1:4]))
        for e in entries
    ])

    require(
        xyz.shape == (90, 3)
        and np.isfinite(xyz).all(),
        "Invalid XYZ coordinates"
    )

    pdb_rows = []
    residue_ids = {}

    for line in pdb.read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue

        rid = (line[21], line[22:26], line[26])
        if rid not in residue_ids:
            residue_ids[rid] = len(residue_ids)

        pdb_rows.append((
            residue_ids[rid],
            line[12:16].strip(),
            line[76:78].strip().capitalize(),
            np.asarray([
                float(line[i:i+8])
                for i in (30, 38, 46)
            ]),
        ))

    require(
        len(pdb_rows) == count,
        "PDB/XYZ atom count mismatch"
    )
    require(
        [r[2] for r in pdb_rows] == symbols,
        "PDB/XYZ element mismatch"
    )
    require(
        max(
            distance(r[3], xyz[i])
            for i, r in enumerate(pdb_rows)
        ) < 0.015,
        "PDB/XYZ coordinate mismatch"
    )

    index = {}

    for i, (res, name, _, _) in enumerate(pdb_rows):
        key = (res, name)
        require(
            key not in index,
            f"Duplicate PDB atom: {key}"
        )
        index[key] = i

    require(
        len(residue_ids) == 2,
        "Expected two peptide residues"
    )

    return meta, symbols, xyz, index


def check_fragment(
    smiles, saved_names, saved_bonds,
    keep, residue, index, symbols, xyz,
    expected_counts
):
    """Verify independently all explicit cap atoms and bonds."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))

    names = {
        int(k): v
        for k, v in saved_names.items()
    }

    require(
        set(names) == keep,
        "Fragment atom inventory mismatch"
    )

    counts = Counter()

    for i, name in names.items():
        key = (residue, name)
        require(
            key in index,
            f"Missing fragment atom {key}"
        )

        symbol = mol.GetAtomWithIdx(i).GetSymbol()

        require(
            symbols[index[key]] == symbol,
            f"Element mismatch at {key}"
        )
        counts[symbol] += 1

    require(
        counts == expected_counts,
        f"Fragment composition mismatch: {counts}"
    )

    expected_bonds = {
        (
            tuple(sorted((
                names[b.GetBeginAtomIdx()],
                names[b.GetEndAtomIdx()]
            ))),
            str(b.GetBondType()),
        )
        for b in mol.GetBonds()
        if b.GetBeginAtomIdx() in keep
        and b.GetEndAtomIdx() in keep
    }

    recorded_bonds = {
        (tuple(sorted((a, b))), kind)
        for a, b, kind in saved_bonds
    }

    require(
        expected_bonds == recorded_bonds
        and len(expected_bonds) == len(saved_bonds),
        "Fragment bond topology mismatch"
    )

    for bond in mol.GetBonds():
        a = bond.GetBeginAtomIdx()
        b = bond.GetEndAtomIdx()

        if a not in keep or b not in keep:
            continue

        length = distance(
            xyz[index[(residue, names[a])]],
            xyz[index[(residue, names[b])]]
        )

        hydrogen = (
            mol.GetAtomWithIdx(a).GetSymbol() == "H"
            or mol.GetAtomWithIdx(b).GetSymbol() == "H"
        )

        low, high = (
            (0.70, 1.30) if hydrogen
            else (1.10, 1.95)
        )

        require(
            low <= length <= high,
            f"Fragment bond geometry invalid: "
            f"{names[a]}-{names[b]}={length:.3f} A"
        )

    return mol, names


def check():
    with MANIFEST.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = [
            row for row in csv.DictReader(f)
            if row["peptide_id"] == PID
        ]

    require(len(rows) == 1, "Manifest ID mismatch")
    row = rows[0]

    require(
        (
            row["sequence"],
            row["n_terminus"],
            row["c_terminus"]
        ) == (SEQ, "3MeACl", "C14H29-NH2"),
        "Manifest modification mismatch"
    )

    cif = Path(row["af3_model_cif"])
    raw_file = (
        ROOT / "data/raw/dbaasp/peptides"
        / f"{PID.upper()}.json"
    )

    meta, symbols, xyz, index = load_structure()

    source = json.loads(raw_file.read_text())

    require(
        source["nTerminus"]["name"] == "3MeACl"
        and source["cTerminus"]["name"] == "C14H29-NH2",
        "Raw DBAASP modification mismatch"
    )

    for field in (
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
        "unusualAminoAcids",
    ):
        require(
            not source.get(field),
            f"Unresolved source chemistry: {field}"
        )

    require(
        meta["peptide_id"] == PID
        and meta["sequence"] == SEQ
        and meta["gnn_split"] == row["gnn_split"]
        and meta["n_terminus"] == "3MeACl"
        and meta["c_terminus"] == "C14H29-NH2",
        "Metadata identity mismatch"
    )

    require(
        sha(cif) == meta["source_cif_sha256"]
        and sha(raw_file) == meta["source_raw_sha256"],
        "Source provenance mismatch"
    )

    require(
        meta["quaternary_proxy_smiles"] == Q_PROXY
        and meta["terminal_proxy_smiles"] == C_PROXY,
        "Fragment definition mismatch"
    )

    ref, additions, expected_cip = independent_reference()
    mapping = {}

    for atom in ref.GetAtoms():
        i = atom.GetIdx()

        if i in additions:
            key = additions[i]
        else:
            info = atom.GetPDBResidueInfo()
            require(
                info is not None,
                f"Missing original atom identity {i}"
            )
            key = (
                info.GetResidueNumber() - 1,
                info.GetName().strip(),
            )

        require(
            key in index,
            f"Missing heavy atom {key}"
        )

        j = index[key]
        require(
            symbols[j] == atom.GetSymbol(),
            f"Element mismatch at {key}"
        )
        mapping[i] = j

    heavy_indices = {
        i for i, symbol in enumerate(symbols)
        if symbol != "H"
    }

    require(
        set(mapping.values()) == heavy_indices,
        "Missing or unexpected heavy atoms"
    )

    formula = Counter(
        atom.GetSymbol()
        for atom in Chem.AddHs(ref).GetAtoms()
    )
    observed = Counter(symbols)

    require(
        formula == observed
        == Counter({"C": 31, "H": 54, "N": 3, "O": 2}),
        "Full molecule elemental composition mismatch"
    )
    require(
        dict(observed) == meta["atom_counts"],
        "Metadata composition mismatch"
    )

    require(
        Chem.GetFormalCharge(ref)
        == meta["charge"]
        == int((OUT / "charge.txt").read_text())
        == 1,
        "Charge mismatch"
    )
    require(
        meta["multiplicity"]
        == int((OUT / "multiplicity.txt").read_text())
        == 1,
        "Multiplicity mismatch"
    )

    electron_count = sum(
        a.GetAtomicNum()
        for a in Chem.AddHs(ref).GetAtoms()
    ) - 1

    require(
        electron_count % 2 == 0,
        "Invalid singlet electron parity"
    )

    require(
        (LAST, "OXT") not in index,
        "Original C-terminal OXT not removed"
    )
    require(
        meta["c_terminal_oxt_removed"] is True
        and meta["n_terminal_source_h_removed"] == 3,
        "Terminal modification metadata mismatch"
    )

    # Validate complete independently reconstructed heavy graph.
    for bond in ref.GetBonds():
        a = bond.GetBeginAtomIdx()
        b = bond.GetEndAtomIdx()

        length = distance(
            xyz[mapping[a]], xyz[mapping[b]]
        )

        require(
            1.10 <= length <= 2.05,
            f"Heavy covalent bond {a}-{b}: {length:.3f} A"
        )

    n = index[(0, "N")]
    ca = index[(0, "CA")]
    q = [
        index[(0, f"QC{i}")]
        for i in range(1, 4)
    ]

    # Original Phe N + exactly three methyl carbons.
    for qi in q:
        length = distance(xyz[n], xyz[qi])
        require(
            1.35 <= length <= 1.65,
            f"Quaternary N-C bond = {length:.3f} A"
        )

    # Check quaternary tetrahedral heavy substituent geometry.
    arms = [
        xyz[j] - xyz[n]
        for j in [ca] + q
    ]

    for i in range(4):
        for j in range(i + 1, 4):
            angle = float(np.degrees(np.arccos(
                np.clip(
                    np.dot(arms[i], arms[j])
                    / (
                        np.linalg.norm(arms[i])
                        * np.linalg.norm(arms[j])
                    ),
                    -1.0, 1.0
                )
            )))
            require(
                95 <= angle <= 125,
                f"Quaternary N geometry: {angle:.1f} deg"
            )

    n_h = [
        i for i, symbol in enumerate(symbols)
        if symbol == "H"
        and distance(xyz[i], xyz[n]) < 1.20
    ]

    require(
        not n_h,
        "Quaternary N must have zero hydrogens"
    )

    qproxy = Chem.AddHs(Chem.MolFromSmiles(Q_PROXY))
    qkeep = {2, 3, 4} | {
        a.GetIdx()
        for a in qproxy.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() in (2, 3, 4)
    }

    qmol, qnames = check_fragment(
        Q_PROXY,
        meta["quaternary_atom_names"],
        meta["quaternary_bonds"],
        qkeep, 0, index, symbols, xyz,
        Counter({"C": 3, "H": 9})
    )

    require(
        {
            qnames[i] for i in (2, 3, 4)
        } == {"QC1", "QC2", "QC3"},
        "Incorrect three N-methyl groups"
    )

    cproxy = Chem.AddHs(Chem.MolFromSmiles(C_PROXY))
    cremoved = {0, 1, 2} | {
        a.GetIdx()
        for a in cproxy.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() == 0
    }
    ckeep = set(range(cproxy.GetNumAtoms())) - cremoved

    cmol, cnames = check_fragment(
        C_PROXY,
        meta["terminal_atom_names"],
        meta["terminal_bonds"],
        ckeep, LAST, index, symbols, xyz,
        Counter({"N": 1, "C": 14, "H": 30})
    )

    require(
        cnames[3] == "TN"
        and {
            cnames[i]
            for i in range(4, 18)
        } == {
            f"TC{i:02d}"
            for i in range(1, 15)
        },
        "Incorrect C14 atom ordering"
    )

    term_c = index[(LAST, "C")]
    term_o = index[(LAST, "O")]
    term_n = index[(LAST, "TN")]

    cn = distance(xyz[term_c], xyz[term_n])
    co = distance(xyz[term_c], xyz[term_o])

    require(
        1.25 <= cn <= 1.50,
        f"C-terminal amide C-N invalid: {cn:.3f} A"
    )
    require(
        1.17 <= co <= 1.34,
        f"C-terminal C=O invalid: {co:.3f} A"
    )
    require(
        abs(cn - meta["terminal_amide_CN_A"]) < 0.02,
        "C-terminal amide metadata mismatch"
    )

    # Check the C-terminal amide bond angle.
    u = xyz[term_o] - xyz[term_c]
    v = xyz[term_n] - xyz[term_c]

    ocn = float(np.degrees(np.arccos(np.clip(
        np.dot(u, v)
        / (np.linalg.norm(u) * np.linalg.norm(v)),
        -1.0, 1.0
    ))))

    require(
        110 <= ocn <= 135,
        f"C-terminal O-C-N angle: {ocn:.1f} degrees"
    )

    # Re-evaluate stereochemistry using saved XYZ.
    stereo = Chem.Mol(ref)
    conf = Chem.Conformer(stereo.GetNumAtoms())

    for i, j in mapping.items():
        conf.SetAtomPosition(
            i, Point3D(*map(float, xyz[j]))
        )

    stereo.AddConformer(conf)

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

    for i, expected in expected_cip.items():
        atom = stereo.GetAtomWithIdx(i)
        observed_cip = (
            atom.GetProp("_CIPCode")
            if atom.HasProp("_CIPCode")
            else "UNASSIGNED"
        )
        require(
            observed_cip == expected,
            f"Stereochemistry at atom {i}: "
            f"{observed_cip} != {expected}"
        )

    # Original AF3 heavy-atom coordinates preserved.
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
        require(
            key in index,
            f"Original AF3 heavy atom missing: {key}"
        )

        deviations.append(distance(
            original_xyz[atom.index],
            xyz[index[key]]
        ))

    require(
        deviations and max(deviations) < 0.015,
        "Original AF3 heavy-atom coordinates changed"
    )
    require(
        meta["af3_heavy_coordinates_preserved"] is True,
        "AF3 preservation metadata mismatch"
    )

    # Independently recompute steric clearances.
    peptide_heavy = [
        mapping[a.GetIdx()]
        for a in ref.GetAtoms()
        if a.GetPDBResidueInfo()
    ]

    qheavy = [
        index[(0, qnames[i])]
        for i in qkeep
        if qmol.GetAtomWithIdx(i).GetSymbol() != "H"
    ]
    cheavy = [
        index[(LAST, cnames[i])]
        for i in ckeep
        if cmol.GetAtomWithIdx(i).GetSymbol() != "H"
    ]

    qclear = min(
        distance(xyz[i], xyz[j])
        for i in qheavy
        for j in peptide_heavy
        if j != n
    )

    cclear = min(
        distance(xyz[i], xyz[j])
        for i in cheavy
        for j in peptide_heavy
        if j not in (term_c, term_o)
    )

    intercap = min(
        distance(xyz[i], xyz[j])
        for i in qheavy
        for j in cheavy
    )

    for label, value in (
        ("N-methyl/peptide", qclear),
        ("C14-amide/peptide", cclear),
        ("N-methyl/C14-amide", intercap),
    ):
        require(
            value >= 1.65,
            f"Steric clash: {label} = {value:.3f} A"
        )

    for value, field in (
        (qclear, "quaternary_peptide_clearance_A"),
        (cclear, "terminal_peptide_clearance_A"),
        (intercap, "intercap_clearance_A"),
    ):
        require(
            abs(value - meta[field]) < 0.02,
            f"Clearance metadata mismatch: {field}"
        )

    print(
        f"PASS {PID} "
        f"q=+1 atoms={len(xyz)} "
        f"quaternary_N=PASS "
        f"N_methyl_C=3 "
        f"C14_chain=14 "
        f"amide_CN={cn:.3f}A "
        f"stereo={len(expected_cip)}_PASS "
        f"formula={rdMolDescriptors.CalcMolFormula(ref)}"
    )
    print("3MEACL_C14AMIDE1_INDEPENDENT_INPUT_QC: 1/1 PASS")
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    check()
