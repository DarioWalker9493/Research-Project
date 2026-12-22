#!/usr/bin/env python3
"""Independent, read-only chemistry QC for BZA/AMD peptide."""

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
PID = "dbaasps_10877"
SEQ = "WRWNRRTGRWRWTGP"

MANIFEST = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
FOLDER = (
    ROOT / "data/qm/msa_free/exotic_bza_amd1_prepared_v1" / PID
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dist(a, b):
    return float(np.linalg.norm(a - b))


def independent_reference():
    """Create the complete ionized benzoyl-peptide-amide graph."""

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
            f"Reference atom missing: {residue}:{name}"
        )
        return found[0]

    for residue, aa in enumerate(SEQ, 1):
        if aa == "R":
            find(residue, "NH1").SetFormalCharge(+1)
        elif aa == "K":
            find(residue, "NZ").SetFormalCharge(+1)
        elif aa == "D":
            find(residue, "OD2").SetFormalCharge(-1)
        elif aa == "E":
            find(residue, "OE2").SetFormalCharge(-1)

    rw.RemoveAtom(find(len(SEQ), "OXT").GetIdx())

    # Independent C-terminal primary amide.
    last_c = find(len(SEQ), "C").GetIdx()
    amd_n = rw.AddAtom(Chem.Atom("N"))
    rw.AddBond(last_c, amd_n, Chem.BondType.SINGLE)

    # Independent N-terminal benzoyl fragment.
    first_n = find(1, "N").GetIdx()

    bz_c = rw.AddAtom(Chem.Atom("C"))
    bz_o = rw.AddAtom(Chem.Atom("O"))

    rw.AddBond(first_n, bz_c, Chem.BondType.SINGLE)
    rw.AddBond(bz_c, bz_o, Chem.BondType.DOUBLE)

    ring = []
    for _ in range(6):
        atom = Chem.Atom("C")
        atom.SetIsAromatic(True)
        ring.append(rw.AddAtom(atom))

    rw.AddBond(bz_c, ring[0], Chem.BondType.SINGLE)

    for i in range(6):
        rw.AddBond(
            ring[i], ring[(i + 1) % 6],
            Chem.BondType.AROMATIC
        )

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    names = {
        amd_n: (len(SEQ) - 1, "NT"),
        bz_c: (0, "BZC"),
        bz_o: (0, "BZO"),
    }
    for i, atom_idx in enumerate(ring, 1):
        names[atom_idx] = (0, f"BC{i}")

    require(
        Chem.GetFormalCharge(mol) == 5,
        "Unexpected reference charge"
    )
    require(
        rdMolDescriptors.CalcMolFormula(mol)
        == "C102H145N36O19+5",
        "Unexpected reference molecular formula"
    )

    return mol, names, ring


def load_saved():
    pdb = FOLDER / f"{PID}_pH7.4.pdb"
    xyz_file = FOLDER / f"{PID}_pH7.4.xyz"
    metadata = FOLDER / "metadata.json"

    for file in (
        pdb, xyz_file, metadata,
        FOLDER / "charge.txt",
        FOLDER / "multiplicity.txt",
        FOLDER / "_PREP_COMPLETE",
    ):
        require(file.is_file(), f"Missing file: {file}")

    meta = json.loads(metadata.read_text())

    require(
        sha(xyz_file) == meta["xyz_sha256"],
        "XYZ checksum mismatch"
    )

    lines = xyz_file.read_text().splitlines()
    natoms = int(lines[0])
    entries = [
        line.split()
        for line in lines[2:]
        if line.strip()
    ]
    require(
        natoms == len(entries) == 302,
        "Unexpected XYZ atom count"
    )

    symbols = [r[0].capitalize() for r in entries]
    xyz = np.array([
        list(map(float, r[1:4]))
        for r in entries
    ])
    require(np.isfinite(xyz).all(), "Nonfinite coordinates")

    records = []
    residue_lookup = {}

    for line in pdb.read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue

        resid = (line[21], line[22:26], line[26])
        if resid not in residue_lookup:
            residue_lookup[resid] = len(residue_lookup)

        records.append((
            residue_lookup[resid],
            line[12:16].strip(),
            line[76:78].strip().capitalize(),
            np.array([
                float(line[i:i+8])
                for i in (30, 38, 46)
            ])
        ))

    require(len(records) == natoms, "PDB/XYZ atom mismatch")
    require(
        [r[2] for r in records] == symbols,
        "PDB/XYZ element mismatch"
    )
    require(
        max(dist(r[3], xyz[i]) for i, r in enumerate(records))
        < 0.015,
        "PDB/XYZ coordinate mismatch"
    )

    index = {}
    for i, (res, name, _, _) in enumerate(records):
        key = (res, name)
        require(key not in index, f"Duplicate PDB atom {key}")
        index[key] = i

    require(
        len(residue_lookup) == len(SEQ),
        "Peptide residue count mismatch"
    )

    return meta, symbols, xyz, index


def check_fragment(
    smiles, metadata_names, metadata_bonds,
    keep_indices, index, symbols, residue
):
    """Check fragment atom inventory and recorded covalent topology."""

    frag = Chem.AddHs(Chem.MolFromSmiles(smiles))

    names = {
        int(i): name
        for i, name in metadata_names.items()
    }

    require(
        set(names) == set(keep_indices),
        "Fragment atom inventory mismatch"
    )

    for i, name in names.items():
        key = (residue, name)
        require(key in index, f"Missing fragment atom {name}")
        require(
            symbols[index[key]] == frag.GetAtomWithIdx(i).GetSymbol(),
            f"Incorrect element for {name}"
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
        if b.GetBeginAtomIdx() in names
        and b.GetEndAtomIdx() in names
    }

    actual_bonds = {
        (tuple(sorted((a, b))), bond_type)
        for a, b, bond_type in metadata_bonds
    }

    require(
        expected_bonds == actual_bonds,
        "Fragment bond topology mismatch"
    )

    return frag, names


def main():
    with MANIFEST.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = [
            r for r in csv.DictReader(f)
            if r["peptide_id"] == PID
        ]

    require(len(rows) == 1, "Frozen manifest ID mismatch")
    row = rows[0]

    require(
        (
            row["sequence"], row["n_terminus"],
            row["c_terminus"]
        ) == (SEQ, "BZA", "AMD"),
        "Frozen chemistry mismatch"
    )

    meta, symbols, xyz, index = load_saved()

    cif = Path(row["af3_model_cif"])
    raw = (
        ROOT / "data/raw/dbaasp/peptides"
        / f"{PID.upper()}.json"
    )

    require(
        meta["peptide_id"] == PID
        and meta["sequence"] == SEQ
        and meta["n_terminus"] == "BZA"
        and meta["c_terminus"] == "AMD",
        "Metadata identity mismatch"
    )

    require(
        sha(cif) == meta["source_cif_sha256"]
        and sha(raw) == meta["source_raw_sha256"],
        "Source provenance mismatch"
    )

    original = json.loads(raw.read_text())
    require(
        original["nTerminus"]["name"] == "BZA"
        and original["cTerminus"]["name"] == "AMD",
        "Original chemical annotation mismatch"
    )

    for field in (
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
        "unusualAminoAcids",
    ):
        require(
            not original.get(field),
            f"Unexpected chemistry: {field}"
        )

    ref, added_names, ring_atoms = independent_reference()

    mapping = {}

    for atom in ref.GetAtoms():
        i = atom.GetIdx()

        if i in added_names:
            key = added_names[i]
        else:
            info = atom.GetPDBResidueInfo()
            require(info is not None, f"No atom identity {i}")
            key = (
                info.GetResidueNumber() - 1,
                info.GetName().strip()
            )

        require(key in index, f"Missing atom {key}")
        j = index[key]

        require(
            symbols[j] == atom.GetSymbol(),
            f"Element mismatch at {key}"
        )

        mapping[i] = j

    heavy = {
        i for i, sym in enumerate(symbols)
        if sym != "H"
    }

    require(
        set(mapping.values()) == heavy,
        "Missing or unexpected heavy atoms"
    )

    ref_h = Chem.AddHs(ref)
    expected_formula = Counter(
        atom.GetSymbol() for atom in ref_h.GetAtoms()
    )
    actual_formula = Counter(symbols)

    require(
        expected_formula == actual_formula,
        f"Molecular formula mismatch: "
        f"{actual_formula} != {expected_formula}"
    )

    charge = Chem.GetFormalCharge(ref)

    require(
        charge == 5
        and int((FOLDER / "charge.txt").read_text()) == 5
        and meta["charge"] == 5,
        "Charge mismatch"
    )
    require(
        int((FOLDER / "multiplicity.txt").read_text()) == 1
        and meta["multiplicity"] == 1,
        "Multiplicity mismatch"
    )

    electrons = sum(
        a.GetAtomicNum() for a in ref_h.GetAtoms()
    ) - charge
    require(
        electrons % 2 == 0,
        "Charge/electron parity mismatch"
    )

    last = len(SEQ) - 1
    require(
        (last, "OXT") not in index,
        "C-terminal OXT was not removed"
    )

    # Both newly formed amide bonds.
    n0 = index[(0, "N")]
    bzc = index[(0, "BZC")]
    bzo = index[(0, "BZO")]
    terminal_c = index[(last, "C")]
    terminal_o = index[(last, "O")]
    terminal_n = index[(last, "NT")]

    bz_cn = dist(xyz[n0], xyz[bzc])
    bz_co = dist(xyz[bzc], xyz[bzo])
    amd_cn = dist(xyz[terminal_c], xyz[terminal_n])
    amd_co = dist(xyz[terminal_c], xyz[terminal_o])

    for name, value, low, high in (
        ("BZA C-N", bz_cn, 1.25, 1.50),
        ("BZA C=O", bz_co, 1.17, 1.34),
        ("AMD C-N", amd_cn, 1.25, 1.50),
        ("AMD C=O", amd_co, 1.17, 1.34),
    ):
        require(
            low <= value <= high,
            f"{name}: {value:.3f} A"
        )

    require(
        abs(bz_cn - meta["benzoyl_amide_CN_A"]) < 0.02
        and abs(amd_cn - meta["terminal_amide_CN_A"]) < 0.02,
        "Amide geometry metadata mismatch"
    )

    u = xyz[terminal_o] - xyz[terminal_c]
    v = xyz[terminal_n] - xyz[terminal_c]
    angle = float(np.degrees(np.arccos(np.clip(
        np.dot(u, v) / (
            np.linalg.norm(u) * np.linalg.norm(v)
        ),
        -1, 1
    ))))

    require(
        110 <= angle <= 135,
        f"Terminal amide O-C-N angle: {angle:.1f}"
    )

    # All independently defined heavy covalent bonds.
    for bond in ref.GetBonds():
        a = bond.GetBeginAtomIdx()
        b = bond.GetEndAtomIdx()
        length = dist(xyz[mapping[a]], xyz[mapping[b]])

        require(
            1.10 <= length <= 2.05,
            f"Heavy bond {a}-{b}: {length:.3f} A"
        )

    # Benzoyl phenyl ring: six aromatic atoms,
    # correct geometry and nearly planar coordinates.
    ring_xyz = np.array([
        xyz[mapping[i]] for i in ring_atoms
    ])

    centered = ring_xyz - ring_xyz.mean(axis=0)
    _, _, vh = np.linalg.svd(centered)
    plane_deviation = float(np.max(np.abs(
        centered @ vh[-1]
    )))

    require(
        plane_deviation < 0.08,
        f"Benzoyl ring not planar: {plane_deviation:.3f} A"
    )

    benz_proxy = Chem.AddHs(
        Chem.MolFromSmiles("NC(=O)c1ccccc1")
    )

    benz_removed = {0} | {
        a.GetIdx()
        for a in benz_proxy.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() == 0
    }

    benz_keep = set(range(
        benz_proxy.GetNumAtoms()
    )) - benz_removed

    require(len(benz_keep) == 13, "Incorrect benzoyl atom count")

    benz, benz_names = check_fragment(
        "NC(=O)c1ccccc1",
        meta["benzoyl_atom_names"],
        meta["benzoyl_bonds"],
        benz_keep,
        index, symbols, 0
    )

    require(
        {
            "BZC", "BZO",
            "BC1", "BC2", "BC3",
            "BC4", "BC5", "BC6",
        }.issubset(set(benz_names.values())),
        "Incomplete benzoyl heavy atoms"
    )

    # Confirm aromatic bonds in the independent fragment.
    require(
        sum(
            b.GetIsAromatic()
            for b in benz.GetBonds()
        ) == 6,
        "Benzoyl aromatic ring mismatch"
    )

    amd_proxy = Chem.AddHs(
        Chem.MolFromSmiles("CC(=O)N")
    )
    amd_keep = {3} | {
        a.GetIdx()
        for a in amd_proxy.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() == 3
    }

    require(len(amd_keep) == 3, "AMD must contain NH2")

    amd, amd_names = check_fragment(
        "CC(=O)N",
        meta["amd_atom_names"],
        meta["amd_bonds"],
        amd_keep,
        index, symbols, last
    )

    require(
        set(amd_names.values()) == {"NT", "HT1", "HT2"},
        "C-terminal NH2 atom names mismatch"
    )

    # Explicit newly added hydrogen bonds.
    for fragment, names, residue in (
        (benz, benz_names, 0),
        (amd, amd_names, last),
    ):
        for bond in fragment.GetBonds():
            a = bond.GetBeginAtomIdx()
            b = bond.GetEndAtomIdx()

            if a not in names or b not in names:
                continue

            is_h = (
                fragment.GetAtomWithIdx(a).GetSymbol() == "H"
                or fragment.GetAtomWithIdx(b).GetSymbol() == "H"
            )

            if not is_h:
                continue

            length = dist(
                xyz[index[(residue, names[a])]],
                xyz[index[(residue, names[b])]]
            )

            require(
                0.70 <= length <= 1.30,
                f"Fragment H bond {names[a]}-"
                f"{names[b]}: {length:.3f} A"
            )

    # N-terminal acylated peptide N should have one H.
    original_n_h = [
        i for i, symbol in enumerate(symbols)
        if symbol == "H"
        and 0.75 <= dist(xyz[i], xyz[n0]) <= 1.20
    ]
    require(
        len(original_n_h) == 1,
        f"N-acyl N hydrogen count: {len(original_n_h)}"
    )

    # Calculate chirality from saved XYZ coordinates.
    stereo = Chem.Mol(ref)
    conformer = Chem.Conformer(
        stereo.GetNumAtoms()
    )

    for i, j in mapping.items():
        conformer.SetAtomPosition(
            i, Point3D(*map(float, xyz[j]))
        )

    stereo.AddConformer(conformer)

    expected_cip = {
        a.GetIdx(): a.GetProp("_CIPCode")
        for a in ref.GetAtoms()
        if a.HasProp("_CIPCode")
    }

    require(
        len(expected_cip) == 15,
        "Unexpected peptide stereocenter count"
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

    for i, expected in expected_cip.items():
        atom = stereo.GetAtomWithIdx(i)
        observed = (
            atom.GetProp("_CIPCode")
            if atom.HasProp("_CIPCode")
            else "UNASSIGNED"
        )

        require(
            observed == expected,
            f"Chirality atom {i}: "
            f"{observed} != {expected}"
        )

    # Original AF3 heavy-atom coordinates unchanged.
    af3 = PDBFixer(filename=str(cif))
    af3_xyz = np.asarray([
        [p.x, p.y, p.z]
        for p in af3.positions.value_in_unit(
            unit.angstrom
        )
    ])

    deviations = []

    for a in af3.topology.atoms():
        if a.element.symbol == "H":
            continue

        if a.residue.index == last and a.name == "OXT":
            continue

        key = (a.residue.index, a.name)
        require(key in index, f"Missing original AF3 atom {key}")

        deviations.append(
            dist(af3_xyz[a.index], xyz[index[key]])
        )

    require(
        max(deviations) < 0.015,
        "AF3 heavy-atom coordinate displacement"
    )
    require(
        meta["af3_heavy_coordinates_preserved"] is True,
        "AF3 preservation metadata mismatch"
    )

    # Independently recompute steric clearances.
    original_heavy = {
        i for i, a in enumerate(ref.GetAtoms())
        if a.GetPDBResidueInfo() is not None
    }

    benz_heavy = [
        index[(0, name)]
        for i, name in benz_names.items()
        if benz.GetAtomWithIdx(i).GetSymbol() != "H"
    ]

    peptide_heavy = [
        mapping[i] for i in original_heavy
    ]

    benz_clearance = min(
        dist(xyz[i], xyz[j])
        for i in benz_heavy
        for j in peptide_heavy
        if j != n0
    )

    terminal_clearance = min(
        dist(xyz[terminal_n], xyz[j])
        for j in peptide_heavy
        if j not in (terminal_c, terminal_o)
    )

    cap_clearance = min(
        dist(xyz[i], xyz[terminal_n])
        for i in benz_heavy
    )

    require(
        min(
            benz_clearance,
            terminal_clearance,
            cap_clearance
        ) >= 1.65,
        "Steric clash between cap and peptide"
    )

    for value, key in (
        (benz_clearance, "benzoyl_peptide_clearance_A"),
        (terminal_clearance, "amd_peptide_clearance_A"),
        (cap_clearance, "cap_to_cap_clearance_A"),
    ):
        require(
            abs(value - meta[key]) < 0.02,
            f"Steric clearance mismatch: {key}"
        )

    print(
        f"PASS {PID} "
        f"q={charge:+d} atoms={len(xyz)} "
        f"BZA_CN={bz_cn:.3f}A "
        f"AMD_CN={amd_cn:.3f}A "
        f"phenyl_planarity={plane_deviation:.3f}A "
        f"stereo={len(expected_cip)}_PASS "
        f"formula={rdMolDescriptors.CalcMolFormula(ref)}"
    )

    print("BZA_AMD1_INDEPENDENT_INPUT_QC: 1/1 PASS")
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
