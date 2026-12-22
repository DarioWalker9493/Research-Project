#!/usr/bin/env python3
"""Independent, read-only QC of A2 Trp-rimantadine R/S candidates.

Connectivity confirmed by Su et al., Bioorg. Chem. 165 (2025) 108990,
Scheme 1 and Section 4.2; DOI 10.1016/j.bioorg.2025.108990.
Rimantadine stereochemistry is unspecified in the source.
"""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Geometry import Point3D

ROOT = Path(__file__).resolve().parents[4]
PID = "dbaasps_24572"
MANIFEST = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
RAW = ROOT / "data/raw/dbaasp/peptides" / f"{PID.upper()}.json"
OUT = ROOT / "data/qm/msa_free/exotic_rim_variants_prepared_v1" / PID

RIM = "CC(N)C12CC3CC(CC(C3)C1)C2"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def distance(a, b):
    return float(np.linalg.norm(a - b))


def reference(label):
    peptide = Chem.RWMol(Chem.MolFromSequence("W"))

    def find(name):
        matched = [
            a for a in peptide.GetAtoms()
            if a.GetPDBResidueInfo()
            and a.GetPDBResidueInfo().GetName().strip() == name
        ]
        require(len(matched) == 1, f"Missing peptide atom {name}")
        return matched[0]

    find("N").SetFormalCharge(+1)
    peptide.RemoveAtom(find("OXT").GetIdx())
    carboxyl_c = find("C").GetIdx()

    rim = Chem.MolFromSmiles(RIM)
    require(
        rdMolDescriptors.CalcMolFormula(rim) == "C12H21N",
        "Incorrect rimantadine formula"
    )

    offset = peptide.GetNumAtoms()
    combined = Chem.RWMol(
        Chem.CombineMols(peptide.GetMol(), rim)
    )

    center = offset + 1
    amide_n = offset + 2

    combined.AddBond(
        carboxyl_c, amide_n, Chem.BondType.SINGLE
    )

    mol = combined.GetMol()
    Chem.SanitizeMol(mol)

    center_atom = mol.GetAtomWithIdx(center)
    center_atom.SetChiralTag(
        Chem.ChiralType.CHI_TETRAHEDRAL_CW
    )
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    if center_atom.GetProp("_CIPCode") != label:
        center_atom.InvertChirality()
        Chem.AssignStereochemistry(
            mol, cleanIt=True, force=True
        )

    require(
        center_atom.GetProp("_CIPCode") == label,
        "Incorrect rimantadine configuration"
    )

    expected_cip = {
        a.GetIdx(): a.GetProp("_CIPCode")
        for a in mol.GetAtoms()
        if a.HasProp("_CIPCode")
    }

    require(
        len(expected_cip) == 2
        and expected_cip[center] == label,
        "Incorrect stereocenter inventory"
    )

    ca = next(
        a for a in mol.GetAtoms()
        if a.GetPDBResidueInfo()
        and a.GetPDBResidueInfo().GetName().strip() == "CA"
    )

    require(
        expected_cip[ca.GetIdx()] == "S",
        "Original L-Trp configuration not preserved"
    )
    require(
        rdMolDescriptors.CalcMolFormula(mol)
        == "C23H32N3O+",
        "Incorrect A2 molecular formula"
    )
    require(
        Chem.GetFormalCharge(mol) == +1,
        "Incorrect formal charge"
    )

    return mol, offset, center, expected_cip


def atom_names(mol, offset):
    names = {}
    hcount = 0
    ccount = 0

    for a in mol.GetAtoms():
        i = a.GetIdx()

        if a.GetSymbol() == "H":
            hcount += 1
            name = f"H{hcount:03d}"
        elif i < offset:
            info = a.GetPDBResidueInfo()
            require(info is not None, "Missing peptide atom identity")
            name = info.GetName().strip()
        elif a.GetSymbol() == "N":
            name = "RN"
        else:
            ccount += 1
            name = f"RC{ccount:02d}"

        names[i] = name

    require(
        len(set(names.values())) == mol.GetNumAtoms(),
        "Duplicate atom names"
    )

    return names


def saved_variant(label):
    folder = OUT / label
    paths = {
        "pdb": folder / f"{PID}_{label}_pH7.4.pdb",
        "xyz": folder / f"{PID}_{label}_pH7.4.xyz",
        "metadata": folder / "metadata.json",
        "charge": folder / "charge.txt",
        "multiplicity": folder / "multiplicity.txt",
        "complete": folder / "_PREP_COMPLETE",
    }

    for path in paths.values():
        require(path.is_file(), f"Missing file: {path}")

    meta = json.loads(paths["metadata"].read_text())

    require(
        sha(paths["xyz"]) == meta["xyz_sha256"],
        f"{label}: XYZ checksum mismatch"
    )

    lines = paths["xyz"].read_text().splitlines()
    require(int(lines[0]) == 59, "Unexpected XYZ atom count")

    entries = [
        x.split() for x in lines[2:] if x.strip()
    ]

    require(len(entries) == 59, "Incomplete XYZ file")

    symbols = [x[0].capitalize() for x in entries]
    xyz = np.array([
        list(map(float, x[1:4])) for x in entries
    ])

    require(
        xyz.shape == (59, 3)
        and np.isfinite(xyz).all(),
        "Invalid XYZ coordinates"
    )

    pdb_rows = []

    for line in paths["pdb"].read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue

        pdb_rows.append((
            line[12:16].strip(),
            line[76:78].strip().capitalize(),
            np.array([
                float(line[k:k+8])
                for k in (30, 38, 46)
            ])
        ))

    require(
        len(pdb_rows) == 59,
        "PDB atom count mismatch"
    )
    require(
        [row[1] for row in pdb_rows] == symbols,
        "PDB/XYZ element mismatch"
    )
    require(
        max(
            distance(row[2], xyz[i])
            for i, row in enumerate(pdb_rows)
        ) < 0.015,
        "PDB/XYZ coordinate discrepancy"
    )

    return (
        meta, symbols, xyz,
        [row[0] for row in pdb_rows],
        paths
    )


def check_variant(label, row):
    ref, offset, center, expected_cip = reference(label)
    explicit = Chem.AddHs(ref)
    names = atom_names(explicit, offset)

    meta, symbols, xyz, saved_names, paths = saved_variant(label)

    require(
        saved_names == [
            names[i] for i in range(explicit.GetNumAtoms())
        ],
        "Saved atom names do not match reference"
    )
    require(
        symbols == [
            a.GetSymbol() for a in explicit.GetAtoms()
        ],
        "Saved atom elements do not match reference"
    )

    expected_counts = Counter(
        a.GetSymbol() for a in explicit.GetAtoms()
    )

    require(
        expected_counts == Counter({
            "C": 23, "H": 32, "N": 3, "O": 1
        }),
        "Reference elemental inventory incorrect"
    )
    require(
        Counter(symbols) == expected_counts
        and meta["atom_counts"] == dict(expected_counts),
        "Saved molecular formula mismatch"
    )

    require(
        meta["peptide_id"] == PID
        and meta["sequence"] == "W"
        and meta["candidate_stereochemistry"] == label
        and meta["peptide_stereochemistry"] == "L_TRP"
        and meta["gnn_split"] == row["gnn_split"],
        "Metadata identity mismatch"
    )

    require(
        meta["formula"] == "C23H32N3O+"
        and meta["charge"] == 1
        and int(paths["charge"].read_text()) == 1
        and int(paths["multiplicity"].read_text()) == 1,
        "Charge, multiplicity or formula mismatch"
    )

    require(
        meta["geometry_source"]
        == "RDKit_ETKDG_MMFF_FULL_REBUILD"
        and meta["af3_heavy_coordinates_preserved"] is False,
        "Geometry provenance mismatch"
    )

    require(
        sha(RAW) == meta["source_raw_sha256"]
        and sha(Path(row["af3_model_cif"]))
        == meta["source_cif_sha256"],
        "Original source checksum mismatch"
    )

    require(
        Chem.MolToSmiles(ref, isomericSmiles=True)
        == meta["reference_smiles"],
        "Reference molecular graph or stereo mismatch"
    )

    require(
        {
            str(i): names[i]
            for i in range(explicit.GetNumAtoms())
        } == meta["atom_names"],
        "Metadata atom-name mismatch"
    )

    expected_bonds = {
        (
            tuple(sorted((
                names[b.GetBeginAtomIdx()],
                names[b.GetEndAtomIdx()]
            ))),
            str(b.GetBondType())
        )
        for b in explicit.GetBonds()
    }

    recorded_bonds = {
        (tuple(sorted((a, b))), bondtype)
        for a, b, bondtype in meta["bonds"]
    }

    require(
        expected_bonds == recorded_bonds
        and len(expected_bonds) == len(meta["bonds"]),
        "Independent full bond topology mismatch"
    )

    for bond in explicit.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()

        length = distance(xyz[i], xyz[j])
        has_h = (
            explicit.GetAtomWithIdx(i).GetSymbol() == "H"
            or explicit.GetAtomWithIdx(j).GetSymbol() == "H"
        )

        low, high = (
            (0.70, 1.35) if has_h else (1.10, 1.95)
        )

        require(
            low <= length <= high,
            f"{label}: {names[i]}-{names[j]} "
            f"has invalid length {length:.3f} A"
        )

    # Explicitly validate the primary chemical question:
    # Trp carbonyl C - rimantadine amino N.
    peptide_c = next(
        a.GetIdx() for a in ref.GetAtoms()
        if a.GetPDBResidueInfo()
        and a.GetPDBResidueInfo().GetName().strip() == "C"
    )

    peptide_o = next(
        a.GetIdx() for a in ref.GetAtoms()
        if a.GetPDBResidueInfo()
        and a.GetPDBResidueInfo().GetName().strip() == "O"
    )

    amide_n = offset + 2

    cn = distance(xyz[peptide_c], xyz[amide_n])
    co = distance(xyz[peptide_c], xyz[peptide_o])

    require(
        1.25 <= cn <= 1.50
        and 1.17 <= co <= 1.34,
        "Incorrect A2 amide geometry"
    )

    require(
        abs(cn - meta["geometry"]["amide_CN_A"]) < 0.02
        and abs(co - meta["geometry"]["amide_CO_A"]) < 0.02,
        "Recorded amide geometry mismatch"
    )

    # Independent stereochemistry assignment from XYZ.
    stereo = Chem.Mol(ref)
    conformer = Chem.Conformer(stereo.GetNumAtoms())

    for i in range(stereo.GetNumAtoms()):
        conformer.SetAtomPosition(
            i, Point3D(*map(float, xyz[i]))
        )

    stereo.RemoveAllConformers()
    stereo.AddConformer(conformer)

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
            f"{label}: stereochemistry mismatch "
            f"at atom {i}: {observed} != {expected}"
        )

    print(
        f"PASS {PID} RIM={label} "
        f"q=+1 atoms=59 "
        f"amide_CN={cn:.3f}A "
        f"amide_CO={co:.3f}A "
        f"stereo=2_PASS "
        f"formula={rdMolDescriptors.CalcMolFormula(ref)}"
    )


def main():
    with MANIFEST.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = [
            r for r in csv.DictReader(f)
            if r["peptide_id"] == PID
        ]

    require(len(rows) == 1, "Frozen cohort ID mismatch")
    row = rows[0]

    require(
        (
            row["sequence"],
            row["n_terminus"],
            row["c_terminus"],
        ) == ("W", "NONE", "RIM"),
        "Frozen terminal chemistry mismatch"
    )

    source = json.loads(RAW.read_text())
    require(
        not source.get("nTerminus")
        and source["cTerminus"]["name"] == "RIM",
        "DBAASP terminal annotation mismatch"
    )

    for label in ("R", "S"):
        check_variant(label, row)

    print("RIM_VARIANTS_INDEPENDENT_INPUT_QC: 2/2 PASS")
    print("SOURCE_CONNECTIVITY: CONFIRMED_SU_ET_AL_2025")
    print("RIM_STEREOCHEMISTRY: UNSPECIFIED_TWO_CANDIDATES")
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
