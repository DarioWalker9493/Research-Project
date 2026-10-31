#!/usr/bin/env python3
"""Prepare both stereochemical candidates of Trp-rimantadine.

Fully rebuild invalid AF3 geometry with RDKit ETKDG/MMFF.
C-terminal amide connectivity remains provisional.
No xTB is executed and no candidate is marked QM eligible.
"""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from rdkit.Geometry import Point3D
from openmm import Vec3, unit
from openmm.app import PDBFile, Topology, element

ROOT = Path(__file__).resolve().parents[4]
PID = "dbaasps_24572"
SEQ = "W"

COHORT = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
RAW = ROOT / "data/raw/dbaasp/peptides" / f"{PID.upper()}.json"
OUT = ROOT / "data/qm/msa_free/exotic_rim_variants_prepared_v1" / PID

RIM = "CC(N)C12CC3CC(CC(C3)C1)C2"
ELEMENTS = {
    "C": element.carbon,
    "H": element.hydrogen,
    "N": element.nitrogen,
    "O": element.oxygen,
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def named_atom(mol, name):
    found = [
        a for a in mol.GetAtoms()
        if a.GetPDBResidueInfo()
        and a.GetPDBResidueInfo().GetName().strip() == name
    ]
    require(len(found) == 1, f"Missing reference atom: {name}")
    return found[0]


def build():
    rw = Chem.RWMol(Chem.MolFromSequence(SEQ))
    named_atom(rw, "N").SetFormalCharge(+1)

    terminal_c = named_atom(rw, "C").GetIdx()
    rw.RemoveAtom(named_atom(rw, "OXT").GetIdx())

    rim = Chem.MolFromSmiles(RIM)
    require(
        rdMolDescriptors.CalcMolFormula(rim) == "C12H21N",
        "Rimantadine formula mismatch"
    )

    offset = rw.GetNumAtoms()
    combined = Chem.RWMol(
        Chem.CombineMols(rw.GetMol(), rim)
    )

    rim_center = offset + 1
    rim_n = offset + 2

    require(
        combined.GetAtomWithIdx(rim_n).GetSymbol() == "N",
        "Rimantadine amino-group mapping changed"
    )

    combined.AddBond(
        terminal_c, rim_n, Chem.BondType.SINGLE
    )

    mol = combined.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    require(
        named_atom(mol, "CA").GetProp("_CIPCode") == "S",
        "Expected L-tryptophan"
    )
    require(
        rdMolDescriptors.CalcMolFormula(mol)
        == "C23H32N3O+",
        "Reference formula mismatch"
    )

    return mol, offset, terminal_c, rim_center, rim_n


def xyz_of(mol, cid):
    conformer = mol.GetConformer(cid)
    return np.asarray([
        list(conformer.GetAtomPosition(i))
        for i in range(mol.GetNumAtoms())
    ])


def geometry_cip(mol, xyz, center):
    check = Chem.RemoveHs(Chem.Mol(mol))
    check.RemoveAllConformers()

    conf = Chem.Conformer(check.GetNumAtoms())
    for i in range(check.GetNumAtoms()):
        conf.SetAtomPosition(
            i, Point3D(*map(float, xyz[i]))
        )
    check.AddConformer(conf)

    for atom in check.GetAtoms():
        atom.SetChiralTag(
            Chem.ChiralType.CHI_UNSPECIFIED
        )

    Chem.AssignAtomChiralTagsFromStructure(
        check, replaceExistingTags=True
    )
    Chem.AssignStereochemistry(
        check, cleanIt=True, force=True
    )

    ca = named_atom(check, "CA")
    rim_atom = check.GetAtomWithIdx(center)

    require(
        ca.HasProp("_CIPCode")
        and ca.GetProp("_CIPCode") == "S",
        "L-Trp stereochemistry changed"
    )
    require(
        rim_atom.HasProp("_CIPCode"),
        "Rimantadine chirality unresolved"
    )

    return rim_atom.GetProp("_CIPCode")


def prepare_variant(base, offset, terminal_c, center, rim_n, tag):
    mol = Chem.Mol(base)
    mol.GetAtomWithIdx(center).SetChiralTag(tag)

    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    label = mol.GetAtomWithIdx(center).GetProp("_CIPCode")
    require(label in ("R", "S"), "Invalid rimantadine CIP")

    mol = Chem.AddHs(mol)

    parameters = AllChem.ETKDGv3()
    parameters.randomSeed = 20261101
    parameters.numThreads = 2

    conformers = list(AllChem.EmbedMultipleConfs(
        mol, numConfs=32, params=parameters
    ))

    require(
        len(conformers) >= 8,
        f"{label}: insufficient embedded conformers"
    )

    results = AllChem.MMFFOptimizeMoleculeConfs(
        mol,
        maxIters=1000,
        numThreads=2
    )

    valid = [
        (float(energy), cid)
        for cid, (status, energy)
        in zip(conformers, results)
        if status == 0
    ]
    require(valid, f"{label}: no converged conformers")

    energy, cid = min(valid)
    xyz = xyz_of(mol, cid)

    require(
        len(xyz) == mol.GetNumAtoms() == 59
        and np.isfinite(xyz).all(),
        f"{label}: invalid XYZ"
    )

    for bond in mol.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()

        distance = float(np.linalg.norm(xyz[i] - xyz[j]))
        hydrogen = (
            mol.GetAtomWithIdx(i).GetSymbol() == "H"
            or mol.GetAtomWithIdx(j).GetSymbol() == "H"
        )

        low, high = (
            (0.70, 1.35)
            if hydrogen else (1.10, 1.95)
        )

        require(
            low <= distance <= high,
            f"{label}: bond {i}-{j} = {distance:.3f} A"
        )

    observed = geometry_cip(mol, xyz, center)

    require(
        observed == label,
        f"{label}: stereochemistry inverted: {observed}"
    )

    cn = float(np.linalg.norm(
        xyz[terminal_c] - xyz[rim_n]
    ))
    carbonyl = named_atom(mol, "O").GetIdx()
    co = float(np.linalg.norm(
        xyz[terminal_c] - xyz[carbonyl]
    ))

    require(
        1.25 <= cn <= 1.50
        and 1.17 <= co <= 1.34,
        f"{label}: incorrect amide geometry"
    )

    return label, mol, xyz, {
        "amide_CN_A": cn,
        "amide_CO_A": co,
        "conformer_id": int(cid),
        "conformer_energy_kcal_mol": energy,
        "embedded_conformers": len(conformers),
    }


def save(label, mol, xyz, offset, details, source):
    target = OUT / label
    require(not target.exists(), f"Output already exists: {target}")

    top = Topology()
    chain = top.addChain("A")
    residue = top.addResidue("TRP", chain, id="1")

    mapping = {}
    names = {}
    hnumber = 0
    cnumber = 0

    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        symbol = atom.GetSymbol()

        if symbol == "H":
            hnumber += 1
            name = f"H{hnumber:03d}"
        elif idx < offset:
            info = atom.GetPDBResidueInfo()
            require(info is not None, "Missing peptide identity")
            name = info.GetName().strip()
        elif symbol == "N":
            name = "RN"
        else:
            cnumber += 1
            name = f"RC{cnumber:02d}"

        require(
            name not in names.values(),
            f"Duplicate atom name: {name}"
        )

        names[idx] = name
        mapping[idx] = top.addAtom(
            name, ELEMENTS[symbol], residue
        )

    bonds = []
    for bond in mol.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()

        top.addBond(mapping[i], mapping[j])
        bonds.append([
            names[i], names[j], str(bond.GetBondType())
        ])

    require(
        len(list(top.atoms())) == len(xyz) == 59,
        "Incorrect atom inventory"
    )

    charge = Chem.GetFormalCharge(mol)
    require(charge == 1, "Invalid charge")

    electrons = sum(
        a.GetAtomicNum() for a in mol.GetAtoms()
    ) - charge
    require(electrons % 2 == 0, "Invalid electron parity")

    target.mkdir(parents=True, exist_ok=False)

    pdb = target / f"{PID}_{label}_pH7.4.pdb"
    xyz_file = target / f"{PID}_{label}_pH7.4.xyz"

    positions = unit.Quantity(
        [Vec3(*(point / 10)) for point in xyz],
        unit.nanometer
    )

    with pdb.open("x") as f:
        PDBFile.writeFile(top, positions, f, keepIds=True)

    with xyz_file.open("x") as f:
        f.write("59\n")
        f.write(
            f"{PID} RIM={label} charge=+1 multiplicity=1\n"
        )

        for atom, point in zip(mol.GetAtoms(), xyz):
            f.write(
                f"{atom.GetSymbol():2s} "
                f"{point[0]:16.8f} "
                f"{point[1]:16.8f} "
                f"{point[2]:16.8f}\n"
            )

    (target / "charge.txt").write_text("1\n")
    (target / "multiplicity.txt").write_text("1\n")

    meta = {
        "peptide_id": PID,
        "sequence": SEQ,
        "gnn_split": source["gnn_split"],
        "n_terminus": "NONE",
        "c_terminus": "RIM",
        "candidate_stereochemistry": label,
        "peptide_stereochemistry": "L_TRP",
        "rimantadine_stereochemistry_source": "UNSPECIFIED",
        "attachment_model": (
            "Trp-C(=O)-NH-CH(CH3)-adamantane"
        ),
        "attachment_confirmation": "PENDING",
        "geometry_source": "RDKit_ETKDG_MMFF_FULL_REBUILD",
        "af3_heavy_coordinates_preserved": False,
        "original_af3_geometry": "INVALID_N_CA_0.440_A",
        "charge": charge,
        "multiplicity": 1,
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "atom_counts": dict(Counter(
            a.GetSymbol() for a in mol.GetAtoms()
        )),
        "source_cif_sha256": sha(Path(source["af3_model_cif"])),
        "source_raw_sha256": sha(RAW),
        "xyz_sha256": sha(xyz_file),
        "atom_names": {
            str(i): names[i] for i in names
        },
        "bonds": bonds,
        "reference_smiles": Chem.MolToSmiles(
            Chem.RemoveHs(mol), isomericSmiles=True
        ),
        "geometry": details,
        "status": "PROVISIONAL_INDEPENDENT_QC_PENDING",
        "no_xtb_executed": True,
    }

    (target / "metadata.json").write_text(
        json.dumps(meta, indent=2) + "\n"
    )
    (target / "_PREP_COMPLETE").touch()

    print(
        f"PREPARED {PID} RIM={label} "
        f"q=+1 atoms=59 "
        f"amide_CN={details['amide_CN_A']:.3f}A "
        f"amide_CO={details['amide_CO_A']:.3f}A"
    )


def main():
    with COHORT.open(newline="", encoding="utf-8-sig") as f:
        matching = [
            r for r in csv.DictReader(f)
            if r["peptide_id"] == PID
        ]

    require(len(matching) == 1, "Cohort ID mismatch")
    row = matching[0]

    require(
        (
            row["sequence"], row["n_terminus"],
            row["c_terminus"]
        ) == (SEQ, "NONE", "RIM"),
        "Unexpected cohort annotation"
    )

    require(
        Path(row["af3_model_cif"]).is_file()
        and RAW.is_file(),
        "Source file missing"
    )

    require(
        not OUT.exists(),
        f"Candidate directory already exists: {OUT}"
    )

    raw = json.loads(RAW.read_text())
    require(
        not raw.get("nTerminus")
        and raw["cTerminus"]["name"] == "RIM",
        "Original source annotation mismatch"
    )

    for key in (
        "intrachainBonds", "interchainBonds",
        "coordinationBonds", "unusualAminoAcids"
    ):
        require(
            not raw.get(key),
            f"Unexpected source chemistry: {key}"
        )

    base, offset, terminal_c, center, rim_n = build()

    variants = [
        prepare_variant(
            base, offset, terminal_c, center, rim_n, tag
        )
        for tag in (
            Chem.ChiralType.CHI_TETRAHEDRAL_CW,
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW
        )
    ]

    require(
        {v[0] for v in variants} == {"R", "S"},
        "Both rimantadine configurations required"
    )

    for label, mol, xyz, details in variants:
        save(label, mol, xyz, offset, details, row)

    print("RIM_VARIANTS_PREPARATION_COMPLETED")
    print("INDEPENDENT_QC_PENDING")
    print("SOURCE_CONNECTIVITY_CONFIRMATION_PENDING")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
