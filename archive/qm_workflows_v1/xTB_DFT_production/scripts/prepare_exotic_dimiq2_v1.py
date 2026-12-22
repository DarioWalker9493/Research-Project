#!/usr/bin/env python3
"""Prepare C2-DiMIQ glycylamide and L-prolylamide.

Source:
Sidoryk et al., Eur J Med Chem 78 (2014), 304-313.
DOI: 10.1016/j.ejmech.2014.03.060.

The C2 regioisomer is independently anchored against
the registered Boc-Gly-DiMIQ compound InChIKey.

Rebuilds invalid AF3 geometry using RDKit.
No xTB executed. Independent QC pending.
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
MANIFEST = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
OUT = (
    ROOT / "data/qm/msa_free/"
    "exotic_dimiq2_prepared_v1"
)

TARGETS = {
    "dbaasps_7775": {
        "sequence": "G",
        "expected_formula": "C19H19N4O+",
        "expected_atoms": 43,
        "expected_cip": {},
    },
    "dbaasps_7776": {
        "sequence": "P",
        "expected_formula": "C22H23N4O+",
        "expected_atoms": 50,
        "expected_cip": {"CA": "S"},
    },
}

# Verified parent DiMIQ structure.
DIMIQ_SMILES = "Cc1c2c3ccccc3nc2n(C)c2ccccc12"

# The independently identified C2 site in this exact
# parent SMILES atom order (zero-based index).
DIMIQ_C2_INDEX = 16

BOC_GLY_FRAGMENT = "CC(C)(C)OC(=O)NCC(=O)N"
BOC_GLY_REGISTRY_INCHIKEY = "ZORWVQNVCHAJJI-UHFFFAOYSA-N"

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


def find_atom(molecule, name):
    matches = [
        atom for atom in molecule.GetAtoms()
        if atom.GetPDBResidueInfo()
        and atom.GetPDBResidueInfo().GetName().strip() == name
    ]
    require(len(matches) == 1, f"Missing peptide atom {name}")
    return matches[0]


def validate_regiochemistry():
    core = Chem.MolFromSmiles(DIMIQ_SMILES)
    fragment = Chem.MolFromSmiles(BOC_GLY_FRAGMENT)

    require(
        rdMolDescriptors.CalcMolFormula(core) == "C17H14N2",
        "Incorrect DiMIQ parent formula"
    )

    require(
        core.GetAtomWithIdx(DIMIQ_C2_INDEX).GetSymbol() == "C"
        and core.GetAtomWithIdx(DIMIQ_C2_INDEX).GetIsAromatic(),
        "Invalid C2 aromatic carbon"
    )

    require(
        fragment.GetAtomWithIdx(11).GetSymbol() == "N",
        "Boc-Gly fragment amide N index changed"
    )

    matched_sites = []

    for atom in core.GetAtoms():
        if not (
            atom.GetSymbol() == "C"
            and atom.GetIsAromatic()
            and atom.GetTotalNumHs() == 1
        ):
            continue

        candidate = Chem.RWMol(
            Chem.CombineMols(core, fragment)
        )

        candidate.AddBond(
            atom.GetIdx(),
            core.GetNumAtoms() + 11,
            Chem.BondType.SINGLE,
        )

        candidate = candidate.GetMol()
        Chem.SanitizeMol(candidate)

        key = Chem.MolToInchiKey(candidate)

        if key == BOC_GLY_REGISTRY_INCHIKEY:
            matched_sites.append(atom.GetIdx())

    require(
        matched_sites == [DIMIQ_C2_INDEX],
        f"DiMIQ C2 assignment not unique: {matched_sites}"
    )

    print(
        "DIMIQ_C2_REGIOCHEMISTRY_VERIFIED "
        f"atom_index={DIMIQ_C2_INDEX}"
    )

    return core


def build_molecule(sequence, core):
    peptide = Chem.RWMol(
        Chem.MolFromSequence(sequence)
    )

    peptide.RemoveAtom(
        find_atom(peptide, "OXT").GetIdx()
    )

    peptide_n = find_atom(peptide, "N")
    peptide_n.SetFormalCharge(+1)

    carbonyl_c = find_atom(peptide, "C").GetIdx()
    offset = peptide.GetNumAtoms()

    rw = Chem.RWMol(
        Chem.CombineMols(peptide.GetMol(), core)
    )

    linker_n = rw.AddAtom(Chem.Atom("N"))
    aromatic_c = offset + DIMIQ_C2_INDEX

    # Peptide-C(=O)-NH-DiMIQ(C2)
    rw.AddBond(
        carbonyl_c, linker_n,
        Chem.BondType.SINGLE
    )
    rw.AddBond(
        linker_n, aromatic_c,
        Chem.BondType.SINGLE
    )

    molecule = rw.GetMol()
    Chem.SanitizeMol(molecule)

    Chem.AssignStereochemistry(
        molecule, cleanIt=True, force=True
    )

    require(
        Chem.GetFormalCharge(molecule) == +1,
        "Unexpected molecular charge"
    )

    require(
        molecule.GetAtomWithIdx(linker_n).GetTotalNumHs()
        == 1,
        "Linker must be a secondary amide"
    )

    return molecule, offset, carbonyl_c, linker_n


def optimize(molecule):
    mol = Chem.AddHs(molecule)

    require(
        AllChem.MMFFHasAllMoleculeParams(mol),
        "Missing MMFF parameters"
    )

    params = AllChem.ETKDGv3()
    params.randomSeed = 20261101
    params.numThreads = 2

    conformers = list(AllChem.EmbedMultipleConfs(
        mol, numConfs=32, params=params
    ))

    require(
        len(conformers) >= 8,
        "Insufficient RDKit conformers"
    )

    results = AllChem.MMFFOptimizeMoleculeConfs(
        mol, maxIters=1000, numThreads=2
    )

    valid = [
        (float(energy), cid)
        for cid, (status, energy)
        in zip(conformers, results)
        if status == 0
    ]

    require(
        valid,
        "No converged MMFF conformer"
    )

    energy, selected = min(valid)

    conf = mol.GetConformer(selected)
    xyz = np.asarray([
        list(conf.GetAtomPosition(i))
        for i in range(mol.GetNumAtoms())
    ])

    require(
        np.isfinite(xyz).all(),
        "Nonfinite coordinates"
    )

    return mol, xyz, selected, energy, len(conformers)


def validate_xyz(mol, xyz, expected_cip):
    for bond in mol.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()

        length = float(np.linalg.norm(
            xyz[i] - xyz[j]
        ))

        hydrogen = (
            mol.GetAtomWithIdx(i).GetSymbol() == "H"
            or mol.GetAtomWithIdx(j).GetSymbol() == "H"
        )

        low, high = (
            (0.70, 1.35) if hydrogen
            else (1.10, 1.95)
        )

        require(
            low <= length <= high,
            f"Invalid bond {i}-{j}: {length:.3f} A"
        )

    stereo = Chem.RemoveHs(Chem.Mol(mol))
    stereo.RemoveAllConformers()

    conformer = Chem.Conformer(
        stereo.GetNumAtoms()
    )

    for i in range(stereo.GetNumAtoms()):
        conformer.SetAtomPosition(
            i, Point3D(*map(float, xyz[i]))
        )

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

    cip = {}

    for name, expected in expected_cip.items():
        atom = find_atom(stereo, name)

        observed = (
            atom.GetProp("_CIPCode")
            if atom.HasProp("_CIPCode")
            else "UNASSIGNED"
        )

        require(
            observed == expected,
            f"{name} CIP: {observed} != {expected}"
        )

        cip[name] = observed

    return cip


def prepare(row, core):
    pid = row["peptide_id"]
    config = TARGETS[pid]
    sequence = config["sequence"]

    target = OUT / pid
    require(
        not target.exists(),
        f"Output already exists: {target}"
    )

    raw_file = (
        ROOT / "data/raw/dbaasp/peptides"
        / f"{pid.upper()}.json"
    )
    cif = Path(row["af3_model_cif"])

    require(
        raw_file.is_file() and cif.is_file(),
        f"Missing original source: {pid}"
    )

    raw = json.loads(raw_file.read_text())

    require(
        not raw.get("nTerminus")
        and raw["cTerminus"]["name"] == "DiMIQ",
        f"Original terminal chemistry mismatch: {pid}"
    )

    for key in (
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
        "unusualAminoAcids",
    ):
        require(
            not raw.get(key),
            f"{pid}: unexpected {key}"
        )

    molecule, offset, carbonyl_c, linker_n = (
        build_molecule(sequence, core)
    )

    require(
        rdMolDescriptors.CalcMolFormula(molecule)
        == config["expected_formula"],
        f"Unexpected molecular formula: {pid}"
    )

    mol, xyz, selected, energy, embedded = optimize(
        molecule
    )

    require(
        mol.GetNumAtoms() == config["expected_atoms"],
        f"Unexpected atom count: {pid}"
    )

    cip = validate_xyz(
        mol, xyz, config["expected_cip"]
    )

    carbonyl_o = find_atom(mol, "O").GetIdx()

    cn = float(np.linalg.norm(
        xyz[carbonyl_c] - xyz[linker_n]
    ))
    co = float(np.linalg.norm(
        xyz[carbonyl_c] - xyz[carbonyl_o]
    ))
    aryl_n = float(np.linalg.norm(
        xyz[linker_n]
        - xyz[offset + DIMIQ_C2_INDEX]
    ))

    require(
        1.25 <= cn <= 1.50
        and 1.17 <= co <= 1.34
        and 1.30 <= aryl_n <= 1.55,
        f"Incorrect C-terminal amide geometry: {pid}"
    )

    charge = Chem.GetFormalCharge(mol)

    electrons = sum(
        atom.GetAtomicNum()
        for atom in mol.GetAtoms()
    ) - charge

    require(
        electrons % 2 == 0,
        "Unexpected electron parity"
    )

    top = Topology()
    chain = top.addChain("A")

    residue_name = (
        "GLY" if sequence == "G" else "PRO"
    )
    residue = top.addResidue(
        residue_name, chain, id="1"
    )

    names = {}
    mapping = {}
    hcount = 0

    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        symbol = atom.GetSymbol()

        if symbol == "H":
            hcount += 1
            name = f"H{hcount:03d}"
        elif i < offset:
            info = atom.GetPDBResidueInfo()
            require(
                info is not None,
                "Missing peptide atom identity"
            )
            name = info.GetName().strip()
        elif i < offset + core.GetNumAtoms():
            name = f"D{i - offset + 1:02d}"
        else:
            name = "LN"

        require(
            name not in names.values(),
            f"Duplicate atom name: {name}"
        )

        names[i] = name

        mapping[i] = top.addAtom(
            name, ELEMENTS[symbol], residue
        )

    bonds = []

    for bond in mol.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()

        top.addBond(mapping[i], mapping[j])

        bonds.append([
            names[i],
            names[j],
            str(bond.GetBondType()),
        ])

    require(
        len(list(top.atoms())) == len(xyz),
        "Topology atom count mismatch"
    )

    target.mkdir(parents=True, exist_ok=False)

    pdb = target / f"{pid}_pH7.4.pdb"
    xyz_file = target / f"{pid}_pH7.4.xyz"

    coordinates = unit.Quantity(
        [Vec3(*(point / 10)) for point in xyz],
        unit.nanometer
    )

    with pdb.open("x") as f:
        PDBFile.writeFile(
            top, coordinates, f, keepIds=True
        )

    with xyz_file.open("x") as f:
        f.write(f"{len(xyz)}\n")
        f.write(
            f"{pid} charge=+1 multiplicity=1\n"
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

    metadata = {
        "peptide_id": pid,
        "sequence": sequence,
        "gnn_split": row["gnn_split"],
        "n_terminus": "NONE",
        "c_terminus": "DiMIQ",
        "chemistry": (
            f"{sequence}-C(=O)-NH-DiMIQ(C2)"
        ),
        "dimiq_position": 2,
        "dimiq_attachment_atom_index": DIMIQ_C2_INDEX,
        "dimiq_smiles": DIMIQ_SMILES,
        "regiochemistry_benchmark_inchikey":
            BOC_GLY_REGISTRY_INCHIKEY,
        "regiochemistry_status": "C2_REGISTRY_MATCH_VERIFIED",
        "source_article_doi": "10.1016/j.ejmech.2014.03.060",
        "geometry_source": "RDKit_ETKDG_MMFF_FULL_REBUILD",
        "af3_heavy_coordinates_preserved": False,
        "af3_geometry_status": "ORIGINAL_UNUSABLE",
        "charge": charge,
        "multiplicity": 1,
        "pH_assumption": 7.4,
        "protonation_assumption": (
            "Free N-terminal amino group +1; "
            "DiMIQ ring nitrogens neutral. "
            "Alternative ring protonation not yet evaluated."
        ),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "atom_counts": dict(Counter(
            a.GetSymbol() for a in mol.GetAtoms()
        )),
        "source_cif_sha256": sha(cif),
        "source_raw_sha256": sha(raw_file),
        "xyz_sha256": sha(xyz_file),
        "reference_smiles": Chem.MolToSmiles(
            Chem.RemoveHs(mol), isomericSmiles=True
        ),
        "atom_names": {
            str(i): names[i] for i in names
        },
        "bonds": bonds,
        "amide_CN_A": cn,
        "amide_CO_A": co,
        "aryl_N_A": aryl_n,
        "observed_cip": cip,
        "conformer_id": int(selected),
        "conformers_embedded": embedded,
        "mmff_energy_kcal_mol": energy,
        "status": "STRUCTURE_CANDIDATE_INDEPENDENT_QC_PENDING",
        "no_xtb_executed": True,
    }

    (target / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )
    (target / "_PREP_COMPLETE").touch()

    print(
        f"PREPARED {pid} "
        f"q={charge:+d} atoms={len(xyz)} "
        f"C_amide_N={cn:.3f}A "
        f"Ar_C2_N={aryl_n:.3f}A "
        f"stereo={cip}"
    )


def main():
    with MANIFEST.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = [
            row for row in csv.DictReader(f)
            if row["peptide_id"] in TARGETS
        ]

    require(
        len(rows) == 2
        and {r["peptide_id"] for r in rows} == set(TARGETS),
        "Frozen DiMIQ cohort mismatch"
    )

    for row in rows:
        require(
            row["sequence"]
            == TARGETS[row["peptide_id"]]["sequence"]
            and row["n_terminus"] == "NONE"
            and row["c_terminus"] == "DiMIQ",
            "Unexpected frozen modification"
        )

        require(
            not (OUT / row["peptide_id"]).exists(),
            "Output already exists"
        )

    core = validate_regiochemistry()

    for row in sorted(rows, key=lambda r: r["peptide_id"]):
        prepare(row, core)

    print("DIMIQ2_PREPARATION_COMPLETED")
    print("INDEPENDENT_QC_PENDING")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
