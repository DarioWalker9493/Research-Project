#!/usr/bin/env python3
"""Independent read-only QC of C2-DiMIQ Gly/Pro candidates."""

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
COHORT = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
OUT = ROOT / "data/qm/msa_free/exotic_dimiq2_prepared_v1"

CORE_SMILES = "Cc1c2c3ccccc3nc2n(C)c2ccccc12"
BOC_GLY_SMILES = "CC(C)(C)OC(=O)NCC(=O)N"
REGISTRY_KEY = "ZORWVQNVCHAJJI-UHFFFAOYSA-N"

CASES = {
    "dbaasps_7775": ("G", "C19H19N4O+", 43, {}),
    "dbaasps_7776": ("P", "C22H23N4O+", 50, {"CA": "S"}),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def distance(a, b):
    return float(np.linalg.norm(a - b))


def named(mol, name):
    matches = [
        atom for atom in mol.GetAtoms()
        if atom.GetPDBResidueInfo()
        and atom.GetPDBResidueInfo().GetName().strip() == name
    ]
    require(len(matches) == 1, f"Missing peptide atom {name}")
    return matches[0]


def establish_c2():
    """Identify correct C2 position independently using registry InChIKey."""
    core = Chem.MolFromSmiles(CORE_SMILES)
    boc = Chem.MolFromSmiles(BOC_GLY_SMILES)

    require(
        rdMolDescriptors.CalcMolFormula(core) == "C17H14N2",
        "Incorrect DiMIQ core"
    )

    require(
        boc.GetAtomWithIdx(11).GetSymbol() == "N",
        "Incorrect Boc-Gly reference atom"
    )

    matches = []

    for atom in core.GetAtoms():
        if not (
            atom.GetIsAromatic()
            and atom.GetSymbol() == "C"
            and atom.GetTotalNumHs() == 1
        ):
            continue

        rw = Chem.RWMol(Chem.CombineMols(core, boc))
        rw.AddBond(
            atom.GetIdx(),
            core.GetNumAtoms() + 11,
            Chem.BondType.SINGLE
        )

        candidate = rw.GetMol()
        Chem.SanitizeMol(candidate)

        if Chem.MolToInchiKey(candidate) == REGISTRY_KEY:
            matches.append(atom.GetIdx())

    require(
        matches == [16],
        f"C2 regioisomer not uniquely confirmed: {matches}"
    )

    return core, matches[0]


def reference(sequence, core, c2):
    """Build a charged peptide-to-C2-DiMIQ amide graph independently."""
    peptide = Chem.RWMol(Chem.MolFromSequence(sequence))

    peptide.RemoveAtom(named(peptide, "OXT").GetIdx())
    named(peptide, "N").SetFormalCharge(+1)

    peptide_c = named(peptide, "C").GetIdx()
    offset = peptide.GetNumAtoms()

    rw = Chem.RWMol(
        Chem.CombineMols(peptide.GetMol(), core)
    )

    linker_n = rw.AddAtom(Chem.Atom("N"))

    rw.AddBond(
        peptide_c, linker_n, Chem.BondType.SINGLE
    )
    rw.AddBond(
        linker_n, offset + c2, Chem.BondType.SINGLE
    )

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    amide = mol.GetAtomWithIdx(linker_n)
    aromatic = mol.GetAtomWithIdx(offset + c2)

    require(
        amide.GetDegree() == 2
        and amide.GetFormalCharge() == 0
        and amide.GetTotalNumHs() == 1,
        "Incorrect secondary amide nitrogen"
    )

    require(
        aromatic.GetIsAromatic()
        and aromatic.GetDegree() == 3,
        "Incorrect aromatic C2 substitution"
    )

    require(
        Chem.GetFormalCharge(mol) == 1,
        "Incorrect reference charge"
    )

    return mol, offset, linker_n


def expected_names(explicit, offset, core_size):
    result = {}
    h = 0

    for atom in explicit.GetAtoms():
        i = atom.GetIdx()

        if atom.GetSymbol() == "H":
            h += 1
            name = f"H{h:03d}"
        elif i < offset:
            info = atom.GetPDBResidueInfo()
            require(info is not None, "Peptide identity missing")
            name = info.GetName().strip()
        elif i < offset + core_size:
            name = f"D{i - offset + 1:02d}"
        else:
            name = "LN"

        result[i] = name

    require(
        len(result) == len(set(result.values())),
        "Duplicate reference atom names"
    )
    return result


def load_saved(pid):
    folder = OUT / pid
    pdb = folder / f"{pid}_pH7.4.pdb"
    xyz_path = folder / f"{pid}_pH7.4.xyz"

    paths = (
        pdb, xyz_path, folder / "metadata.json",
        folder / "charge.txt",
        folder / "multiplicity.txt",
        folder / "_PREP_COMPLETE"
    )

    for path in paths:
        require(path.is_file(), f"Missing file: {path}")

    meta = json.loads((folder / "metadata.json").read_text())

    require(
        sha(xyz_path) == meta["xyz_sha256"],
        f"{pid}: XYZ checksum mismatch"
    )

    lines = xyz_path.read_text().splitlines()
    entries = [r.split() for r in lines[2:] if r.strip()]
    natoms = int(lines[0])

    require(
        natoms == len(entries),
        f"{pid}: XYZ count mismatch"
    )

    symbols = [r[0].capitalize() for r in entries]
    xyz = np.asarray([
        list(map(float, r[1:4]))
        for r in entries
    ])

    require(
        xyz.shape == (natoms, 3)
        and np.isfinite(xyz).all(),
        "Invalid coordinates"
    )

    pdb_rows = []

    for line in pdb.read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue

        pdb_rows.append((
            line[12:16].strip(),
            line[76:78].strip().capitalize(),
            np.asarray([
                float(line[i:i+8])
                for i in (30, 38, 46)
            ])
        ))

    require(
        len(pdb_rows) == natoms,
        "PDB/XYZ atom count mismatch"
    )

    require(
        [r[1] for r in pdb_rows] == symbols,
        "PDB/XYZ elements differ"
    )

    require(
        max(
            distance(r[2], xyz[i])
            for i, r in enumerate(pdb_rows)
        ) < 0.015,
        "PDB/XYZ coordinates differ"
    )

    return (
        meta,
        symbols,
        xyz,
        [r[0] for r in pdb_rows],
        folder
    )


def check_one(pid, row, core, c2):
    sequence, formula, natoms, expected_stereo = CASES[pid]

    raw = (
        ROOT / "data/raw/dbaasp/peptides"
        / f"{pid.upper()}.json"
    )
    cif = Path(row["af3_model_cif"])

    source = json.loads(raw.read_text())

    require(
        not source.get("nTerminus")
        and source["cTerminus"]["name"] == "DiMIQ",
        "Incorrect original chemistry"
    )

    for key in (
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
        "unusualAminoAcids"
    ):
        require(
            not source.get(key),
            f"Unexpected source chemistry {key}"
        )

    ref, offset, linker_n = reference(sequence, core, c2)
    explicit = Chem.AddHs(ref)

    require(
        rdMolDescriptors.CalcMolFormula(ref) == formula
        and explicit.GetNumAtoms() == natoms,
        f"{pid}: independent formula mismatch"
    )

    names = expected_names(
        explicit, offset, core.GetNumAtoms()
    )

    meta, symbols, xyz, pdb_names, folder = load_saved(pid)

    require(
        len(xyz) == natoms,
        f"{pid}: incorrect atom count"
    )

    require(
        pdb_names == [
            names[i] for i in range(natoms)
        ],
        f"{pid}: atom names differ"
    )
    require(
        symbols == [
            a.GetSymbol() for a in explicit.GetAtoms()
        ],
        f"{pid}: atom elements differ"
    )

    expected_counts = Counter(
        a.GetSymbol() for a in explicit.GetAtoms()
    )

    require(
        Counter(symbols) == expected_counts
        and meta["atom_counts"] == dict(expected_counts),
        f"{pid}: elemental composition mismatch"
    )

    require(
        meta["peptide_id"] == pid
        and meta["sequence"] == sequence
        and meta["gnn_split"] == row["gnn_split"]
        and meta["n_terminus"] == "NONE"
        and meta["c_terminus"] == "DiMIQ",
        f"{pid}: metadata identity mismatch"
    )

    require(
        meta["dimiq_position"] == 2
        and meta["dimiq_attachment_atom_index"] == c2
        and meta["regiochemistry_benchmark_inchikey"] == REGISTRY_KEY
        and meta["regiochemistry_status"] == "C2_REGISTRY_MATCH_VERIFIED",
        f"{pid}: regiochemistry metadata mismatch"
    )

    require(
        meta["dimiq_smiles"] == CORE_SMILES
        and meta["source_article_doi"]
        == "10.1016/j.ejmech.2014.03.060",
        "Incorrect structure-source annotation"
    )

    require(
        sha(raw) == meta["source_raw_sha256"]
        and sha(cif) == meta["source_cif_sha256"],
        f"{pid}: source provenance mismatch"
    )

    require(
        meta["reference_smiles"]
        == Chem.MolToSmiles(ref, isomericSmiles=True),
        f"{pid}: molecular graph does not match"
    )

    require(
        meta["atom_names"]
        == {str(i): names[i] for i in range(natoms)},
        f"{pid}: atom inventory metadata mismatch"
    )

    require(
        meta["formula"] == formula
        and meta["charge"]
        == int((folder / "charge.txt").read_text()) == 1
        and meta["multiplicity"]
        == int((folder / "multiplicity.txt").read_text()) == 1,
        f"{pid}: charge or multiplicity mismatch"
    )

    require(
        meta["geometry_source"]
        == "RDKit_ETKDG_MMFF_FULL_REBUILD"
        and meta["af3_heavy_coordinates_preserved"] is False
        and meta["af3_geometry_status"] == "ORIGINAL_UNUSABLE",
        "Incorrect geometry-source provenance"
    )

    require(
        meta["no_xtb_executed"] is True
        and meta["status"]
        == "STRUCTURE_CANDIDATE_INDEPENDENT_QC_PENDING",
        "Unexpected candidate status"
    )

    # Compare exact atom connectivity first. Aromatic bonds
    # may be serialized in either aromatic or Kekule form.
    expected_bond_map = {
        tuple(sorted((
            names[b.GetBeginAtomIdx()],
            names[b.GetEndAtomIdx()]
        ))): str(b.GetBondType())
        for b in explicit.GetBonds()
    }

    saved_bond_map = {
        tuple(sorted((a, b))): kind
        for a, b, kind in meta["bonds"]
    }

    require(
        len(saved_bond_map) == len(meta["bonds"])
        and set(saved_bond_map) == set(expected_bond_map),
        f"{pid}: covalent atom connectivity mismatch"
    )

    aromatic_conversions = 0

    for pair, expected_kind in expected_bond_map.items():
        actual_kind = saved_bond_map[pair]

        if actual_kind == expected_kind:
            continue

        require(
            expected_kind == "AROMATIC"
            and actual_kind in ("SINGLE", "DOUBLE"),
            f"{pid}: incompatible bond type at {pair}: "
            f"{actual_kind} != {expected_kind}"
        )
        aromatic_conversions += 1

    # Reconstruct the complete saved bond-order graph and let
    # RDKit independently sanitize aromaticity and valence.
    name_to_index = {
        name: i for i, name in names.items()
    }

    bond_types = {
        "SINGLE": Chem.BondType.SINGLE,
        "DOUBLE": Chem.BondType.DOUBLE,
        "TRIPLE": Chem.BondType.TRIPLE,
        "AROMATIC": Chem.BondType.AROMATIC,
    }

    observed_graph = Chem.Mol(explicit)

    for (left, right), kind in saved_bond_map.items():
        require(
            kind in bond_types,
            f"{pid}: unsupported bond type {kind}"
        )

        bond = observed_graph.GetBondBetweenAtoms(
            name_to_index[left],
            name_to_index[right]
        )

        require(
            bond is not None,
            f"{pid}: missing reconstructed bond {left}-{right}"
        )

        bond.SetBondType(bond_types[kind])
        bond.SetIsAromatic(kind == "AROMATIC")

    try:
        Chem.SanitizeMol(observed_graph)
    except Exception as exc:
        raise ValueError(
            f"{pid}: saved bond orders fail RDKit "
            f"chemical valence/aromaticity validation"
        ) from exc

    normalized_saved = Chem.MolToSmiles(
        Chem.RemoveHs(observed_graph),
        isomericSmiles=True
    )
    normalized_reference = Chem.MolToSmiles(
        ref, isomericSmiles=True
    )

    require(
        normalized_saved == normalized_reference,
        f"{pid}: saved molecular graph differs after "
        f"aromaticity normalization"
    )

    print(
        f"AROMATIC_GRAPH_QC_PASS {pid} "
        f"kekule_bonds_normalized={aromatic_conversions}"
    )

    # All explicit heavy-atom and hydrogen bond geometries.
    for bond in explicit.GetBonds():
        a = bond.GetBeginAtomIdx()
        b = bond.GetEndAtomIdx()
        d = distance(xyz[a], xyz[b])

        hydrogen = (
            explicit.GetAtomWithIdx(a).GetSymbol() == "H"
            or explicit.GetAtomWithIdx(b).GetSymbol() == "H"
        )

        low, high = (
            (0.70, 1.35) if hydrogen
            else (1.10, 1.95)
        )

        require(
            low <= d <= high,
            f"{pid}: {names[a]}-{names[b]} = {d:.3f} A"
        )

    peptide_c = named(ref, "C").GetIdx()
    peptide_o = named(ref, "O").GetIdx()
    aromatic_c2 = offset + c2

    cn = distance(xyz[peptide_c], xyz[linker_n])
    co = distance(xyz[peptide_c], xyz[peptide_o])
    aryl_cn = distance(xyz[linker_n], xyz[aromatic_c2])

    require(
        1.25 <= cn <= 1.50
        and 1.17 <= co <= 1.34
        and 1.30 <= aryl_cn <= 1.55,
        f"{pid}: amide or aromatic linkage invalid"
    )

    for measured, key in (
        (cn, "amide_CN_A"),
        (co, "amide_CO_A"),
        (aryl_cn, "aryl_N_A"),
    ):
        require(
            abs(measured - meta[key]) < 0.02,
            f"{pid}: geometry metadata mismatch {key}"
        )

    # Aromatic fused ring system must remain approximately planar.
    aromatic_indices = [
        offset + a.GetIdx()
        for a in core.GetAtoms()
        if a.GetIsAromatic()
    ]
    aromatic_xyz = xyz[aromatic_indices]
    centered = aromatic_xyz - aromatic_xyz.mean(axis=0)
    _, _, vh = np.linalg.svd(centered)
    planarity = float(np.max(np.abs(
        centered @ vh[-1]
    )))

    require(
        planarity < 0.20,
        f"{pid}: distorted DiMIQ aromatic rings"
    )

    # Independent CIP assignment using the saved coordinates.
    stereo = Chem.Mol(ref)
    conf = Chem.Conformer(ref.GetNumAtoms())

    for i in range(ref.GetNumAtoms()):
        conf.SetAtomPosition(
            i, Point3D(*map(float, xyz[i]))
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

    expected_cip = {
        a.GetIdx(): a.GetProp("_CIPCode")
        for a in ref.GetAtoms()
        if a.HasProp("_CIPCode")
    }

    observed_cip = {
        a.GetIdx(): a.GetProp("_CIPCode")
        for a in stereo.GetAtoms()
        if a.HasProp("_CIPCode")
    }

    require(
        observed_cip == expected_cip,
        f"{pid}: CIP assignment differs"
    )

    named_cip = {
        name: stereo.GetAtomWithIdx(
            named(stereo, name).GetIdx()
        ).GetProp("_CIPCode")
        for name in expected_stereo
    }

    require(
        named_cip == expected_stereo
        and meta["observed_cip"] == expected_stereo
        and len(expected_cip) == len(expected_stereo),
        f"{pid}: amino-acid stereochemistry mismatch"
    )

    # Exclude directly bonded and 1,3-atom pairs when
    # checking for severe nonbonded heavy-atom overlaps.
    graph = Chem.GetDistanceMatrix(ref)
    heavy = [
        a.GetIdx() for a in ref.GetAtoms()
        if a.GetSymbol() != "H"
    ]

    nonbonded = [
        distance(xyz[i], xyz[j])
        for k, i in enumerate(heavy)
        for j in heavy[k+1:]
        if graph[i, j] > 2
    ]

    require(
        bool(nonbonded) and min(nonbonded) >= 1.55,
        f"{pid}: severe nonbonded heavy-atom clash"
    )

    electrons = sum(
        a.GetAtomicNum() for a in explicit.GetAtoms()
    ) - 1

    require(
        electrons % 2 == 0,
        "Invalid singlet electron parity"
    )

    print(
        f"PASS {pid} q=+1 atoms={natoms} "
        f"amide_CN={cn:.3f}A "
        f"aryl_C2_N={aryl_cn:.3f}A "
        f"ring_planarity={planarity:.3f}A "
        f"stereo={named_cip} "
        f"formula={formula}"
    )


def main():
    with COHORT.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = [
            r for r in csv.DictReader(f)
            if r["peptide_id"] in CASES
        ]

    require(
        len(rows) == 2
        and {r["peptide_id"] for r in rows} == set(CASES),
        "Frozen DiMIQ cohort mismatch"
    )

    for row in rows:
        pid = row["peptide_id"]
        require(
            row["sequence"] == CASES[pid][0]
            and row["n_terminus"] == "NONE"
            and row["c_terminus"] == "DiMIQ",
            f"{pid}: frozen chemistry mismatch"
        )

    core, c2 = establish_c2()
    print(f"DIMIQ_C2_REFERENCE_VERIFIED atom_index={c2}")

    for row in sorted(rows, key=lambda r: r["peptide_id"]):
        check_one(row["peptide_id"], row, core, c2)

    print("DIMIQ2_INDEPENDENT_INPUT_QC: 2/2 PASS")
    print("AF3_GEOMETRY: REBUILT_WITH_RDKIT")
    print("SOURCE_REGIOCHEMISTRY: C2_CONFIRMED")
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
