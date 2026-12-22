#!/usr/bin/env python3
"""Prepare C4/C16 N-alkylamide peptides. No xTB."""

import csv
import json
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from openmm import Vec3, unit
from openmm.app import PDBFile, Topology

import prepare_exotic_dodecyl4_v1 as base

ROOT = Path(__file__).resolve().parents[4]
MANIFEST = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
RAW = ROOT / "data/raw/dbaasp/peptides"
OUT = ROOT / "data/qm/msa_free/exotic_alkylamide2_prepared_v1"

TARGETS = {
    "dbaasps_17093": ("F", "C4H9-NH2", 4),
    "dbaasps_13463": (
        "KKLFKKILKYLA", "C16H33-NH2", 16
    ),
}


def build_butylamide():
    """Fully reconstruct L-Phe N-butylamide."""

    rw = Chem.RWMol(Chem.MolFromSequence("F"))
    base.atom_named(rw, "N", 1).SetFormalCharge(+1)

    oxt = base.atom_named(rw, "OXT", 1)
    rw.RemoveAtom(oxt.GetIdx())

    carbon = base.atom_named(rw, "C", 1)
    cap_n = rw.AddAtom(Chem.Atom("N"))
    rw.AddBond(
        carbon.GetIdx(), cap_n, Chem.BondType.SINGLE
    )

    cap_carbons = []
    previous = cap_n

    for _ in range(4):
        idx = rw.AddAtom(Chem.Atom("C"))
        rw.AddBond(
            previous, idx, Chem.BondType.SINGLE
        )
        cap_carbons.append(idx)
        previous = idx

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    assert Chem.GetFormalCharge(mol) == 1

    centers = [
        (a.GetIdx(), a.GetProp("_CIPCode"))
        for a in mol.GetAtoms()
        if a.HasProp("_CIPCode")
    ]
    assert len(centers) == 1
    assert centers[0][1] == "S", centers

    mol = Chem.AddHs(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = 20261031
    params.numThreads = 2

    conf_ids = list(AllChem.EmbedMultipleConfs(
        mol, numConfs=24, params=params
    ))

    assert len(conf_ids) >= 8

    results = AllChem.MMFFOptimizeMoleculeConfs(
        mol, maxIters=800, numThreads=2
    )

    good = [
        (energy, cid)
        for cid, (status, energy)
        in zip(conf_ids, results)
        if status == 0
    ]
    assert good, "No converged butylamide conformer"

    energy, selected = min(good)
    conf = mol.GetConformer(selected)

    xyz = np.array([
        list(conf.GetAtomPosition(i))
        for i in range(mol.GetNumAtoms())
    ])

    top = Topology()
    chain = top.addChain("A")
    residue = top.addResidue(
        "PHE", chain, id="1"
    )

    mapping = {}
    atom_names = set()
    h_number = 0

    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        symbol = atom.GetSymbol()

        if idx == cap_n:
            name = "NT"
        elif idx in cap_carbons:
            name = f"DC{cap_carbons.index(idx)+1:02d}"
        elif symbol == "H":
            h_number += 1
            name = f"H{h_number:03d}"
        else:
            info = atom.GetPDBResidueInfo()
            assert info is not None
            name = info.GetName().strip()

        assert name not in atom_names, name
        atom_names.add(name)

        mapping[idx] = top.addAtom(
            name, base.ELEMENTS[symbol], residue
        )

    for bond in mol.GetBonds():
        top.addBond(
            mapping[bond.GetBeginAtomIdx()],
            mapping[bond.GetEndAtomIdx()]
        )

        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()
        length = base.distance(xyz[i], xyz[j])

        has_h = (
            mol.GetAtomWithIdx(i).GetSymbol() == "H"
            or mol.GetAtomWithIdx(j).GetSymbol() == "H"
        )

        low, high = (
            (0.70, 1.35)
            if has_h else (1.10, 1.95)
        )
        assert low <= length <= high, (i, j, length)

    c = base.atom_named(mol, "C", 1).GetIdx()
    o = base.atom_named(mol, "O", 1).GetIdx()

    co = base.distance(xyz[c], xyz[o])
    cn = base.distance(xyz[c], xyz[cap_n])

    assert 1.17 <= co <= 1.34, co
    assert 1.25 <= cn <= 1.50, cn

    return top, xyz, {
        "geometry_source": "RDKit_ETKDG_MMFF",
        "af3_coordinates_preserved": False,
        "reason": "Invalid AF3 terminal carbonyl geometry",
        "alkyl_carbon_count": 4,
        "embedded_conformers": len(conf_ids),
        "selected_conformer_id": selected,
        "conformer_energy_kcal_mol": energy,
        "reference_smiles": Chem.MolToSmiles(
            Chem.RemoveHs(mol),
            isomericSmiles=True
        ),
        "molecular_formula": (
            rdMolDescriptors.CalcMolFormula(mol)
        ),
        "terminal_CO_A": co,
        "terminal_CN_A": cn,
    }


def build_hexadecylamide(cif, sequence):
    """Reuse validated AF3-preserving N-alkylamide construction."""

    base.FRAGMENT_SMILES = (
        "CC(=O)N" + "C" * 16
    )

    top, xyz, details = base.build_long_peptide(
        cif, sequence
    )

    details.pop("dodecyl_carbon_count", None)
    details["alkyl_carbon_count"] = 16
    details["reference_fragment_smiles"] = (
        base.FRAGMENT_SMILES
    )

    return top, xyz, details


def write_candidate(pid, seq, cap, ncarbon,
                    cif, raw, top, xyz, details):

    target = OUT / pid

    if target.exists():
        raise FileExistsError(
            f"Output already exists: {target}"
        )

    atoms = list(top.atoms())
    xyz = np.asarray(xyz, dtype=float)

    assert len(atoms) == len(xyz)
    assert np.isfinite(xyz).all()

    actual_carbons = [
        a.name for a in atoms
        if a.name.startswith("DC")
    ]
    expected_carbons = [
        f"DC{i:02d}"
        for i in range(1, ncarbon + 1)
    ]

    assert sorted(actual_carbons) == sorted(
        expected_carbons
    )

    charge = base.charge_of(seq)
    electrons = sum(
        a.element.atomic_number for a in atoms
    ) - charge
    assert electrons % 2 == 0

    coords = unit.Quantity(
        [Vec3(*(p / 10)) for p in xyz],
        unit.nanometer
    )

    target.mkdir(parents=True, exist_ok=False)

    pdb = target / f"{pid}_pH7.4.pdb"
    xyz_file = target / f"{pid}_pH7.4.xyz"

    with pdb.open("x") as f:
        PDBFile.writeFile(
            top, coords, f, keepIds=True
        )

    with xyz_file.open("x") as f:
        f.write(f"{len(atoms)}\n")
        f.write(
            f"{pid} charge={charge} multiplicity=1\n"
        )

        for atom, p in zip(atoms, xyz):
            f.write(
                f"{atom.element.symbol:2s} "
                f"{p[0]:16.8f} "
                f"{p[1]:16.8f} "
                f"{p[2]:16.8f}\n"
            )

    (target / "charge.txt").write_text(
        f"{charge}\n"
    )
    (target / "multiplicity.txt").write_text(
        "1\n"
    )

    metadata = {
        "peptide_id": pid,
        "sequence": seq,
        "n_terminus": "NONE",
        "c_terminus": cap,
        "chemical_interpretation": (
            f"Peptide-C(=O)-NH-(CH2){ncarbon-1}-CH3"
        ),
        "alkyl_carbon_count": ncarbon,
        "charge": charge,
        "multiplicity": 1,
        "pH_assumption": 7.4,
        "source_cif": str(cif),
        "source_cif_sha256": base.sha(cif),
        "source_raw_sha256": base.sha(raw),
        "xyz_sha256": base.sha(xyz_file),
        "atom_counts": dict(Counter(
            a.element.symbol for a in atoms
        )),
        "geometry": details,
        "status": (
            "STRUCTURE_CANDIDATE_INDEPENDENT_QC_PENDING"
        ),
        "limitations": (
            "Independent chemistry, stereochemistry, "
            "protonation and geometry QC required "
            "before xTB."
        ),
    }

    (target / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )
    (target / "_PREP_COMPLETE").touch()

    print(
        f"PREPARED {pid} "
        f"q={charge:+d} "
        f"atoms={len(atoms)} "
        f"alkyl_C={ncarbon} "
        f"source={details['geometry_source']}",
        flush=True
    )


def main():
    with MANIFEST.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = list(csv.DictReader(f))

    assert len(rows) == 41

    selected = {
        row["peptide_id"]: row
        for row in rows
        if row["peptide_id"] in TARGETS
    }

    assert set(selected) == set(TARGETS)

    for pid, (seq, cap, ncarbon) in sorted(
        TARGETS.items()
    ):
        row = selected[pid]

        assert (
            row["sequence"],
            row["n_terminus"],
            row["c_terminus"],
        ) == (seq, "NONE", cap)

        cif = Path(row["af3_model_cif"])
        raw = RAW / f"{pid.upper()}.json"

        assert cif.is_file()
        assert raw.is_file()

        data = json.loads(raw.read_text())
        assert data["cTerminus"]["name"] == cap
        assert not data.get("nTerminus")

        for field in (
            "intrachainBonds",
            "interchainBonds",
            "coordinationBonds",
        ):
            assert not data.get(field)

        if ncarbon == 4:
            assert seq == "F"
            top, xyz, details = build_butylamide()
        else:
            assert ncarbon == 16
            top, xyz, details = build_hexadecylamide(
                cif, seq
            )

        write_candidate(
            pid, seq, cap, ncarbon,
            cif, raw, top, xyz, details
        )

    print("ALKYLAMIDE2_PREPARATION_COMPLETED")
    print("INDEPENDENT_QC_PENDING")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
