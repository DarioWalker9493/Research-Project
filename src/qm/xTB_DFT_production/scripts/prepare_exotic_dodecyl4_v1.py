#!/usr/bin/env python3
"""Prepare four N-dodecylamide peptides, without running xTB."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from pdbfixer import PDBFixer
from openmm import Vec3, unit
from openmm.app import PDBFile, Topology, element

ROOT = Path(__file__).resolve().parents[4]
COHORT = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
RAW = ROOT / "data/raw/dbaasp/peptides"
OUT = ROOT / "data/qm/msa_free/exotic_dodecyl4_prepared_v1"

TARGETS = {
    "dbaasps_17100": "V",
    "dbaasps_17101": "L",
    "dbaasps_17102": "I",
    "dbaasps_19631": "RRIRPRPPRLPRPRPR",
}

FRAGMENT_SMILES = "CC(=O)N" + "C" * 12

ELEMENTS = {
    "H": element.hydrogen,
    "C": element.carbon,
    "N": element.nitrogen,
    "O": element.oxygen,
    "S": element.sulfur,
}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def unitvec(x):
    length = float(np.linalg.norm(x))
    if length < 1e-9:
        raise ValueError("Degenerate geometry")
    return x / length


def distance(a, b):
    return float(np.linalg.norm(a - b))


def charge_of(sequence):
    return (
        1
        + sequence.count("K")
        + sequence.count("R")
        - sequence.count("D")
        - sequence.count("E")
    )


def atom_named(molecule, name, residue):
    found = [
        a for a in molecule.GetAtoms()
        if a.GetPDBResidueInfo()
        and a.GetPDBResidueInfo().GetName().strip() == name
        and a.GetPDBResidueInfo().GetResidueNumber() == residue
    ]
    if len(found) != 1:
        raise ValueError(
            f"Expected one atom {residue}:{name}, found {len(found)}"
        )
    return found[0]


def build_monomer(sequence):
    """Reconstruct chemically defined single-amino-acid amide."""
    rw = Chem.RWMol(Chem.MolFromSequence(sequence))

    original_n = atom_named(rw, "N", 1)
    original_n.SetFormalCharge(+1)

    oxt = atom_named(rw, "OXT", 1)
    rw.RemoveAtom(oxt.GetIdx())

    carbon = atom_named(rw, "C", 1)
    cap_n = rw.AddAtom(Chem.Atom("N"))
    rw.AddBond(
        carbon.GetIdx(), cap_n, Chem.BondType.SINGLE
    )

    previous = cap_n
    cap_indices = [cap_n]

    for _ in range(12):
        ci = rw.AddAtom(Chem.Atom("C"))
        rw.AddBond(previous, ci, Chem.BondType.SINGLE)
        cap_indices.append(ci)
        previous = ci

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)

    assert Chem.GetFormalCharge(mol) == +1

    # Preserve original peptide stereochemistry.
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    mol = Chem.AddHs(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = 20261031
    params.numThreads = 2

    ids = list(AllChem.EmbedMultipleConfs(
        mol, numConfs=24, params=params
    ))
    if len(ids) < 8:
        raise ValueError("Insufficient embedded conformers")

    optimized = AllChem.MMFFOptimizeMoleculeConfs(
        mol, maxIters=800, numThreads=2
    )

    good = [
        (energy, conf_id)
        for conf_id, (status, energy)
        in zip(ids, optimized)
        if status == 0
    ]
    if not good:
        raise ValueError("No converged monomer conformer")

    energy, selected = min(good)
    conf = mol.GetConformer(selected)

    xyz = np.array([
        list(conf.GetAtomPosition(i))
        for i in range(mol.GetNumAtoms())
    ])

    top = Topology()
    chain = top.addChain("A")
    residue_name = {
        "V": "VAL", "L": "LEU", "I": "ILE"
    }[sequence]
    res = top.addResidue(residue_name, chain, id="1")

    mapping = {}
    used_names = set()
    hydrogen_counter = 0

    for a in mol.GetAtoms():
        idx = a.GetIdx()
        symbol = a.GetSymbol()

        if idx == cap_n:
            name = "NT"
        elif idx in cap_indices:
            name = f"DC{cap_indices.index(idx):02d}"
        elif symbol == "H":
            hydrogen_counter += 1
            name = f"H{hydrogen_counter:03d}"
        else:
            info = a.GetPDBResidueInfo()
            if info is None:
                raise ValueError("Missing original PDB atom identity")
            name = info.GetName().strip()

        if name in used_names:
            raise ValueError(f"Duplicate atom name: {name}")
        used_names.add(name)

        mapping[idx] = top.addAtom(
            name, ELEMENTS[symbol], res
        )

    for bond in mol.GetBonds():
        top.addBond(
            mapping[bond.GetBeginAtomIdx()],
            mapping[bond.GetEndAtomIdx()]
        )

    # Validate all covalent bond lengths.
    for bond in mol.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()
        d = distance(xyz[i], xyz[j])
        involves_h = (
            mol.GetAtomWithIdx(i).GetSymbol() == "H"
            or mol.GetAtomWithIdx(j).GetSymbol() == "H"
        )

        low, high = (
            (0.70, 1.35)
            if involves_h else (1.10, 1.95)
        )
        if not low <= d <= high:
            raise ValueError(
                f"Monomer bond {i}-{j}: {d:.3f} A"
            )

    c = atom_named(mol, "C", 1).GetIdx()
    o = atom_named(mol, "O", 1).GetIdx()

    co = distance(xyz[c], xyz[o])
    cn = distance(xyz[c], xyz[cap_n])

    if not (1.17 <= co <= 1.34):
        raise ValueError(f"Carbonyl C=O={co:.3f} A")
    if not (1.25 <= cn <= 1.50):
        raise ValueError(f"Amide C-N={cn:.3f} A")

    return top, xyz, {
        "geometry_source": "RDKit_ETKDG_MMFF",
        "af3_coordinates_preserved": False,
        "reason": "Severely invalid original AF3 terminal geometry",
        "embedded_conformers": len(ids),
        "selected_conformer_id": selected,
        "conformer_energy_kcal_mol": energy,
        "reference_smiles": Chem.MolToSmiles(
            Chem.RemoveHs(mol), isomericSmiles=True
        ),
        "molecular_formula": rdMolDescriptors.CalcMolFormula(mol),
        "terminal_CO_A": co,
        "terminal_CN_A": cn,
        "dodecyl_carbon_count": 12,
    }


def align(source, target):
    """Proper rigid alignment of three reference atoms."""
    p0 = source.mean(axis=0)
    q0 = target.mean(axis=0)

    u, _, vt = np.linalg.svd(
        (source - p0).T @ (target - q0)
    )
    determinant = np.linalg.det(u @ vt)
    rot = u @ np.diag([1, 1, determinant]) @ vt

    if np.linalg.det(rot) < 0.999:
        raise ValueError("Improper rigid alignment")

    return rot, q0 - p0 @ rot


def build_long_peptide(cif, sequence):
    """Preserve AF3 peptide heavy atoms and append dodecylamide."""
    fixer = PDBFixer(filename=str(cif))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()

    if fixer.nonstandardResidues:
        raise ValueError("Nonstandard source residue")

    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    old_top = fixer.topology
    residues = list(old_top.residues())
    atoms = list(old_top.atoms())
    old_bonds = list(old_top.bonds())

    if len(residues) != len(sequence):
        raise ValueError("AF3 residue count mismatch")

    last = residues[-1]
    names = {a.name: a for a in last.atoms()}

    for name in ("CA", "C", "O", "OXT"):
        if name not in names:
            raise ValueError(f"Missing terminal atom {name}")

    original_xyz = np.array([
        [v.x, v.y, v.z]
        for v in fixer.positions.value_in_unit(unit.angstrom)
    ])

    c, o, ca, oxt = (
        names["C"], names["O"],
        names["CA"], names["OXT"]
    )

    carbon = original_xyz[c.index]
    oxygen = original_xyz[o.index]
    ca_xyz = original_xyz[ca.index]

    co = distance(carbon, oxygen)
    ca_c = distance(carbon, ca_xyz)

    if not 1.17 <= co <= 1.34:
        raise ValueError(f"Original C=O invalid: {co:.3f}")
    if not 1.35 <= ca_c <= 1.65:
        raise ValueError(f"Original CA-C invalid: {ca_c:.3f}")

    # The terminal C=O and CA-C directions define
    # the approximate trigonal-planar amide direction.
    direction = -unitvec(
        unitvec(oxygen - carbon)
        + unitvec(ca_xyz - carbon)
    )
    desired_n = carbon + direction * 1.335

    frag = Chem.AddHs(
        Chem.MolFromSmiles(FRAGMENT_SMILES)
    )

    params = AllChem.ETKDGv3()
    params.randomSeed = 20261031
    params.numThreads = 2

    conf_ids = list(AllChem.EmbedMultipleConfs(
        frag, numConfs=32, params=params
    ))

    if len(conf_ids) < 8:
        raise ValueError("Insufficient dodecyl conformers")

    results = AllChem.MMFFOptimizeMoleculeConfs(
        frag, maxIters=800, numThreads=2
    )

    converged_ids = [
        i for i, (status, _) in zip(conf_ids, results)
        if status == 0
    ]
    if not converged_ids:
        raise ValueError("No converged dodecyl conformers")

    removed_frag = {0, 1, 2}
    removed_frag.update(
        a.GetIdx()
        for a in frag.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() == 0
    )

    keep = [
        i for i in range(frag.GetNumAtoms())
        if i not in removed_frag
    ]

    assert frag.GetAtomWithIdx(3).GetSymbol() == "N"

    removed_source = {oxt}

    for a, b in old_bonds:
        if a == oxt and b.element.symbol == "H":
            removed_source.add(b)
        if b == oxt and a.element.symbol == "H":
            removed_source.add(a)

    original_heavy = np.array([
        original_xyz[a.index]
        for a in atoms
        if a.element.symbol != "H"
        and a not in removed_source
        and a not in (c, o)
    ])

    cap_heavy = [
        i for i in keep
        if frag.GetAtomWithIdx(i).GetSymbol() != "H"
    ]

    best = None

    for conf_id in converged_ids:
        conformer = frag.GetConformer(conf_id)
        pts = np.array([
            list(conformer.GetAtomPosition(i))
            for i in range(frag.GetNumAtoms())
        ])

        reference = pts[[1, 2, 3]]
        target = np.array([
            carbon, oxygen, desired_n
        ])

        rot, shift = align(reference, target)
        placed = pts @ rot + shift

        # Keep the peptide carbonyl carbon exactly fixed.
        placed += carbon - placed[1]

        nc = distance(placed[3], carbon)

        if not 1.25 <= nc <= 1.50:
            continue

        distances = np.linalg.norm(
            placed[cap_heavy, None, :]
            - original_heavy[None, :, :],
            axis=2,
        )
        clearance = float(distances.min())

        if best is None or clearance > best[0]:
            best = (clearance, placed, conf_id, nc)

    if best is None:
        raise ValueError("No valid attached conformer")

    clearance, placed, conf_id, cn = best

    if clearance < 1.65:
        raise ValueError(
            f"Dodecylamide steric clash: {clearance:.3f} A"
        )

    top = Topology()
    mapping = {}
    added = {}
    new_xyz = []
    h_number = 0

    for chain in old_top.chains():
        new_chain = top.addChain(chain.id)

        for res in chain.residues():
            new_res = top.addResidue(
                res.name, new_chain,
                id=res.id,
                insertionCode=res.insertionCode
            )

            for atom in res.atoms():
                if atom in removed_source:
                    continue

                mapping[atom] = top.addAtom(
                    atom.name, atom.element, new_res
                )
                new_xyz.append(original_xyz[atom.index])

            if res == last:
                for i in keep:
                    sym = frag.GetAtomWithIdx(i).GetSymbol()

                    if i == 3:
                        atom_name = "NT"
                    elif sym == "C":
                        atom_name = f"DC{i-3:02d}"
                    elif sym == "H":
                        h_number += 1
                        atom_name = f"DH{h_number:02d}"
                    else:
                        raise ValueError("Unexpected cap atom")

                    added[i] = top.addAtom(
                        atom_name, ELEMENTS[sym], new_res
                    )
                    new_xyz.append(placed[i])

    for a, b in old_bonds:
        if a in mapping and b in mapping:
            top.addBond(mapping[a], mapping[b])

    top.addBond(mapping[c], added[3])

    cap_bonds = []
    for bond in frag.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()
        if i in added and j in added:
            top.addBond(added[i], added[j])
            cap_bonds.append([
                added[i].name,
                added[j].name,
                str(bond.GetBondType())
            ])

    return top, np.array(new_xyz), {
        "geometry_source": "AF3_PDBFixer_plus_RDKit_MMFF_cap",
        "af3_coordinates_preserved": True,
        "af3_terminal_oxt_removed": True,
        "dodecyl_carbon_count": 12,
        "terminal_CO_A": co,
        "terminal_CN_A": cn,
        "minimum_cap_peptide_heavy_distance_A": clearance,
        "embedded_conformers": len(conf_ids),
        "selected_conformer_id": conf_id,
        "cap_atom_names": {
            str(i): added[i].name for i in keep
        },
        "cap_bonds": cap_bonds,
        "reference_fragment_smiles": FRAGMENT_SMILES,
    }


def save(pid, seq, row, top, xyz, details):
    cif = Path(row["af3_model_cif"])
    raw = RAW / f"{pid.upper()}.json"
    target = OUT / pid

    if target.exists():
        raise FileExistsError(
            f"Output exists; review before rerun: {target}"
        )

    atoms = list(top.atoms())
    xyz = np.asarray(xyz, dtype=float)

    if len(atoms) != len(xyz):
        raise ValueError("Atom count mismatch")
    if not np.isfinite(xyz).all():
        raise ValueError("Invalid coordinates")

    q = charge_of(seq)
    electrons = sum(
        a.element.atomic_number for a in atoms
    ) - q

    if electrons % 2:
        raise ValueError("Charge/multiplicity parity mismatch")

    if sum(a.name.startswith("DC") for a in atoms) != 12:
        raise ValueError("Wrong dodecyl chain length")

    coords = unit.Quantity(
        [Vec3(*(p / 10)) for p in xyz],
        unit.nanometer
    )

    target.mkdir(parents=True, exist_ok=False)

    pdb = target / f"{pid}_pH7.4.pdb"
    xyz_path = target / f"{pid}_pH7.4.xyz"

    with pdb.open("x") as f:
        PDBFile.writeFile(top, coords, f, keepIds=True)

    with xyz_path.open("x") as f:
        f.write(
            f"{len(atoms)}\n"
            f"{pid} charge={q} multiplicity=1\n"
        )
        for atom, point in zip(atoms, xyz):
            f.write(
                f"{atom.element.symbol:2s} "
                f"{point[0]:16.8f} "
                f"{point[1]:16.8f} "
                f"{point[2]:16.8f}\n"
            )

    (target / "charge.txt").write_text(f"{q}\n")
    (target / "multiplicity.txt").write_text("1\n")

    metadata = {
        "peptide_id": pid,
        "sequence": seq,
        "n_terminus": "NONE",
        "c_terminus": "C12H25-NH2",
        "chemical_interpretation": (
            "Peptide-C(=O)-NH-(CH2)11-CH3"
        ),
        "charge": q,
        "multiplicity": 1,
        "pH_assumption": 7.4,
        "source_cif": str(cif),
        "source_cif_sha256": sha(cif),
        "source_raw_sha256": sha(raw),
        "xyz_sha256": sha(xyz_path),
        "atom_counts": dict(Counter(
            a.element.symbol for a in atoms
        )),
        "status": (
            "STRUCTURE_CANDIDATE_INDEPENDENT_QC_PENDING"
        ),
        "geometry": details,
        "limitations": (
            "Initial candidate only. Independently validate "
            "connectivity, protonation, stereochemistry, "
            "geometry and PDB/XYZ consistency before xTB."
        ),
    }

    (target / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )

    (target / "_PREP_COMPLETE").touch()

    print(
        f"PREPARED {pid} {seq} "
        f"q={q:+d} atoms={len(atoms)} "
        f"source={details['geometry_source']}",
        flush=True
    )


def main():
    with COHORT.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = list(csv.DictReader(f))

    assert len(rows) == 41
    selected = {
        r["peptide_id"]: r
        for r in rows
        if r["c_terminus"] == "C12H25-NH2"
    }

    assert {
        k: r["sequence"] for k, r in selected.items()
    } == TARGETS

    for pid, seq in sorted(TARGETS.items()):
        row = selected[pid]
        cif = Path(row["af3_model_cif"])
        raw = RAW / f"{pid.upper()}.json"

        assert cif.is_file() and raw.is_file()

        record = json.loads(raw.read_text())
        assert (
            record["cTerminus"]["name"]
            == "C12H25-NH2"
        )
        assert not record.get("nTerminus")

        for field in (
            "intrachainBonds",
            "interchainBonds",
            "coordinationBonds",
        ):
            assert not record.get(field)

        if len(seq) == 1:
            top, xyz, details = build_monomer(seq)
        else:
            top, xyz, details = build_long_peptide(
                cif, seq
            )

        save(pid, seq, row, top, xyz, details)

    print("DODECYLAMIDE4_PREPARATION_COMPLETED")
    print("INDEPENDENT_QC_PENDING")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
