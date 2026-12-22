#!/usr/bin/env python3
"""Prepare N-trimethylammonium-FP-C14 amide candidate.

Preserve AF3 peptide heavy coordinates. Counterion Cl- is excluded.
Independent QC required before xTB. No xTB is executed here.
"""

import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from pdbfixer import PDBFixer
from openmm import Vec3, unit
from openmm.app import PDBFile, Topology, element

import prepare_exotic_i3ca6_v1 as geo
import prepare_exotic_dodecyl4_v1 as base

ROOT = Path(__file__).resolve().parents[4]
PID = "dbaasps_6157"
SEQ = "FP"

MANIFEST = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
RAW = ROOT / "data/raw/dbaasp/peptides" / f"{PID.upper()}.json"
OUT = ROOT / "data/qm/msa_free/exotic_3meacl_c14amide1_prepared_v1" / PID

Q_PROXY = "C[N+](C)(C)C"
C_PROXY = "CC(=O)N" + "C" * 14

ELEMENTS = {
    "C": element.carbon,
    "H": element.hydrogen,
    "N": element.nitrogen,
    "O": element.oxygen,
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def distance(a, b):
    return float(np.linalg.norm(a - b))


def library(smiles, nconf):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    require(mol is not None, f"Invalid fragment {smiles}")

    params = AllChem.ETKDGv3()
    params.randomSeed = 20261101
    params.numThreads = 2

    ids = list(AllChem.EmbedMultipleConfs(
        mol, numConfs=nconf, params=params
    ))

    require(len(ids) >= 6, "Insufficient conformers")
    require(
        AllChem.MMFFHasAllMoleculeParams(mol),
        "Missing MMFF parameters"
    )

    results = AllChem.MMFFOptimizeMoleculeConfs(
        mol, maxIters=800, numThreads=2
    )

    good = [
        cid for cid, (status, _) in zip(ids, results)
        if status == 0
    ]
    require(good, "No converged fragment conformers")
    return mol, good


def positions(mol, cid):
    conf = mol.GetConformer(cid)
    return np.asarray([
        list(conf.GetAtomPosition(i))
        for i in range(mol.GetNumAtoms())
    ])


def quaternary_fragment():
    mol, ids = library(Q_PROXY, 12)

    require(
        Chem.GetFormalCharge(mol) == 1,
        "Quaternary nitrogen charge mismatch"
    )
    require(
        [mol.GetAtomWithIdx(i).GetSymbol()
         for i in range(5)]
        == ["C", "N", "C", "C", "C"],
        "Quaternary proxy atom order changed"
    )

    # Proxy atom 0 represents peptide CA.
    # Proxy atom 1 represents peptide N.
    # Retain only three methyl groups and their nine H.
    keep = {2, 3, 4}
    keep.update(
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() in (2, 3, 4)
    )

    require(len(keep) == 12, "Incorrect N-methyl fragment size")

    names = {
        2: "QC1",
        3: "QC2",
        4: "QC3",
    }

    h = 0
    for i in sorted(keep):
        if mol.GetAtomWithIdx(i).GetSymbol() == "H":
            h += 1
            names[i] = f"QH{h:02d}"

    require(h == 9, "Expected nine methyl hydrogens")
    return mol, ids, sorted(keep), names


def terminal_fragment():
    mol, ids = library(C_PROXY, 48)

    require(
        [mol.GetAtomWithIdx(i).GetSymbol()
         for i in (0, 1, 2, 3)]
        == ["C", "C", "O", "N"],
        "Terminal proxy atom order changed"
    )

    removed = {0, 1, 2}
    removed.update(
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() == 0
    )

    keep = [
        i for i in range(mol.GetNumAtoms())
        if i not in removed
    ]

    names = {3: "TN"}
    c = 0
    h = 0

    for i in keep:
        symbol = mol.GetAtomWithIdx(i).GetSymbol()

        if symbol == "C":
            c += 1
            names[i] = f"TC{c:02d}"
        elif symbol == "H":
            h += 1
            names[i] = f"TH{h:02d}"
        else:
            require(i == 3, "Unexpected cap element")

    require(
        (c, h, len(keep)) == (14, 30, 45),
        "Expected C14H30N amide fragment"
    )
    return mol, ids, keep, names


def expected_formula():
    peptide = Chem.AddHs(Chem.MolFromSequence(SEQ))
    amine = Chem.AddHs(
        Chem.MolFromSmiles("N" + "C" * 14)
    )

    require(
        rdMolDescriptors.CalcMolFormula(amine)
        == "C14H31N",
        "Tetradecylamine formula mismatch"
    )

    atoms = Counter(a.GetSymbol() for a in peptide.GetAtoms())
    atoms.update(a.GetSymbol() for a in amine.GetAtoms())

    # Convert original N-terminal NH2 to N+(CH3)3.
    atoms["C"] += 3
    atoms["H"] += 7

    # Terminal condensation of COOH and C14H29NH2.
    atoms["H"] -= 2
    atoms["O"] -= 1

    require(
        +atoms == Counter({
            "C": 31, "H": 54, "N": 3, "O": 2
        }),
        f"Independent composition mismatch: {atoms}"
    )
    return +atoms


def main():
    with MANIFEST.open(newline="", encoding="utf-8-sig") as f:
        matches = [
            row for row in csv.DictReader(f)
            if row["peptide_id"] == PID
        ]

    require(len(matches) == 1, "Manifest ID mismatch")
    row = matches[0]

    require(
        (
            row["sequence"],
            row["n_terminus"],
            row["c_terminus"]
        ) == (SEQ, "3MeACl", "C14H29-NH2"),
        "Unexpected frozen chemistry"
    )

    require(not OUT.exists(), f"Output already exists: {OUT}")

    cif = Path(row["af3_model_cif"])
    require(cif.is_file() and RAW.is_file(), "Source missing")

    source = json.loads(RAW.read_text())

    require(
        source["nTerminus"]["name"] == "3MeACl"
        and source["cTerminus"]["name"] == "C14H29-NH2",
        "DBAASP chemistry mismatch"
    )

    for field in (
        "intrachainBonds", "interchainBonds",
        "coordinationBonds", "unusualAminoAcids"
    ):
        require(
            not source.get(field),
            f"Unexpected source chemistry: {field}"
        )

    qmol, qids, qkeep, qnames = quaternary_fragment()
    cmol, cids, ckeep, cnames = terminal_fragment()

    fixer = PDBFixer(filename=str(cif))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    require(
        not fixer.nonstandardResidues,
        "Unexpected AF3 nonstandard residues"
    )
    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    old_top = fixer.topology
    residues = list(old_top.residues())
    atoms = list(old_top.atoms())
    bonds = list(old_top.bonds())

    require(
        len(list(old_top.chains())) == 1
        and len(residues) == 2,
        "AF3 must contain FP single chain"
    )
    require(
        residues[0].name == "PHE"
        and residues[1].name == "PRO",
        "Incorrect AF3 residue identities"
    )

    xyz = np.asarray([
        [p.x, p.y, p.z]
        for p in fixer.positions.value_in_unit(unit.angstrom)
    ])

    fa = {a.name: a for a in residues[0].atoms()}
    la = {a.name: a for a in residues[-1].atoms()}

    n, ca = fa["N"], fa["CA"]
    c, o, oxt = la["C"], la["O"], la["OXT"]

    require(
        1.35 <= distance(xyz[n.index], xyz[ca.index]) <= 1.65,
        "Original N-CA invalid"
    )
    require(
        1.17 <= distance(xyz[c.index], xyz[o.index]) <= 1.34,
        "Original terminal C=O invalid"
    )

    n_h = [
        b if a == n else a
        for a, b in bonds
        if (
            a == n and b.element.symbol == "H"
        ) or (
            b == n and a.element.symbol == "H"
        )
    ]

    require(
        len(n_h) == 3,
        f"Expected NH3+ before methylation, got {len(n_h)} H"
    )

    removed = set(n_h) | {oxt}
    for a, b in bonds:
        if a == oxt and b.element.symbol == "H":
            removed.add(b)
        elif b == oxt and a.element.symbol == "H":
            removed.add(a)

    # -------------------------
    # Quaternary N trimethylation
    # -------------------------
    npos = xyz[n.index]
    axis = geo.norm(xyz[ca.index] - npos)

    peptide_heavy = np.asarray([
        xyz[a.index]
        for a in atoms
        if a.element.symbol != "H"
        and a != n
        and a not in removed
    ])

    best_q = None

    for cid in qids:
        pts = positions(qmol, cid)

        proxy_axis = geo.norm(pts[0] - pts[1])
        rot = geo.alignment(proxy_axis, axis)
        relative = (pts - pts[1]) @ rot.T

        for degrees in range(0, 360, 15):
            theta = math.radians(degrees)

            placed = np.asarray([
                npos + geo.rotate(point, axis, theta)
                for point in relative
            ])

            heavy_indices = (2, 3, 4)
            clearance = float(np.linalg.norm(
                placed[list(heavy_indices), None, :]
                - peptide_heavy[None, :, :],
                axis=2
            ).min())

            if best_q is None or clearance > best_q[0]:
                best_q = (
                    clearance, placed, cid, degrees
                )

    require(best_q is not None, "No N-methyl geometry found")
    qclear, qxyz, qcid, qrot = best_q

    require(
        qclear >= 1.65,
        f"N-trimethyl group clashes: {qclear:.3f} A"
    )

    # -------------------------
    # C-terminal tetradecylamide
    # -------------------------
    carbon = xyz[c.index]
    oxygen = xyz[o.index]

    desired_n = carbon - 1.365 * base.unitvec(
        base.unitvec(oxygen - carbon)
        + base.unitvec(xyz[la["CA"].index] - carbon)
    )

    heavy_c = [
        i for i in ckeep
        if cmol.GetAtomWithIdx(i).GetSymbol() != "H"
    ]

    old_heavy = np.asarray([
        xyz[a.index]
        for a in atoms
        if a.element.symbol != "H"
        and a not in removed
        and a not in (c, o)
    ])

    qheavy = qxyz[[2, 3, 4]]

    best_c = None

    for cid in cids:
        pts = positions(cmol, cid)
        rot, shift = base.align(
            pts[[1, 2, 3]],
            np.asarray([carbon, oxygen, desired_n])
        )
        placed = pts @ rot + shift
        placed += carbon - placed[1]

        cn = distance(carbon, placed[3])

        if not 1.25 <= cn <= 1.50:
            continue

        peptide_clearance = float(np.linalg.norm(
            placed[heavy_c, None, :]
            - old_heavy[None, :, :],
            axis=2
        ).min())

        intercap_clearance = float(np.linalg.norm(
            placed[heavy_c, None, :]
            - qheavy[None, :, :],
            axis=2
        ).min())

        score = min(
            peptide_clearance,
            intercap_clearance
        )

        if best_c is None or score > best_c[0]:
            best_c = (
                score, placed, cid, cn,
                peptide_clearance, intercap_clearance
            )

    require(best_c is not None, "No tetradecylamide placement")

    (
        cclear, cxyz, ccid, terminal_cn,
        peptide_clearance, intercap_clearance
    ) = best_c

    require(
        cclear >= 1.65,
        f"Tetradecylamide steric clash: {cclear:.3f} A"
    )

    # -------------------------
    # Rebuild PDB topology
    # -------------------------
    new_top = Topology()
    existing_map = {}
    qmap = {}
    cmap = {}
    new_xyz = []

    for chain in old_top.chains():
        new_chain = new_top.addChain(chain.id)

        for res in chain.residues():
            new_res = new_top.addResidue(
                res.name, new_chain,
                id=res.id,
                insertionCode=res.insertionCode
            )

            used = set()

            for atom in res.atoms():
                if atom in removed:
                    continue

                existing_map[atom] = new_top.addAtom(
                    atom.name, atom.element, new_res
                )
                new_xyz.append(xyz[atom.index])
                used.add(atom.name)

            if res == residues[0]:
                for i in qkeep:
                    name = qnames[i]
                    require(name not in used, "N-cap naming collision")

                    symbol = qmol.GetAtomWithIdx(i).GetSymbol()

                    qmap[i] = new_top.addAtom(
                        name, ELEMENTS[symbol], new_res
                    )
                    new_xyz.append(qxyz[i])
                    used.add(name)

            if res == residues[-1]:
                for i in ckeep:
                    name = cnames[i]
                    require(name not in used, "C-cap naming collision")

                    symbol = cmol.GetAtomWithIdx(i).GetSymbol()

                    cmap[i] = new_top.addAtom(
                        name, ELEMENTS[symbol], new_res
                    )
                    new_xyz.append(cxyz[i])
                    used.add(name)

    for a, b in bonds:
        if a in existing_map and b in existing_map:
            new_top.addBond(existing_map[a], existing_map[b])

    # Three methyl carbon atoms attach to original Phe N.
    for i in (2, 3, 4):
        new_top.addBond(existing_map[n], qmap[i])

    # Original Pro carbonyl C connects to amide N.
    new_top.addBond(existing_map[c], cmap[3])

    def add_fragment_bonds(mol, mapping, names):
        result = []

        for bond in mol.GetBonds():
            i = bond.GetBeginAtomIdx()
            j = bond.GetEndAtomIdx()

            if i not in mapping or j not in mapping:
                continue

            new_top.addBond(mapping[i], mapping[j])

            result.append([
                names[i], names[j], str(bond.GetBondType())
            ])

        return result

    qbonds = add_fragment_bonds(qmol, qmap, qnames)
    cbonds = add_fragment_bonds(cmol, cmap, cnames)

    final_atoms = list(new_top.atoms())
    new_xyz = np.asarray(new_xyz)

    expected = expected_formula()
    actual = Counter(
        atom.element.symbol for atom in final_atoms
    )

    require(
        actual == expected,
        f"Final formula mismatch: {actual} != {expected}"
    )
    require(
        len(final_atoms) == len(new_xyz) == 90,
        "Expected exactly 90 atoms"
    )
    require(
        np.isfinite(new_xyz).all(),
        "Nonfinite XYZ coordinates"
    )

    charge = +1
    electrons = sum(
        a.element.atomic_number for a in final_atoms
    ) - charge

    require(
        electrons % 2 == 0,
        "Singlet electron parity mismatch"
    )

    # -------------------------
    # Write prepared candidate
    # -------------------------
    OUT.mkdir(parents=True, exist_ok=False)

    pdb = OUT / f"{PID}_pH7.4.pdb"
    xyz_file = OUT / f"{PID}_pH7.4.xyz"

    coords = unit.Quantity(
        [Vec3(*(p / 10)) for p in new_xyz],
        unit.nanometer
    )

    with pdb.open("x") as f:
        PDBFile.writeFile(
            new_top, coords, f, keepIds=True
        )

    with xyz_file.open("x") as f:
        f.write("90\n")
        f.write(f"{PID} charge=+1 multiplicity=1\n")

        for atom, p in zip(final_atoms, new_xyz):
            f.write(
                f"{atom.element.symbol:2s} "
                f"{p[0]:16.8f} "
                f"{p[1]:16.8f} "
                f"{p[2]:16.8f}\n"
            )

    (OUT / "charge.txt").write_text("1\n")
    (OUT / "multiplicity.txt").write_text("1\n")

    meta = {
        "peptide_id": PID,
        "sequence": SEQ,
        "gnn_split": row["gnn_split"],
        "n_terminus": "3MeACl",
        "c_terminus": "C14H29-NH2",
        "chemical_interpretation": (
            "Me3N+-Phe-Pro-C(=O)-NH-C14H29"
        ),
        "counterion": "Cl- excluded from isolated molecular model",
        "charge": charge,
        "multiplicity": 1,
        "pH_assumption": 7.4,
        "source_cif": str(cif),
        "source_cif_sha256": sha(cif),
        "source_raw_sha256": sha(RAW),
        "xyz_sha256": sha(xyz_file),
        "atom_counts": dict(actual),
        "af3_heavy_coordinates_preserved": True,
        "n_terminal_source_h_removed": len(n_h),
        "c_terminal_oxt_removed": True,
        "quaternary_proxy_smiles": Q_PROXY,
        "quaternary_atom_names": {
            str(i): qnames[i] for i in qkeep
        },
        "quaternary_bonds": qbonds,
        "quaternary_N_methyl_carbons": ["QC1", "QC2", "QC3"],
        "terminal_proxy_smiles": C_PROXY,
        "terminal_atom_names": {
            str(i): cnames[i] for i in ckeep
        },
        "terminal_bonds": cbonds,
        "quaternary_peptide_clearance_A": qclear,
        "terminal_peptide_clearance_A": peptide_clearance,
        "intercap_clearance_A": intercap_clearance,
        "terminal_amide_CN_A": terminal_cn,
        "quaternary_conformer_id": qcid,
        "quaternary_rotation_deg": qrot,
        "terminal_conformer_id": ccid,
        "status": "STRUCTURE_CANDIDATE_INDEPENDENT_QC_PENDING",
        "literature_doi": "10.1039/B815368J",
        "limitations": (
            "DBAASP-endgroup interpretation requires independent "
            "chemical QC. Chloride is omitted as counterion. "
            "Single AF3-based initial conformer, no xTB performed."
        ),
    }

    (OUT / "metadata.json").write_text(
        json.dumps(meta, indent=2) + "\n"
    )
    (OUT / "_PREP_COMPLETE").touch()

    print(
        f"PREPARED {PID} q=+1 "
        f"atoms={len(final_atoms)} "
        f"N_methyl_C=3 "
        f"C_alkyl=14 "
        f"C_amide_CN={terminal_cn:.3f}A "
        f"N_clearance={qclear:.2f}A "
        f"C_clearance={cclear:.2f}A"
    )
    print("3MEACL_C14AMIDE1_PREPARATION_COMPLETED")
    print("INDEPENDENT_QC_PENDING")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
