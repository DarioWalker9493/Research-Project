#!/usr/bin/env python3
"""Prepare N-decanoyl-PRPRPPR-C-spermine; no xTB."""

import csv
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pdbfixer import PDBFixer
from openmm import Vec3, unit
from openmm.app import PDBFile, Topology

import prepare_exotic_i3ca6_v1 as geo
import prepare_exotic_dodecyl4_v1 as base

ROOT = Path(__file__).resolve().parents[4]
PID = "dbaasps_22082"
SEQ = "PRPRPPR"

MANIFEST = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
RAW = ROOT / "data/raw/dbaasp/peptides" / f"{PID.upper()}.json"
OUT = ROOT / "data/qm/msa_free/exotic_c10_spr1_prepared_v1" / PID

# Temporary attachment proxies:
# N0 is replaced by the N-terminal Pro nitrogen.
# C-terminal acetyl anchor atoms 0,1,2 are removed.
DECANOYL_PROXY = "NC(=O)CCCCCCCCC"
SPERMINE_PROXY = "CC(=O)NCCC[NH2+]CCCC[NH2+]CCC[NH3+]"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def distance(a, b):
    return float(np.linalg.norm(a - b))


def embed(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    require(mol is not None, f"Invalid SMILES: {smiles}")

    params = AllChem.ETKDGv3()
    params.randomSeed = 20261031
    params.numThreads = 2

    ids = list(AllChem.EmbedMultipleConfs(
        mol, numConfs=48, params=params
    ))
    require(len(ids) >= 12, f"Insufficient conformers: {smiles}")

    results = AllChem.MMFFOptimizeMoleculeConfs(
        mol, maxIters=800, numThreads=2
    )

    good = [
        cid for cid, (status, _) in zip(ids, results)
        if status == 0
    ]
    require(bool(good), f"MMFF optimization failed: {smiles}")

    return mol, good


def make_decanoyl():
    mol, good = embed(DECANOYL_PROXY)

    require(
        [mol.GetAtomWithIdx(i).GetSymbol()
         for i in (0, 1, 2)]
        == ["N", "C", "O"],
        "Decanoyl proxy atom mapping changed"
    )

    removed = {0} | {
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() == 0
    }

    keep = [
        i for i in range(mol.GetNumAtoms())
        if i not in removed
    ]

    names = {1: "AC", 2: "AO"}

    for i in range(3, 12):
        names[i] = f"DC{i-2:02d}"

    h = 0
    for i in keep:
        if mol.GetAtomWithIdx(i).GetSymbol() == "H":
            h += 1
            names[i] = f"DH{h:02d}"

    require(
        len(keep) == 30 and h == 19,
        "Decanoyl group must be C10H19O"
    )

    return mol, good, keep, names


def make_spermine():
    mol, good = embed(SPERMINE_PROXY)

    require(
        Chem.GetFormalCharge(mol) == 3,
        "Spermine must carry +3 after terminal amidation"
    )

    require(
        [mol.GetAtomWithIdx(i).GetSymbol()
         for i in range(17)]
        == list("CCONCCC NCCCCNCCCN".replace(" ", "")),
        "Spermine proxy atom mapping changed"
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

    names = {}
    cnumber = 0
    nnumber = 0
    hnumber = 0

    for i in keep:
        symbol = mol.GetAtomWithIdx(i).GetSymbol()

        if symbol == "C":
            cnumber += 1
            names[i] = f"SC{cnumber:02d}"
        elif symbol == "N":
            nnumber += 1
            names[i] = f"SN{nnumber}"
        elif symbol == "H":
            hnumber += 1
            names[i] = f"SH{hnumber:02d}"
        else:
            raise ValueError(f"Unexpected Spermine element {symbol}")

    require(
        (
            len(keep),
            cnumber, nnumber, hnumber
        ) == (42, 10, 4, 28),
        "Incorrect Spermine atom inventory"
    )

    require(
        names[3] == "SN1"
        and names[7] == "SN2"
        and names[12] == "SN3"
        and names[16] == "SN4",
        "Incorrect Spermine nitrogen mapping"
    )

    for i, charge in (
        (3, 0), (7, 1), (12, 1), (16, 1)
    ):
        require(
            mol.GetAtomWithIdx(i).GetFormalCharge() == charge,
            "Spermine protonation mapping mismatch"
        )

    return mol, good, keep, names


def expected_composition():
    peptide = Chem.AddHs(Chem.MolFromSequence(SEQ))
    acid = Chem.AddHs(
        Chem.MolFromSmiles("CCCCCCCCCC(=O)O")
    )
    spermine = Chem.AddHs(
        Chem.MolFromSmiles("NCCCNCCCCNCCCN")
    )

    counts = Counter(
        a.GetSymbol() for a in peptide.GetAtoms()
    )
    counts.update(
        a.GetSymbol() for a in acid.GetAtoms()
    )
    counts.update(
        a.GetSymbol() for a in spermine.GetAtoms()
    )

    # Two amide condensations release two H2O.
    counts["H"] -= 4
    counts["O"] -= 2

    # Three protonated Arg plus three protonated
    # remaining Spermine nitrogens.
    charge = 6
    counts["H"] += charge

    require(
        +counts == Counter({
            "C": 58, "H": 114, "N": 20, "O": 8
        }),
        "Independent composition check failed"
    )

    return +counts, charge


def get_points(mol, cid):
    conf = mol.GetConformer(cid)
    return np.asarray([
        list(conf.GetAtomPosition(i))
        for i in range(mol.GetNumAtoms())
    ])


def main():
    with MANIFEST.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = [
            r for r in csv.DictReader(f)
            if r["peptide_id"] == PID
        ]

    require(len(rows) == 1, "Cohort ID mismatch")
    row = rows[0]

    require(
        (
            row["sequence"],
            row["n_terminus"],
            row["c_terminus"]
        ) == (SEQ, "C10", "Spr"),
        "Cohort chemistry mismatch"
    )

    require(
        not OUT.exists(),
        f"Candidate already exists: {OUT}"
    )

    cif = Path(row["af3_model_cif"])
    require(
        cif.is_file() and RAW.is_file(),
        "Missing source file"
    )

    raw = json.loads(RAW.read_text())
    require(
        raw["nTerminus"]["name"] == "C10"
        and raw["cTerminus"]["name"] == "Spr",
        "DBAASP modification mismatch"
    )

    for field in (
        "intrachainBonds", "interchainBonds",
        "coordinationBonds", "unusualAminoAcids"
    ):
        require(
            not raw.get(field),
            f"Unresolved source chemistry: {field}"
        )

    dec, dec_ids, dec_keep, dec_names = make_decanoyl()
    spr, spr_ids, spr_keep, spr_names = make_spermine()

    fixer = PDBFixer(filename=str(cif))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    require(
        not fixer.nonstandardResidues,
        "Nonstandard AF3 residues"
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
        and len(residues) == len(SEQ),
        "AF3 chain/residue mismatch"
    )

    require(
        residues[0].name == "PRO"
        and residues[-1].name == "ARG",
        "Incorrect terminal residue identity"
    )

    xyz = np.asarray([
        [p.x, p.y, p.z]
        for p in fixer.positions.value_in_unit(
            unit.angstrom
        )
    ])

    first, last = residues[0], residues[-1]
    fa = {a.name: a for a in first.atoms()}
    la = {a.name: a for a in last.atoms()}

    n, ca, cd = fa["N"], fa["CA"], fa["CD"]
    c, o, oxt = la["C"], la["O"], la["OXT"]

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
        len(n_h) == 2,
        f"Proline N should have two H, got {len(n_h)}"
    )

    original_co = distance(
        xyz[c.index], xyz[o.index]
    )

    require(
        1.17 <= original_co <= 1.34,
        f"Invalid AF3 terminal C=O: {original_co:.3f}"
    )

    remove_c = {oxt}
    for a, b in bonds:
        if a == oxt and b.element.symbol == "H":
            remove_c.add(b)
        if b == oxt and a.element.symbol == "H":
            remove_c.add(a)

    removed = set(n_h) | remove_c

    # ----------------------------------------------
    # N-terminal tertiary amide at proline nitrogen
    # ----------------------------------------------
    npos = xyz[n.index]

    direction = -geo.norm(
        geo.norm(xyz[ca.index] - npos)
        + geo.norm(xyz[cd.index] - npos)
    )

    dec_heavy = [
        i for i in dec_keep
        if dec.GetAtomWithIdx(i).GetSymbol() != "H"
    ]

    original_heavy_n = np.asarray([
        xyz[a.index]
        for a in atoms
        if a.element.symbol != "H"
        and a != n
        and a not in remove_c
    ])

    best_dec = None

    for cid in dec_ids:
        pts = get_points(dec, cid)
        reference = geo.norm(pts[1] - pts[0])
        rotation = geo.alignment(reference, direction)
        relative = (pts - pts[0]) @ rotation.T

        # Explore rotation around the N-C(=O) bond.
        for angle_deg in range(0, 360, 30):
            theta = math.radians(angle_deg)
            placed = np.asarray([
                npos + geo.rotate(
                    point, direction, theta
                )
                for point in relative
            ])

            cn = distance(npos, placed[1])
            if not 1.25 <= cn <= 1.50:
                continue

            clearance = float(np.linalg.norm(
                placed[dec_heavy, None, :]
                - original_heavy_n[None, :, :],
                axis=2
            ).min())

            if (
                best_dec is None
                or clearance > best_dec[0]
            ):
                best_dec = (
                    clearance, placed, cid, angle_deg, cn
                )

    require(
        best_dec is not None,
        "No N-decanoyl placement found"
    )

    dec_clear, dec_xyz, dec_cid, dec_rot, dec_cn = best_dec
    require(
        dec_clear >= 1.65,
        f"Decanoyl clash: {dec_clear:.3f} A"
    )

    # ----------------------------------------------
    # C-terminal Spermine amide
    # ----------------------------------------------
    carbon = xyz[c.index]
    oxygen = xyz[o.index]

    desired_n = carbon - 1.335 * base.unitvec(
        base.unitvec(oxygen - carbon)
        + base.unitvec(xyz[la["CA"].index] - carbon)
    )

    spr_heavy = [
        i for i in spr_keep
        if spr.GetAtomWithIdx(i).GetSymbol() != "H"
    ]

    original_heavy_c = np.asarray([
        xyz[a.index]
        for a in atoms
        if a.element.symbol != "H"
        and a not in remove_c
        and a not in (c, o)
    ])

    best_spr = None

    for cid in spr_ids:
        pts = get_points(spr, cid)

        rotation, shift = base.align(
            pts[[1, 2, 3]],
            np.asarray([carbon, oxygen, desired_n])
        )

        placed = pts @ rotation + shift
        placed += carbon - placed[1]

        cn = distance(carbon, placed[3])
        if not 1.25 <= cn <= 1.50:
            continue

        u = oxygen - carbon
        v = placed[3] - carbon

        ocn = float(np.degrees(np.arccos(np.clip(
            np.dot(u, v)
            / (np.linalg.norm(u) * np.linalg.norm(v)),
            -1.0, 1.0
        ))))

        if not 110 <= ocn <= 135:
            continue

        peptide_clear = float(np.linalg.norm(
            placed[spr_heavy, None, :]
            - original_heavy_c[None, :, :],
            axis=2
        ).min())

        cap_clear = float(np.linalg.norm(
            placed[spr_heavy, None, :]
            - dec_xyz[dec_heavy][None, :, :],
            axis=2
        ).min())

        clearance = min(peptide_clear, cap_clear)

        if (
            best_spr is None
            or clearance > best_spr[0]
        ):
            best_spr = (
                clearance, placed, cid, cn, ocn,
                peptide_clear, cap_clear
            )

    require(
        best_spr is not None,
        "No C-spermine amide placement found"
    )

    (
        spr_clear, spr_xyz, spr_cid,
        spr_cn, spr_ocn, peptide_clear,
        intercap_clear
    ) = best_spr

    require(
        spr_clear >= 1.65,
        f"Spermine clash: {spr_clear:.3f} A"
    )

    # ----------------------------------------------
    # Rebuild combined topology
    # ----------------------------------------------
    top = Topology()
    source_map = {}
    dec_map = {}
    spr_map = {}
    new_xyz = []

    for chain in old_top.chains():
        new_chain = top.addChain(chain.id)

        for res in chain.residues():
            new_res = top.addResidue(
                res.name, new_chain,
                id=res.id,
                insertionCode=res.insertionCode
            )

            existing = set()

            for atom in res.atoms():
                if atom in removed:
                    continue

                source_map[atom] = top.addAtom(
                    atom.name, atom.element, new_res
                )
                new_xyz.append(xyz[atom.index])
                existing.add(atom.name)

            if res == first:
                for i in dec_keep:
                    name = dec_names[i]
                    require(
                        name not in existing,
                        f"Duplicate atom name: {name}"
                    )

                    symbol = dec.GetAtomWithIdx(i).GetSymbol()

                    dec_map[i] = top.addAtom(
                        name, base.ELEMENTS[symbol], new_res
                    )
                    new_xyz.append(dec_xyz[i])
                    existing.add(name)

            if res == last:
                for i in spr_keep:
                    name = spr_names[i]
                    require(
                        name not in existing,
                        f"Duplicate atom name: {name}"
                    )

                    symbol = spr.GetAtomWithIdx(i).GetSymbol()

                    spr_map[i] = top.addAtom(
                        name, base.ELEMENTS[symbol], new_res
                    )
                    new_xyz.append(spr_xyz[i])
                    existing.add(name)

    for a, b in bonds:
        if a in source_map and b in source_map:
            top.addBond(source_map[a], source_map[b])

    top.addBond(source_map[n], dec_map[1])
    top.addBond(source_map[c], spr_map[3])

    def add_cap_bonds(mol, mapping, names):
        recorded = []

        for bond in mol.GetBonds():
            i = bond.GetBeginAtomIdx()
            j = bond.GetEndAtomIdx()

            if i not in mapping or j not in mapping:
                continue

            top.addBond(mapping[i], mapping[j])
            recorded.append([
                names[i], names[j],
                str(bond.GetBondType())
            ])

        return recorded

    dec_bonds = add_cap_bonds(
        dec, dec_map, dec_names
    )
    spr_bonds = add_cap_bonds(
        spr, spr_map, spr_names
    )

    final_atoms = list(top.atoms())
    new_xyz = np.asarray(new_xyz)

    expected, charge = expected_composition()
    actual = Counter(
        a.element.symbol for a in final_atoms
    )

    require(
        actual == expected,
        f"Formula mismatch: {actual} != {expected}"
    )
    require(
        len(final_atoms) == len(new_xyz) == 200,
        "Unexpected final atom count"
    )
    require(
        np.isfinite(new_xyz).all(),
        "Invalid final coordinates"
    )

    electrons = sum(
        a.element.atomic_number
        for a in final_atoms
    ) - charge

    require(
        electrons % 2 == 0,
        "Invalid singlet electron parity"
    )

    # ----------------------------------------------
    # Save candidate, not yet independent QC PASS
    # ----------------------------------------------
    OUT.mkdir(parents=True, exist_ok=False)

    pdb = OUT / f"{PID}_pH7.4.pdb"
    xyz_file = OUT / f"{PID}_pH7.4.xyz"

    positions = unit.Quantity(
        [Vec3(*(p / 10)) for p in new_xyz],
        unit.nanometer
    )

    with pdb.open("x") as f:
        PDBFile.writeFile(
            top, positions, f, keepIds=True
        )

    with xyz_file.open("x") as f:
        f.write(f"{len(final_atoms)}\n")
        f.write(
            f"{PID} charge={charge} multiplicity=1\n"
        )

        for a, p in zip(final_atoms, new_xyz):
            f.write(
                f"{a.element.symbol:2s} "
                f"{p[0]:16.8f} "
                f"{p[1]:16.8f} "
                f"{p[2]:16.8f}\n"
            )

    (OUT / "charge.txt").write_text(
        f"{charge}\n"
    )
    (OUT / "multiplicity.txt").write_text(
        "1\n"
    )

    meta = {
        "peptide_id": PID,
        "sequence": SEQ,
        "gnn_split": row["gnn_split"],
        "n_terminus": "C10",
        "c_terminus": "Spr",
        "chemistry": (
            "Decanoyl-Pro-N; "
            "peptide-C(=O)-NH-(CH2)3-"
            "NH2+-(CH2)4-NH2+-(CH2)3-NH3+"
        ),
        "protonation_assumption": (
            "3 Arg and 3 remaining spermine "
            "nitrogens protonated at pH 7.4; "
            "N-terminal Pro acyl N neutral"
        ),
        "charge": charge,
        "multiplicity": 1,
        "pH_assumption": 7.4,
        "source_cif": str(cif),
        "source_cif_sha256": base.sha(cif),
        "source_raw_sha256": base.sha(RAW),
        "xyz_sha256": base.sha(xyz_file),
        "atom_counts": dict(actual),
        "af3_heavy_coordinates_preserved": True,
        "n_terminal_proline_original_h_removed": 2,
        "c_terminal_oxt_removed": True,
        "decanoyl_proxy_smiles": DECANOYL_PROXY,
        "decanoyl_atom_names": {
            str(i): dec_names[i] for i in dec_keep
        },
        "decanoyl_bonds": dec_bonds,
        "spermine_proxy_smiles": SPERMINE_PROXY,
        "spermine_atom_names": {
            str(i): spr_names[i] for i in spr_keep
        },
        "spermine_bonds": spr_bonds,
        "decanoyl_CN_A": dec_cn,
        "spermine_CN_A": spr_cn,
        "spermine_OCN_angle_deg": spr_ocn,
        "decanoyl_peptide_clearance_A": dec_clear,
        "spermine_peptide_clearance_A": peptide_clear,
        "intercap_clearance_A": intercap_clear,
        "decanoyl_conformer_id": dec_cid,
        "decanoyl_rotation_deg": dec_rot,
        "spermine_conformer_id": spr_cid,
        "status": (
            "STRUCTURE_CANDIDATE_INDEPENDENT_QC_PENDING"
        ),
        "limitations": (
            "Single AF3-based initial conformer. "
            "Spermine microstate and conformation are "
            "model assumptions. Independent chemical "
            "and stereochemical QC required before xTB."
        ),
    }

    (OUT / "metadata.json").write_text(
        json.dumps(meta, indent=2) + "\n"
    )
    (OUT / "_PREP_COMPLETE").touch()

    print(
        f"PREPARED {PID} "
        f"q={charge:+d} "
        f"atoms={len(final_atoms)} "
        f"decanoyl_CN={dec_cn:.3f}A "
        f"spermine_CN={spr_cn:.3f}A "
        f"decanoyl_clearance={dec_clear:.2f}A "
        f"spermine_clearance={spr_clear:.2f}A"
    )
    print("C10_SPR1_PREPARATION_COMPLETED")
    print("INDEPENDENT_QC_PENDING")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
