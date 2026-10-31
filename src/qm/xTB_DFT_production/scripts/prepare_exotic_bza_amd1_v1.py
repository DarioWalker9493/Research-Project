#!/usr/bin/env python3
"""Prepare benzoylated, C-amidated 3-RW; no xTB."""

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
from openmm.app import PDBFile, Topology, element

import prepare_exotic_i3ca6_v1 as nfit
import prepare_exotic_dodecyl4_v1 as cfit

ROOT = Path(__file__).resolve().parents[4]
PID = "dbaasps_10877"
SEQ = "WRWNRRTGRWRWTGP"
COHORT = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
RAW = ROOT / "data/raw/dbaasp/peptides" / f"{PID.upper()}.json"
OUT = ROOT / "data/qm/msa_free/exotic_bza_amd1_prepared_v1" / PID

BENZOYL_PROXY = "NC(=O)c1ccccc1"
AMIDE_PROXY = "CC(=O)N"

ELEMENTS = {
    "H": element.hydrogen,
    "C": element.carbon,
    "N": element.nitrogen,
    "O": element.oxygen,
    "S": element.sulfur,
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def distance(a, b):
    return float(np.linalg.norm(a - b))


def library(smiles, count, seed):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = 2

    ids = list(AllChem.EmbedMultipleConfs(
        mol, numConfs=count, params=params
    ))
    require(len(ids) >= 4, "Insufficient fragment conformers")

    results = AllChem.MMFFOptimizeMoleculeConfs(
        mol, maxIters=800, numThreads=2
    )
    good = [
        cid for cid, (status, _) in zip(ids, results)
        if status == 0
    ]
    require(bool(good), "No converged fragment conformers")

    return mol, good


def prepare():
    with COHORT.open(newline="", encoding="utf-8-sig") as f:
        rows = [
            r for r in csv.DictReader(f)
            if r["peptide_id"] == PID
        ]

    require(len(rows) == 1, "Peptide missing/duplicated")
    row = rows[0]
    require(
        (row["sequence"], row["n_terminus"], row["c_terminus"])
        == (SEQ, "BZA", "AMD"),
        "Frozen cohort mismatch"
    )

    cif = Path(row["af3_model_cif"])
    require(cif.is_file() and RAW.is_file(), "Source missing")
    require(not OUT.exists(), f"Output already exists: {OUT}")

    source = json.loads(RAW.read_text())
    require(source["nTerminus"]["name"] == "BZA", "Wrong N cap")
    require(source["cTerminus"]["name"] == "AMD", "Wrong C cap")
    for key in (
        "intrachainBonds", "interchainBonds",
        "coordinationBonds", "unusualAminoAcids"
    ):
        require(not source.get(key), f"Unresolved {key}")

    fixer = PDBFixer(filename=str(cif))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    require(not fixer.nonstandardResidues, "Nonstandard AF3 residues")

    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    old_top = fixer.topology
    residues = list(old_top.residues())
    require(len(residues) == len(SEQ), "Residue count mismatch")

    atoms = list(old_top.atoms())
    bonds = list(old_top.bonds())
    xyz = np.asarray([
        [v.x, v.y, v.z]
        for v in fixer.positions.value_in_unit(unit.angstrom)
    ])

    first, last = residues[0], residues[-1]
    fa = {a.name: a for a in first.atoms()}
    la = {a.name: a for a in last.atoms()}

    n, ca = fa["N"], fa["CA"]
    c, o, oxt = la["C"], la["O"], la["OXT"]

    nc_alpha = distance(xyz[n.index], xyz[ca.index])
    terminal_co = distance(xyz[c.index], xyz[o.index])

    require(
        1.35 <= nc_alpha <= 1.60,
        f"Invalid AF3 N-CA: {nc_alpha:.3f} A"
    )
    require(
        1.17 <= terminal_co <= 1.34,
        f"Invalid AF3 terminal C=O: {terminal_co:.3f} A"
    )

    nh = [
        b if a == n else a
        for a, b in bonds
        if (a == n and b.element.symbol == "H")
        or (b == n and a.element.symbol == "H")
    ]
    require(len(nh) == 3, "Expected three N-terminal hydrogens")

    removed_c = {oxt}
    for a, b in bonds:
        if a == oxt and b.element.symbol == "H":
            removed_c.add(b)
        if b == oxt and a.element.symbol == "H":
            removed_c.add(a)

    # -------------------------------------------------
    # Benzoyl N-terminal group
    # -------------------------------------------------
    benz, benz_ids = library(
        BENZOYL_PROXY, 24, 20261031
    )

    require(
        [benz.GetAtomWithIdx(i).GetSymbol() for i in (0, 1, 2)]
        == ["N", "C", "O"],
        "Unexpected benzoyl atom indexing"
    )

    benz_discard = {0}
    benz_discard.update(
        a.GetIdx()
        for a in benz.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() == 0
    )
    require(len(benz_discard) == 3, "Invalid benzoyl proxy N")

    benz_keep = [
        i for i in range(benz.GetNumAtoms())
        if i not in benz_discard
    ]

    benz_names = {1: "BZC", 2: "BZO"}
    for i in range(3, 9):
        benz_names[i] = f"BC{i-2}"

    h_number = 0
    for i in benz_keep:
        if benz.GetAtomWithIdx(i).GetSymbol() == "H":
            h_number += 1
            benz_names[i] = f"BH{h_number:02d}"

    require(h_number == 5, "Incorrect phenyl hydrogens")

    npos = xyz[n.index]
    axis = nfit.norm(xyz[ca.index] - npos)

    peptide_heavy = np.asarray([
        xyz[a.index]
        for a in atoms
        if a.element.symbol != "H"
        and a not in (n, *removed_c)
    ])

    benz_heavy = [
        i for i in benz_keep
        if benz.GetAtomWithIdx(i).GetSymbol() != "H"
    ]

    best_benz = None

    for cid in benz_ids:
        conf = benz.GetConformer(cid)
        points = np.asarray([
            list(conf.GetAtomPosition(i))
            for i in range(benz.GetNumAtoms())
        ])
        ref_dir = nfit.norm(points[1] - points[0])

        for h in nh:
            initial = nfit.norm(xyz[h.index] - npos)
            radial = initial - np.dot(initial, axis) * axis
            if np.linalg.norm(radial) < 1e-8:
                continue
            radial = nfit.norm(radial)

            direction = (
                math.cos(2 * math.pi / 3) * axis
                + math.sin(2 * math.pi / 3) * radial
            )

            matrix = nfit.alignment(ref_dir, direction)
            relative = (points - points[0]) @ matrix.T

            o_rad = relative[2] - relative[1]
            o_rad = nfit.norm(
                o_rad - np.dot(o_rad, direction) * direction
            )
            ca_rad = nfit.norm(
                axis - np.dot(axis, direction) * direction
            )

            for sign in (-1, +1):
                wanted = sign * ca_rad
                angle = math.atan2(
                    np.dot(direction, np.cross(o_rad, wanted)),
                    np.dot(o_rad, wanted)
                )
                placed = np.asarray([
                    npos + nfit.rotate(point, direction, angle)
                    for point in relative
                ])

                nc = distance(npos, placed[1])
                if not 1.25 <= nc <= 1.50:
                    continue

                clearance = float(np.linalg.norm(
                    placed[benz_heavy, None, :]
                    - peptide_heavy[None, :, :],
                    axis=2
                ).min())

                if best_benz is None or clearance > best_benz[0]:
                    best_benz = (
                        clearance, placed, h, cid, nc
                    )

    require(best_benz is not None, "No benzoyl geometry")
    b_clear, b_xyz, retained_nh, b_cid, b_cn = best_benz
    require(
        b_clear >= 1.65,
        f"Benzoyl clash: {b_clear:.3f} A"
    )

    remaining_nh_direction = nfit.norm(
        -(axis + nfit.norm(b_xyz[1] - npos))
    )

    updated = {
        a: xyz[a.index].copy() for a in atoms
    }
    updated[retained_nh] = (
        npos + remaining_nh_direction * 1.01
    )

    removed = (
        (set(nh) - {retained_nh})
        | removed_c
    )

    # -------------------------------------------------
    # C-terminal primary amide
    # -------------------------------------------------
    amd, amd_ids = library(
        AMIDE_PROXY, 12, 20261031
    )

    require(
        [amd.GetAtomWithIdx(i).GetSymbol() for i in range(4)]
        == ["C", "C", "O", "N"],
        "Unexpected amide proxy atom indexing"
    )

    amd_keep = [3] + [
        a.GetIdx()
        for a in amd.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() == 3
    ]
    require(len(amd_keep) == 3, "C-terminal amide needs NH2")

    amd_names = {3: "NT"}
    for number, i in enumerate(amd_keep[1:], 1):
        amd_names[i] = f"HT{number}"

    carbon = xyz[c.index]
    oxygen = xyz[o.index]
    ca_last = xyz[la["CA"].index]

    direction = -cfit.unitvec(
        cfit.unitvec(oxygen - carbon)
        + cfit.unitvec(ca_last - carbon)
    )
    desired_n = carbon + 1.335 * direction

    source_heavy = np.asarray([
        xyz[a.index]
        for a in atoms
        if a.element.symbol != "H"
        and a not in (*removed_c, c, o)
    ])

    best_amd = None

    for cid in amd_ids:
        conf = amd.GetConformer(cid)
        points = np.asarray([
            list(conf.GetAtomPosition(i))
            for i in range(amd.GetNumAtoms())
        ])

        rotation, shift = cfit.align(
            points[[1, 2, 3]],
            np.asarray([carbon, oxygen, desired_n])
        )

        placed = points @ rotation + shift
        placed += carbon - placed[1]

        cn = distance(carbon, placed[3])
        if not 1.25 <= cn <= 1.50:
            continue

        u = oxygen - carbon
        v = placed[3] - carbon
        ocn = float(np.degrees(np.arccos(np.clip(
            np.dot(u, v) / (
                np.linalg.norm(u) * np.linalg.norm(v)
            ),
            -1, 1
        ))))
        if not 110 <= ocn <= 135:
            continue

        clearance = float(np.linalg.norm(
            placed[3] - source_heavy,
            axis=1
        ).min())

        benz_to_amd = float(np.linalg.norm(
            b_xyz[benz_heavy] - placed[3],
            axis=1
        ).min())

        score = min(clearance, benz_to_amd)

        if best_amd is None or score > best_amd[0]:
            best_amd = (
                score, placed, cid, cn, ocn,
                clearance, benz_to_amd
            )

    require(best_amd is not None, "No C-amide geometry")

    (
        a_clear, a_xyz, a_cid, a_cn,
        ocn, peptide_clear, cap_clear
    ) = best_amd

    require(
        a_clear >= 1.65,
        f"C-terminal amide clash: {a_clear:.3f} A"
    )

    # -------------------------------------------------
    # Assemble complete topology and coordinates
    # -------------------------------------------------
    top = Topology()
    mapping = {}
    benz_map = {}
    amd_map = {}
    new_xyz = []

    for chain in old_top.chains():
        new_chain = top.addChain(chain.id)

        for res in chain.residues():
            new_res = top.addResidue(
                res.name, new_chain,
                id=res.id,
                insertionCode=res.insertionCode
            )

            for a in res.atoms():
                if a in removed:
                    continue
                mapping[a] = top.addAtom(
                    a.name, a.element, new_res
                )
                new_xyz.append(updated[a])

            if res == first:
                for i in benz_keep:
                    symbol = benz.GetAtomWithIdx(i).GetSymbol()
                    benz_map[i] = top.addAtom(
                        benz_names[i], ELEMENTS[symbol], new_res
                    )
                    new_xyz.append(b_xyz[i])

            if res == last:
                for i in amd_keep:
                    symbol = amd.GetAtomWithIdx(i).GetSymbol()
                    amd_map[i] = top.addAtom(
                        amd_names[i], ELEMENTS[symbol], new_res
                    )
                    new_xyz.append(a_xyz[i])

    for a, b in bonds:
        if a in mapping and b in mapping:
            top.addBond(mapping[a], mapping[b])

    top.addBond(mapping[n], benz_map[1])
    top.addBond(mapping[c], amd_map[3])

    benz_bonds = []
    for bond in benz.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in benz_map and j in benz_map:
            top.addBond(benz_map[i], benz_map[j])
            benz_bonds.append([
                benz_names[i],
                benz_names[j],
                str(bond.GetBondType())
            ])

    amd_bonds = []
    for bond in amd.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in amd_map and j in amd_map:
            top.addBond(amd_map[i], amd_map[j])
            amd_bonds.append([
                amd_names[i],
                amd_names[j],
                str(bond.GetBondType())
            ])

    output_atoms = list(top.atoms())
    new_xyz = np.asarray(new_xyz)

    # Independent elemental balance from reactants:
    # peptide + benzoic acid + ammonia - 2 water.
    peptide = Chem.AddHs(Chem.MolFromSequence(SEQ))
    acid = Chem.AddHs(Chem.MolFromSmiles("O=C(O)c1ccccc1"))
    ammonia = Chem.AddHs(Chem.MolFromSmiles("N"))

    expected = Counter(
        a.GetSymbol() for a in peptide.GetAtoms()
    )
    expected.update(
        a.GetSymbol() for a in acid.GetAtoms()
    )
    expected.update(
        a.GetSymbol() for a in ammonia.GetAtoms()
    )
    expected["H"] -= 4
    expected["O"] -= 2

    charge = (
        SEQ.count("K") + SEQ.count("R")
        - SEQ.count("D") - SEQ.count("E")
    )

    expected["H"] += charge
    expected = +expected

    actual = Counter(
        a.element.symbol for a in output_atoms
    )

    require(
        actual == expected,
        f"Formula mismatch: {actual} != {expected}"
    )
    require(charge == 5, "Unexpected charge")
    require(
        len(output_atoms) == len(new_xyz)
        and np.isfinite(new_xyz).all(),
        "Atom/coordinate mismatch"
    )

    electrons = sum(
        a.element.atomic_number for a in output_atoms
    ) - charge
    require(electrons % 2 == 0, "Electron parity mismatch")

    OUT.mkdir(parents=True, exist_ok=False)

    pdb = OUT / f"{PID}_pH7.4.pdb"
    xyz_file = OUT / f"{PID}_pH7.4.xyz"

    coordinates = unit.Quantity(
        [Vec3(*(p / 10)) for p in new_xyz],
        unit.nanometer
    )

    with pdb.open("x") as f:
        PDBFile.writeFile(top, coordinates, f, keepIds=True)

    with xyz_file.open("x") as f:
        f.write(f"{len(output_atoms)}\n")
        f.write(f"{PID} charge={charge} multiplicity=1\n")
        for a, point in zip(output_atoms, new_xyz):
            f.write(
                f"{a.element.symbol:2s} "
                f"{point[0]:16.8f} "
                f"{point[1]:16.8f} "
                f"{point[2]:16.8f}\n"
            )

    (OUT / "charge.txt").write_text(f"{charge}\n")
    (OUT / "multiplicity.txt").write_text("1\n")

    metadata = {
        "peptide_id": PID,
        "sequence": SEQ,
        "n_terminus": "BZA",
        "c_terminus": "AMD",
        "chemical_interpretation": (
            "C6H5-C(=O)-NH-peptide-C(=O)-NH2"
        ),
        "pH_assumption": 7.4,
        "charge": charge,
        "multiplicity": 1,
        "source_cif": str(cif),
        "source_cif_sha256": nfit.checksum(cif),
        "source_raw_sha256": nfit.checksum(RAW),
        "xyz_sha256": nfit.checksum(xyz_file),
        "atom_counts": dict(actual),
        "af3_heavy_coordinates_preserved": True,
        "benzoyl_proxy_smiles": BENZOYL_PROXY,
        "benzoyl_atom_names": {
            str(i): benz_names[i] for i in benz_keep
        },
        "benzoyl_bonds": benz_bonds,
        "amd_proxy_smiles": AMIDE_PROXY,
        "amd_atom_names": {
            str(i): amd_names[i] for i in amd_keep
        },
        "amd_bonds": amd_bonds,
        "benzoyl_amide_CN_A": b_cn,
        "terminal_amide_CN_A": a_cn,
        "terminal_OCN_angle_deg": ocn,
        "benzoyl_peptide_clearance_A": b_clear,
        "amd_peptide_clearance_A": peptide_clear,
        "cap_to_cap_clearance_A": cap_clear,
        "selected_benzoyl_conformer": b_cid,
        "selected_amd_conformer": a_cid,
        "state": "STRUCTURE_CANDIDATE_INDEPENDENT_QC_PENDING",
        "limitations": (
            "Initial AF3-based structure, not an xTB-optimized "
            "geometry. Requires independent chemical and "
            "stereochemical input QC."
        ),
    }

    (OUT / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )
    (OUT / "_PREP_COMPLETE").touch()

    print(
        f"PREPARED {PID} "
        f"q={charge:+d} "
        f"atoms={len(output_atoms)} "
        f"BZA_CN={b_cn:.3f}A "
        f"AMD_CN={a_cn:.3f}A "
        f"BZA_clearance={b_clear:.2f}A "
        f"AMD_clearance={a_clear:.2f}A"
    )
    print("BZA_AMD1_PREPARATION_COMPLETED")
    print("INDEPENDENT_QC_PENDING")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    prepare()
