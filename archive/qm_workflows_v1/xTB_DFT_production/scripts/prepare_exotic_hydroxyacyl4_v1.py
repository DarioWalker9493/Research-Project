#!/usr/bin/env python3
"""Prepare four 3R-hydroxy-fatty-acyl peptides; no xTB."""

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

import prepare_exotic_i3ca6_v1 as geometry

ROOT = Path(__file__).resolve().parents[4]
COHORT = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
RAW = ROOT / "data/raw/dbaasp/peptides"
OUT = ROOT / "data/qm/msa_free/exotic_hydroxyacyl4_prepared_v1"

TARGETS = {
    "dbaaspn_18514": (
        "LELL", "3-OH-11-Me-C13", 13, (11,)
    ),
    "dbaaspn_5449": (
        "ELLVDLL", "3-OH-11-Me-C13", 13, (11,)
    ),
    "dbaaspn_5507": (
        "EL", "3-OH-11-Me-C13", 13, (11,)
    ),
    "dbaaspn_5514": (
        "ELLL", "3-OH-8,10-Me-C12", 12, (8, 10)
    ),
}

ELEMENTS = {
    "C": element.carbon,
    "N": element.nitrogen,
    "O": element.oxygen,
    "H": element.hydrogen,
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def make_fragment(main_chain, branches):
    """Primary amide proxy, with defined 3R stereochemistry.

    N-C(=O)-C2-C3(OH)-... is used for geometry.
    Proxy N is replaced by the real peptide N.
    """

    rw = Chem.RWMol()
    labels = {}

    def atom(symbol, label):
        idx = rw.AddAtom(Chem.Atom(symbol))
        labels[idx] = label
        return idx

    n = atom("N", "PROXY_N")
    ac = atom("C", "AC")
    ao = atom("O", "AO")

    rw.AddBond(n, ac, Chem.BondType.SINGLE)
    rw.AddBond(ac, ao, Chem.BondType.DOUBLE)

    prev = ac
    carbon = {}

    for position in range(2, main_chain + 1):
        idx = atom("C", f"FC{position:02d}")
        rw.AddBond(prev, idx, Chem.BondType.SINGLE)
        carbon[position] = idx
        prev = idx

    hydroxy_o = atom("O", "FO3")
    rw.AddBond(
        carbon[3], hydroxy_o, Chem.BondType.SINGLE
    )

    for position in branches:
        methyl = atom("C", f"FB{position:02d}")
        rw.AddBond(
            carbon[position],
            methyl,
            Chem.BondType.SINGLE
        )

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)

    c3 = mol.GetAtomWithIdx(carbon[3])
    c3.SetChiralTag(
        Chem.ChiralType.CHI_TETRAHEDRAL_CCW
    )
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    if c3.GetProp("_CIPCode") != "R":
        c3.InvertChirality()
        Chem.AssignStereochemistry(
            mol, cleanIt=True, force=True
        )

    require(
        c3.GetProp("_CIPCode") == "R",
        "C3 stereochemistry is not R"
    )

    # Distal branched stereocenters are deliberately
    # left unspecified, not assigned an invented R/S.
    for position in branches:
        branch_atom = mol.GetAtomWithIdx(
            carbon[position]
        )
        require(
            branch_atom.GetChiralTag()
            == Chem.ChiralType.CHI_UNSPECIFIED,
            "Unexpected assigned branch stereochemistry"
        )

    mol = Chem.AddHs(mol)

    # The proxy primary amide N has two H atoms.
    discard = {n}

    discard.update(
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetSymbol() == "H"
        and a.GetNeighbors()[0].GetIdx() == n
    )

    require(
        len(discard) == 3,
        "Incorrect proxy-N hydrogen count"
    )

    keep = [
        i for i in range(mol.GetNumAtoms())
        if i not in discard
    ]

    hcount = 0
    for i in keep:
        if mol.GetAtomWithIdx(i).GetSymbol() == "H":
            hcount += 1
            labels[i] = f"FH{hcount:02d}"

    params = AllChem.ETKDGv3()
    params.randomSeed = 20261031
    params.numThreads = 2

    ids = list(AllChem.EmbedMultipleConfs(
        mol, numConfs=48, params=params
    ))

    require(
        len(ids) >= 12,
        "Too few fragment conformers"
    )

    optimization = AllChem.MMFFOptimizeMoleculeConfs(
        mol, maxIters=800, numThreads=2
    )

    good = [
        cid
        for cid, (status, energy)
        in zip(ids, optimization)
        if status == 0
    ]

    require(
        bool(good),
        "No converged fatty-acid conformer"
    )

    return mol, good, keep, labels


def expected_formula(sequence):
    """Independent composition from peptide + C14H28O3."""
    pep = Chem.AddHs(
        Chem.MolFromSequence(sequence)
    )

    counts = Counter(
        a.GetSymbol() for a in pep.GetAtoms()
    )

    counts.update({
        "C": 14,
        "H": 28,
        "O": 3,
    })

    # Acid + peptide -> N-acyl peptide + H2O.
    counts["H"] -= 2
    counts["O"] -= 1

    # Protonation at pH ~7.4, N terminus now neutral.
    charge = (
        sequence.count("K")
        + sequence.count("R")
        - sequence.count("D")
        - sequence.count("E")
        - 1
    )

    counts["H"] += charge

    return +counts, charge


def prepare(row, config):
    pid = row["peptide_id"]
    seq, cap, chain_length, branches = config

    cif = Path(row["af3_model_cif"])
    raw = RAW / f"{pid.upper()}.json"
    target = OUT / pid

    require(
        cif.is_file() and raw.is_file(),
        f"{pid}: source file missing"
    )
    require(
        not target.exists(),
        f"{pid}: output already exists"
    )

    source = json.loads(raw.read_text())

    require(
        source["nTerminus"]["name"] == cap,
        f"{pid}: N-terminal annotation mismatch"
    )
    require(
        not source.get("cTerminus"),
        f"{pid}: unexpected C-terminal modification"
    )

    for field in (
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
    ):
        require(
            not source.get(field),
            f"{pid}: unexpected {field}"
        )

    frag, conformers, keep, names = make_fragment(
        chain_length, branches
    )

    fixer = PDBFixer(filename=str(cif))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()

    require(
        not fixer.nonstandardResidues,
        f"{pid}: nonstandard AF3 residues"
    )

    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    old_top = fixer.topology
    atoms = list(old_top.atoms())
    residues = list(old_top.residues())
    bonds = list(old_top.bonds())

    require(
        len(residues) == len(seq),
        f"{pid}: residue count mismatch"
    )

    coordinates = np.array([
        [v.x, v.y, v.z]
        for v in fixer.positions.value_in_unit(
            unit.angstrom
        )
    ])

    first = residues[0]
    first_atoms = {
        a.name: a for a in first.atoms()
    }

    require(
        "N" in first_atoms
        and "CA" in first_atoms,
        f"{pid}: N-terminal backbone incomplete"
    )

    n = first_atoms["N"]
    ca = first_atoms["CA"]

    nh = [
        b if a == n else a
        for a, b in bonds
        if (
            a == n and b.element.symbol == "H"
        ) or (
            b == n and a.element.symbol == "H"
        )
    ]

    require(
        len(nh) == 3,
        f"{pid}: expected 3 original N hydrogens"
    )

    npos = coordinates[n.index]
    nca = float(np.linalg.norm(
        coordinates[ca.index] - npos
    ))

    require(
        1.33 <= nca <= 1.60,
        f"{pid}: source N-CA invalid: {nca:.3f}"
    )

    axis = geometry.norm(
        coordinates[ca.index] - npos
    )

    source_heavy = np.array([
        coordinates[a.index]
        for a in atoms
        if a.element.symbol != "H" and a != n
    ])

    cap_heavy = [
        i for i in keep
        if frag.GetAtomWithIdx(i).GetSymbol() != "H"
    ]

    best = None

    for cid in conformers:
        conf = frag.GetConformer(cid)
        fxyz = np.array([
            list(conf.GetAtomPosition(i))
            for i in range(frag.GetNumAtoms())
        ])

        reference_direction = geometry.norm(
            fxyz[1] - fxyz[0]
        )

        for h in nh:
            initial = geometry.norm(
                coordinates[h.index] - npos
            )

            radial = initial - (
                np.dot(initial, axis) * axis
            )

            if np.linalg.norm(radial) < 1e-8:
                continue

            radial = geometry.norm(radial)

            target_direction = (
                math.cos(2 * math.pi / 3) * axis
                + math.sin(2 * math.pi / 3) * radial
            )

            matrix = geometry.alignment(
                reference_direction,
                target_direction
            )

            relative = (
                fxyz - fxyz[0]
            ) @ matrix.T

            o_rad = (
                relative[2] - relative[1]
            )
            o_rad = geometry.norm(
                o_rad
                - np.dot(
                    o_rad, target_direction
                ) * target_direction
            )

            ca_rad = geometry.norm(
                axis
                - np.dot(
                    axis, target_direction
                ) * target_direction
            )

            for sign in (1, -1):
                wanted = sign * ca_rad

                phi = math.atan2(
                    np.dot(
                        target_direction,
                        np.cross(o_rad, wanted)
                    ),
                    np.dot(o_rad, wanted)
                )

                placed = np.array([
                    npos + geometry.rotate(
                        point, target_direction, phi
                    )
                    for point in relative
                ])

                distances = np.linalg.norm(
                    placed[cap_heavy, None, :]
                    - source_heavy[None, :, :],
                    axis=2,
                )

                clearance = float(distances.min())

                if best is None or clearance > best[0]:
                    best = (
                        clearance, h, placed, cid
                    )

    require(
        best is not None,
        f"{pid}: no valid fragment placement"
    )

    clearance, retained_h, placed, cid = best

    require(
        clearance >= 1.65,
        f"{pid}: steric clash {clearance:.3f} A"
    )

    # Retain one original N hydrogen and reposition it
    # to a normal neutral N-acyl amide N-H geometry.
    new_h_direction = geometry.norm(
        -(
            axis
            + geometry.norm(
                placed[1] - npos
            )
        )
    )

    updated = {
        atom: coordinates[atom.index].copy()
        for atom in atoms
    }
    updated[retained_h] = (
        npos + new_h_direction * 1.01
    )

    removed = set(nh) - {retained_h}

    top = Topology()
    atom_map = {}
    cap_map = {}
    new_xyz = []

    for chain in old_top.chains():
        new_chain = top.addChain(chain.id)

        for res in chain.residues():
            new_res = top.addResidue(
                res.name,
                new_chain,
                id=res.id,
                insertionCode=res.insertionCode
            )

            for atom in res.atoms():
                if atom in removed:
                    continue

                atom_map[atom] = top.addAtom(
                    atom.name, atom.element, new_res
                )
                new_xyz.append(updated[atom])

            if res == first:
                old_names = {
                    a.name for a in new_res.atoms()
                }

                for i in keep:
                    name = names[i]

                    require(
                        name not in old_names,
                        f"{pid}: duplicate atom {name}"
                    )

                    symbol = frag.GetAtomWithIdx(
                        i
                    ).GetSymbol()

                    cap_map[i] = top.addAtom(
                        name, ELEMENTS[symbol], new_res
                    )
                    new_xyz.append(placed[i])
                    old_names.add(name)

    for a, b in bonds:
        if a in atom_map and b in atom_map:
            top.addBond(
                atom_map[a], atom_map[b]
            )

    top.addBond(
        atom_map[n], cap_map[1]
    )

    cap_bonds = []

    for bond in frag.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()

        if i in cap_map and j in cap_map:
            top.addBond(
                cap_map[i], cap_map[j]
            )
            cap_bonds.append({
                "atom1": names[i],
                "atom2": names[j],
                "bond_type": str(bond.GetBondType()),
            })

    output_atoms = list(top.atoms())
    new_xyz = np.asarray(new_xyz)

    expected, charge = expected_formula(seq)

    actual = Counter(
        a.element.symbol
        for a in output_atoms
    )

    require(
        actual == expected,
        f"{pid}: formula mismatch "
        f"{actual} != {expected}"
    )

    require(
        len(output_atoms) == len(new_xyz)
        and np.isfinite(new_xyz).all(),
        f"{pid}: invalid coordinates"
    )

    electrons = sum(
        a.element.atomic_number
        for a in output_atoms
    ) - charge

    require(
        electrons % 2 == 0,
        f"{pid}: charge/multiplicity mismatch"
    )

    nc = float(np.linalg.norm(
        placed[1] - npos
    ))

    require(
        1.25 <= nc <= 1.50,
        f"{pid}: invalid N-acyl C-N {nc:.3f}"
    )

    target.mkdir(parents=True, exist_ok=False)

    pdb = target / f"{pid}_pH7.4.pdb"
    xyz = target / f"{pid}_pH7.4.xyz"

    positions = unit.Quantity(
        [Vec3(*(p / 10)) for p in new_xyz],
        unit.nanometer
    )

    with pdb.open("x") as f:
        PDBFile.writeFile(
            top, positions, f, keepIds=True
        )

    with xyz.open("x") as f:
        f.write(f"{len(output_atoms)}\n")
        f.write(
            f"{pid} charge={charge} multiplicity=1\n"
        )

        for a, p in zip(output_atoms, new_xyz):
            f.write(
                f"{a.element.symbol:2s} "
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
        "n_terminus": cap,
        "c_terminus": "NONE",
        "source_cif": str(cif),
        "source_cif_sha256": geometry.checksum(cif),
        "source_raw_sha256": geometry.checksum(raw),
        "xyz_sha256": geometry.checksum(xyz),
        "charge": charge,
        "multiplicity": 1,
        "pH_assumption": 7.4,
        "fatty_acid_formula": "C14H28O3",
        "fatty_acid_C3_stereochemistry": "R",
        "distal_branch_stereochemistry": "unspecified",
        "peptide_stereochemistry": (
            "All-L AF3/GNN modeling convention"
        ),
        "gageostatin_A_stereo_caveat": (
            "dbaaspn_5449 modeled all-L for dataset "
            "consistency; not asserted to reproduce "
            "literature-described natural D-Val."
            if pid == "dbaaspn_5449" else None
        ),
        "af3_heavy_coordinates_preserved": True,
        "source_N_CA_A": nca,
        "source_N_CA_geometry_note": (
            "Nonideal but preserved; no selective repair"
            if nca < 1.40 else None
        ),
        "acid_main_chain_carbons": chain_length,
        "acid_methyl_branch_positions": list(branches),
        "fragment_smiles": Chem.MolToSmiles(
            Chem.RemoveHs(frag),
            isomericSmiles=True
        ),
        "fragment_atom_names": {
            str(i): names[i] for i in keep
        },
        "fragment_bonds": cap_bonds,
        "atom_counts": dict(actual),
        "amide_CN_distance_A": nc,
        "min_cap_peptide_heavy_distance_A": clearance,
        "selected_conformer_id": cid,
        "status": (
            "STRUCTURE_CANDIDATE_INDEPENDENT_QC_PENDING"
        ),
        "limitations": (
            "One 3D conformer with C3=R. Distal branch "
            "stereochemistry unresolved; natural product "
            "stereochemistry not fully established. "
            "Independent QC required before xTB."
        ),
    }

    (target / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )

    (target / "_PREP_COMPLETE").touch()

    print(
        f"PREPARED {pid} "
        f"q={charge:+d} "
        f"atoms={len(output_atoms)} "
        f"C3=R "
        f"N-CA={nca:.3f}A "
        f"clearance={clearance:.2f}A",
        flush=True
    )


def main():
    with COHORT.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = list(csv.DictReader(f))

    require(
        len(rows) == 41,
        "Frozen cohort mismatch"
    )

    selected = {
        row["peptide_id"]: row
        for row in rows
        if row["peptide_id"] in TARGETS
    }

    require(
        set(selected) == set(TARGETS),
        "Hydroxy-acyl cohort mismatch"
    )

    for pid in sorted(TARGETS):
        row = selected[pid]
        seq, cap, _, _ = TARGETS[pid]

        require(
            (
                row["sequence"],
                row["n_terminus"],
                row["c_terminus"]
            ) == (seq, cap, "NONE"),
            f"{pid}: manifest mismatch"
        )

        prepare(row, TARGETS[pid])

    print("HYDROXYACYL4_PREPARATION_COMPLETED")
    print("INDEPENDENT_QC_PENDING")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
