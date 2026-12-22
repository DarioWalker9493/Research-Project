#!/usr/bin/env python3
"""Prepare two protonated C-terminal ethylenediamine amides. No xTB."""

import csv
import json
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pdbfixer import PDBFixer
from openmm import Vec3, unit
from openmm.app import PDBFile, Topology

import prepare_exotic_dodecyl4_v1 as base

ROOT = Path(__file__).resolve().parents[4]
COHORT = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
RAW = ROOT / "data/raw/dbaasp/peptides"
OUT = ROOT / "data/qm/msa_free/exotic_en2_prepared_v1"

TARGETS = {
    "dbaasps_5550": "GFFALIPKIISSPLFKTLLSAV",
    "dbaasps_5551": "KGFFALIPKIISSPLFKTLLSAV",
}

# Methyl carbon and carbonyl C/O form a temporary
# fitting anchor. They are not added to the peptide.
# The final terminal amine carries charge +1.
FRAGMENT = "CC(=O)NCC[NH3+]"
EN_NEUTRAL = "NCCN"

ATOM_NAMES = {
    3: "NT",
    4: "EC1",
    5: "EC2",
    6: "ENN",
}


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def fragment_library():
    mol = Chem.AddHs(Chem.MolFromSmiles(FRAGMENT))
    require(mol is not None, "Invalid EN fragment")

    require(
        Chem.GetFormalCharge(mol) == 1,
        "EN terminal amine must be protonated"
    )

    require(
        [mol.GetAtomWithIdx(i).GetSymbol()
         for i in range(7)]
        == ["C", "C", "O", "N", "C", "C", "N"],
        "Fragment atom mapping changed"
    )

    ids = list(AllChem.EmbedMultipleConfs(
        mol,
        numConfs=32,
        randomSeed=20261031,
        numThreads=2,
    ))
    require(len(ids) >= 8, "Too few embedded conformers")

    results = AllChem.MMFFOptimizeMoleculeConfs(
        mol,
        maxIters=800,
        numThreads=2,
    )
    good = [
        cid for cid, (status, energy)
        in zip(ids, results)
        if status == 0
    ]
    require(bool(good), "No converged EN conformers")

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

    require(len(keep) == 12, "Incorrect EN atom inventory")

    names = dict(ATOM_NAMES)
    hydrogen_counter = 0
    for i in keep:
        if mol.GetAtomWithIdx(i).GetSymbol() == "H":
            hydrogen_counter += 1
            names[i] = f"EH{hydrogen_counter:02d}"

    require(
        hydrogen_counter == 8,
        "Wrong EN hydrogen count"
    )

    return mol, good, keep, names


def expected_formula(sequence):
    peptide = Chem.AddHs(
        Chem.MolFromSequence(sequence)
    )
    en = Chem.AddHs(
        Chem.MolFromSmiles(EN_NEUTRAL)
    )

    counts = Counter(
        a.GetSymbol() for a in peptide.GetAtoms()
    )
    counts.update(
        a.GetSymbol() for a in en.GetAtoms()
    )

    # Peptide COOH + ethylenediamine -> amide + H2O
    counts["O"] -= 1
    counts["H"] -= 2

    # N-terminus +1; each Lys/Arg +1;
    # free EN amine +1; acidic residues -1.
    q = (
        2
        + sequence.count("K")
        + sequence.count("R")
        - sequence.count("D")
        - sequence.count("E")
    )

    counts["H"] += q
    return +counts, q


def prepare(row, mol, conformers, keep, names):
    pid = row["peptide_id"]
    seq = row["sequence"]
    cif = Path(row["af3_model_cif"])
    raw = RAW / f"{pid.upper()}.json"
    target = OUT / pid

    require(
        cif.is_file() and raw.is_file(),
        f"{pid}: source file missing"
    )
    require(
        not target.exists(),
        f"{pid}: output already exists: {target}"
    )

    record = json.loads(raw.read_text())
    require(
        (record.get("cTerminus") or {}).get("name") == "EN",
        f"{pid}: wrong DBAASP modification"
    )
    require(
        not record.get("nTerminus"),
        f"{pid}: unexpected N-terminal cap"
    )
    for key in (
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
    ):
        require(
            not record.get(key),
            f"{pid}: unexpected {key}"
        )

    fixer = PDBFixer(filename=str(cif))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    require(
        not fixer.nonstandardResidues,
        f"{pid}: nonstandard residues"
    )
    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    top = fixer.topology
    chains = list(top.chains())
    require(len(chains) == 1, "Expected one chain")

    residues = list(top.residues())
    require(
        len(residues) == len(seq),
        f"{pid}: sequence length mismatch"
    )

    atoms = list(top.atoms())
    bonds = list(top.bonds())
    xyz = np.array([
        [p.x, p.y, p.z]
        for p in fixer.positions.value_in_unit(
            unit.angstrom
        )
    ])

    last = residues[-1]
    at = {a.name: a for a in last.atoms()}
    require(
        all(n in at for n in ("CA", "C", "O", "OXT")),
        f"{pid}: missing terminal backbone atoms"
    )

    ca, c, o, oxt = (
        at["CA"], at["C"], at["O"], at["OXT"]
    )

    carbon = xyz[c.index]
    oxygen = xyz[o.index]
    ca_pos = xyz[ca.index]

    co = base.distance(carbon, oxygen)
    ca_c = base.distance(carbon, ca_pos)

    require(
        1.17 <= co <= 1.34,
        f"{pid}: invalid AF3 C=O: {co:.3f} A"
    )
    require(
        1.35 <= ca_c <= 1.65,
        f"{pid}: invalid AF3 CA-C: {ca_c:.3f} A"
    )

    direction = -base.unitvec(
        base.unitvec(oxygen - carbon)
        + base.unitvec(ca_pos - carbon)
    )
    desired_n = carbon + 1.365 * direction

    removed_source = {oxt}
    for a, b in bonds:
        if a == oxt and b.element.symbol == "H":
            removed_source.add(b)
        elif b == oxt and a.element.symbol == "H":
            removed_source.add(a)

    old_heavy = np.array([
        xyz[a.index]
        for a in atoms
        if a.element.symbol != "H"
        and a not in removed_source
        and a not in (c, o)
    ])

    cap_heavy = [
        i for i in keep
        if mol.GetAtomWithIdx(i).GetSymbol() != "H"
    ]

    best = None
    for cid in conformers:
        conf = mol.GetConformer(cid)
        points = np.array([
            list(conf.GetAtomPosition(i))
            for i in range(mol.GetNumAtoms())
        ])

        fit_from = points[[1, 2, 3]]
        fit_to = np.array([
            carbon, oxygen, desired_n
        ])
        rotation, shift = base.align(
            fit_from, fit_to
        )
        placed = points @ rotation + shift
        placed += carbon - placed[1]

        cn = base.distance(carbon, placed[3])

        u = oxygen - carbon
        v = placed[3] - carbon
        angle = float(np.degrees(np.arccos(
            np.clip(
                np.dot(u, v) / (
                    np.linalg.norm(u)
                    * np.linalg.norm(v)
                ),
                -1.0, 1.0,
            )
        )))

        if not (
            1.25 <= cn <= 1.50
            and 110 <= angle <= 135
        ):
            continue

        distances = np.linalg.norm(
            placed[cap_heavy, None, :]
            - old_heavy[None, :, :],
            axis=2,
        )
        clearance = float(distances.min())

        if best is None or clearance > best[0]:
            best = (
                clearance, placed, cid, cn, angle
            )

    require(
        best is not None,
        f"{pid}: no conformer with valid amide geometry"
    )
    clearance, placed, selected, cn, angle = best

    require(
        clearance >= 1.65,
        f"{pid}: steric clash: {clearance:.3f} A"
    )

    new_top = Topology()
    mapping = {}
    added = {}
    new_xyz = []

    for chain in top.chains():
        new_chain = new_top.addChain(chain.id)

        for res in chain.residues():
            new_res = new_top.addResidue(
                res.name,
                new_chain,
                id=res.id,
                insertionCode=res.insertionCode,
            )

            for a in res.atoms():
                if a in removed_source:
                    continue

                mapping[a] = new_top.addAtom(
                    a.name, a.element, new_res
                )
                new_xyz.append(xyz[a.index])

            if res == last:
                original_names = {
                    a.name for a in res.atoms()
                }
                for i in keep:
                    name = names[i]
                    require(
                        name not in original_names,
                        f"{pid}: duplicate atom name {name}"
                    )

                    symbol = mol.GetAtomWithIdx(i).GetSymbol()
                    added[i] = new_top.addAtom(
                        name, base.ELEMENTS[symbol],
                        new_res
                    )
                    new_xyz.append(placed[i])

    for a, b in bonds:
        if a in mapping and b in mapping:
            new_top.addBond(mapping[a], mapping[b])

    # Explicit new terminal C(=O)-N amide bond.
    new_top.addBond(mapping[c], added[3])

    cap_bonds = []
    for bond in mol.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()
        if i in added and j in added:
            new_top.addBond(added[i], added[j])
            cap_bonds.append([
                names[i],
                names[j],
                str(bond.GetBondType()),
            ])

    new_atoms = list(new_top.atoms())
    new_xyz = np.asarray(new_xyz)

    expected, charge = expected_formula(seq)
    observed = Counter(
        a.element.symbol for a in new_atoms
    )
    require(
        observed == expected,
        f"{pid}: formula mismatch: {observed} != {expected}"
    )

    electrons = sum(
        a.element.atomic_number for a in new_atoms
    ) - charge
    require(
        electrons % 2 == 0,
        f"{pid}: unexpected electron parity"
    )

    require(
        len(new_xyz) == len(new_atoms)
        and np.isfinite(new_xyz).all(),
        f"{pid}: invalid atom coordinates"
    )

    coordinates = unit.Quantity(
        [Vec3(*(p / 10)) for p in new_xyz],
        unit.nanometer,
    )

    target.mkdir(parents=True, exist_ok=False)
    pdb = target / f"{pid}_pH7.4.pdb"
    xyz_file = target / f"{pid}_pH7.4.xyz"

    with pdb.open("x") as f:
        PDBFile.writeFile(
            new_top, coordinates, f, keepIds=True
        )

    with xyz_file.open("x") as f:
        f.write(f"{len(new_atoms)}\n")
        f.write(
            f"{pid} charge={charge} multiplicity=1\n"
        )
        for a, p in zip(new_atoms, new_xyz):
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
        "n_terminus": "NONE",
        "c_terminus": "EN",
        "chemical_interpretation": (
            "Peptide-C(=O)-NH-CH2-CH2-NH3+"
        ),
        "protonation_assumption": (
            "Free ethylenediamine terminal N protonated "
            "at pH 7.4; amide N neutral"
        ),
        "charge": charge,
        "multiplicity": 1,
        "pH_assumption": 7.4,
        "source_cif": str(cif),
        "source_cif_sha256": base.sha(cif),
        "source_raw_sha256": base.sha(raw),
        "xyz_sha256": base.sha(xyz_file),
        "atom_counts": dict(observed),
        "af3_heavy_coordinates_preserved": True,
        "af3_terminal_oxt_removed": True,
        "fragment_smiles": FRAGMENT,
        "fragment_atom_names": {
            str(i): names[i] for i in keep
        },
        "fragment_bonds": cap_bonds,
        "terminal_CO_A": co,
        "terminal_CN_A": cn,
        "terminal_OCN_angle_deg": angle,
        "min_cap_peptide_heavy_distance_A": clearance,
        "selected_conformer_id": selected,
        "status": "STRUCTURE_CANDIDATE_INDEPENDENT_QC_PENDING",
        "limitations": (
            "Independent geometry, connectivity, charge, "
            "stereochemistry and provenance QC required; "
            "protonation state is a modeling assumption."
        ),
    }

    (target / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )
    (target / "_PREP_COMPLETE").touch()

    print(
        f"PREPARED {pid} q={charge:+d} "
        f"atoms={len(new_atoms)} "
        f"C-N={cn:.3f}A "
        f"clearance={clearance:.2f}A",
        flush=True,
    )


def main():
    with COHORT.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = list(csv.DictReader(f))

    require(len(rows) == 41, "Frozen cohort mismatch")

    selected = {
        r["peptide_id"]: r
        for r in rows
        if r["c_terminus"] == "EN"
    }

    require(
        {
            pid: r["sequence"]
            for pid, r in selected.items()
        } == TARGETS,
        "EN cohort mismatch"
    )

    mol, conformers, keep, names = fragment_library()

    for pid in sorted(selected):
        prepare(
            selected[pid],
            mol, conformers, keep, names,
        )

    print("EN2_PREPARATION_COMPLETED")
    print("INDEPENDENT_QC_PENDING")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
