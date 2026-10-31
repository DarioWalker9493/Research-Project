#!/usr/bin/env python3
"""Prepare five C-terminal Ala(P) candidates; no xTB."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from pdbfixer import PDBFixer
from openmm import Vec3, unit
from openmm.app import PDBFile, Topology, element
from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[4]
COHORT = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
RAW = ROOT / "data/raw/dbaasp/peptides"
OUT = ROOT / "data/qm/msa_free/exotic_ap5_prepared_v2"

# Acetyl group is a temporary geometry anchor.
# The final peptide supplies its own carbonyl C/O.
FRAGMENT = "CC(=O)N[C@@H](C)P(=O)([O-])[O-]"
AAP = "C[C@H](N)P(=O)(O)O"

EXPECTED = {
    "dbaasps_23437": "A",
    "dbaasps_23438": "R",
    "dbaasps_23439": "C",
    "dbaasps_23440": "M",
    "dbaasps_23450": "AAA",
}

NAMES = {
    3: "NT", 4: "PTA", 5: "PTM",
    6: "PTP", 7: "PTO",
    8: "PT1", 9: "PT2",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def unitvec(v):
    n = float(np.linalg.norm(v))
    if n < 1e-8:
        raise ValueError("Degenerate vector")
    return v / n


def align(p, q):
    """Rigid alignment without reflection."""
    p0, q0 = p.mean(axis=0), q.mean(axis=0)
    u, _, vt = np.linalg.svd(
        (p - p0).T @ (q - q0)
    )
    d = np.linalg.det(u @ vt)
    rot = u @ np.diag([1, 1, d]) @ vt
    assert np.linalg.det(rot) > 0.9999
    return rot, q0 - p0 @ rot


def fragment_conformers():
    mol = Chem.AddHs(
        Chem.MolFromSmiles(FRAGMENT)
    )

    assert mol.GetAtomWithIdx(4).GetProp(
        "_CIPCode"
    ) == "R"

    symbols = [
        mol.GetAtomWithIdx(i).GetSymbol()
        for i in range(10)
    ]
    assert symbols == [
        "C", "C", "O", "N", "C",
        "C", "P", "O", "O", "O"
    ]

    ids = list(AllChem.EmbedMultipleConfs(
        mol,
        numConfs=32,
        randomSeed=20261031,
        numThreads=1,
    ))
    assert len(ids) == 32

    results = AllChem.UFFOptimizeMoleculeConfs(
        mol,
        numThreads=1,
        maxIters=600,
    )
    ids = [
        i for i, result in zip(ids, results)
        if result[0] == 0
    ]
    assert ids, "No converged reference conformers"

    # Remove surrogate acetyl C/O and CH3.
    removed = {0, 1, 2}

    for atom in mol.GetAtoms():
        if (
            atom.GetAtomicNum() == 1
            and atom.GetNeighbors()[0].GetIdx() == 0
        ):
            removed.add(atom.GetIdx())

    keep = [
        i for i in range(mol.GetNumAtoms())
        if i not in removed
    ]
    assert len(keep) == 12

    return mol, ids, keep


def expected_formula(seq):
    peptide = Chem.AddHs(
        Chem.MolFromSequence(seq)
    )
    acid = Chem.AddHs(
        Chem.MolFromSmiles(AAP)
    )

    counts = Counter(
        a.GetSymbol() for a in peptide.GetAtoms()
    )
    counts.update(
        a.GetSymbol() for a in acid.GetAtoms()
    )

    # Condensation: -H2O
    counts["O"] -= 1
    counts["H"] -= 2

    # Ionization model:
    # N-terminus +1, basic/acidic sidechains,
    # phosphonate -2.
    counts["H"] += (
        1 + seq.count("K") + seq.count("R")
        - seq.count("D") - seq.count("E")
        - 2
    )

    return +counts


def prepare(row, mol, conformers, keep):
    pid = row["peptide_id"]
    seq = row["sequence"]
    cif = Path(row["af3_model_cif"])
    raw = RAW / f"{pid.upper()}.json"

    assert cif.is_file() and raw.is_file()

    source = json.loads(
        raw.read_text(encoding="utf-8")
    )
    assert (
        source.get("cTerminus") or {}
    ).get("name") == "A(P)"
    assert not source.get("nTerminus")

    for key in (
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
    ):
        assert not source.get(key), (pid, key)

    target = OUT / pid

    if target.exists():
        if not (
            target / "_PREP_COMPLETE"
        ).is_file():
            raise FileExistsError(
                f"Incomplete output: {target}"
            )

        old = json.loads(
            (target / "metadata.json").read_text()
        )
        assert old["source_cif_sha256"] == sha(cif)
        assert old["source_raw_sha256"] == sha(raw)
        assert old["xyz_sha256"] == sha(
            target / f"{pid}_pH7.4.xyz"
        )
        print("SKIP verified", pid)
        return

    fixer = PDBFixer(filename=str(cif))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    assert not fixer.nonstandardResidues

    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    top = fixer.topology
    residues = list(top.residues())
    assert len(residues) == len(seq)

    atoms = list(top.atoms())
    bonds = list(top.bonds())
    xyz = np.array([
        [v.x, v.y, v.z]
        for v in fixer.positions.value_in_unit(
            unit.angstrom
        )
    ])

    last = residues[-1]
    named = {a.name: a for a in last.atoms()}
    assert all(
        n in named for n in ("CA", "C", "O", "OXT")
    )

    c, o, ca, oxt = [
        named[n] for n in ("C", "O", "CA", "OXT")
    ]

    removed = {oxt}
    for a, b in bonds:
        if a == oxt and b.element.symbol == "H":
            removed.add(b)
        if b == oxt and a.element.symbol == "H":
            removed.add(a)

    carbon = xyz[c.index].copy()
    original_oxygen = xyz[o.index].copy()

    # The original AF3 terminal carbonyl geometry
    # may be unphysical. Reconstruct an approximately
    # trigonal-planar C-terminal carbonyl frame.
    ca_direction = unitvec(xyz[ca.index] - carbon)
    original_o_direction = unitvec(
        original_oxygen - carbon
    )

    perpendicular = (
        original_o_direction
        - np.dot(original_o_direction, ca_direction)
        * ca_direction
    )
    perpendicular = unitvec(perpendicular)

    o_direction = (
        -0.5 * ca_direction
        + (np.sqrt(3.0) / 2.0) * perpendicular
    )
    n_direction = -unitvec(
        o_direction + ca_direction
    )

    desired_o = carbon + 1.26 * o_direction
    desired_n = carbon + 1.43 * n_direction

    anchors = np.array([
        carbon, desired_o, desired_n
    ])

    peptide_heavy = np.array([
        xyz[a.index]
        for a in atoms
        if a.element.symbol != "H"
        and a not in removed
        and a not in (c, o)
    ])

    best = None

    for conf_id in conformers:
        conf = mol.GetConformer(conf_id)
        points = np.array([
            list(conf.GetAtomPosition(i))
            for i in range(mol.GetNumAtoms())
        ])

        rot, shift = align(
            points[[1, 2, 3]], anchors
        )
        placed = points @ rot + shift

        # Anchor the template carbonyl carbon
        # exactly to the AF3 peptide carbonyl C.
        placed += carbon - placed[1]

        heavy_ids = [
            i for i in keep
            if mol.GetAtomWithIdx(i).GetAtomicNum() > 1
        ]

        distances = np.linalg.norm(
            placed[heavy_ids, None, :]
            - peptide_heavy[None, :, :],
            axis=2,
        )
        clearance = float(distances.min())
        nc = float(np.linalg.norm(
            placed[3] - carbon
        ))

        if 1.25 <= nc <= 1.50:
            if best is None or clearance > best[0]:
                best = (
                    clearance, placed, conf_id, nc
                )

    assert best is not None, (
        f"{pid}: no acceptable conformer"
    )

    clearance, placed, conf_id, nc = best

    # Enforce chemically plausible local geometry.
    original_co = float(np.linalg.norm(
        original_oxygen - carbon
    ))
    repaired_co = float(np.linalg.norm(
        placed[2] - carbon
    ))
    pc = float(np.linalg.norm(
        placed[4] - placed[6]
    ))

    carbonyl_angle = float(np.degrees(np.arccos(
        np.clip(
            np.dot(
                unitvec(placed[2] - carbon),
                unitvec(placed[3] - carbon),
            ),
            -1.0, 1.0,
        )
    )))

    if not 1.74 <= pc <= 1.92:
        raise ValueError(
            f"{pid}: invalid P-C distance {pc:.3f} A"
        )
    if not 1.17 <= repaired_co <= 1.34:
        raise ValueError(
            f"{pid}: invalid C=O distance "
            f"{repaired_co:.3f} A"
        )
    if not 110 <= carbonyl_angle <= 135:
        raise ValueError(
            f"{pid}: invalid O-C-N angle "
            f"{carbonyl_angle:.2f} deg"
        )

    # Explicitly replace only the terminal carbonyl O.
    # Other original AF3 heavy atoms are preserved.
    xyz[o.index] = placed[2].copy()

    if clearance < 1.65:
        raise ValueError(
            f"{pid}: cap clash {clearance:.3f} A"
        )

    fresh = Topology()
    mapping = {}
    cap_atoms = {}
    positions = []

    atom_names = dict(NAMES)
    h_counter = 0

    for i in keep:
        if mol.GetAtomWithIdx(i).GetAtomicNum() == 1:
            h_counter += 1
            atom_names[i] = f"PH{h_counter}"

    symbols = {
        "C": element.carbon,
        "H": element.hydrogen,
        "N": element.nitrogen,
        "O": element.oxygen,
        "P": element.phosphorus,
    }

    for chain in top.chains():
        chain_new = fresh.addChain(chain.id)

        for res in chain.residues():
            res_new = fresh.addResidue(
                res.name, chain_new,
                id=res.id,
                insertionCode=res.insertionCode,
            )

            for atom in res.atoms():
                if atom in removed:
                    continue

                mapping[atom] = fresh.addAtom(
                    atom.name, atom.element, res_new
                )
                positions.append(xyz[atom.index])

            if res == last:
                for i in keep:
                    sym = mol.GetAtomWithIdx(i).GetSymbol()
                    cap_atoms[i] = fresh.addAtom(
                        atom_names[i], symbols[sym], res_new
                    )
                    positions.append(placed[i])

    for a, b in bonds:
        if a in mapping and b in mapping:
            fresh.addBond(mapping[a], mapping[b])

    fresh.addBond(mapping[c], cap_atoms[3])

    reference_bonds = []
    for bond in mol.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()
        if i in cap_atoms and j in cap_atoms:
            fresh.addBond(cap_atoms[i], cap_atoms[j])
            reference_bonds.append([
                atom_names[i],
                atom_names[j],
                str(bond.GetBondType()),
            ])

    final_atoms = list(fresh.atoms())
    formula = Counter(
        a.element.symbol for a in final_atoms
    )

    assert formula == expected_formula(seq), (
        pid, formula, expected_formula(seq)
    )
    assert formula["P"] == 1
    assert np.isfinite(positions).all()

    charge = (
        1 + seq.count("K") + seq.count("R")
        - seq.count("D") - seq.count("E")
        - 2
    )

    electrons = sum(
        a.element.atomic_number for a in final_atoms
    ) - charge
    assert electrons % 2 == 0

    coords = unit.Quantity(
        [Vec3(*(p / 10)) for p in positions],
        unit.nanometer,
    )

    target.mkdir(parents=True, exist_ok=False)
    pdb = target / f"{pid}_pH7.4.pdb"
    xyz_path = target / f"{pid}_pH7.4.xyz"

    with pdb.open("x") as f:
        PDBFile.writeFile(
            fresh, coords, f, keepIds=True
        )

    with xyz_path.open("x") as f:
        f.write(
            f"{len(final_atoms)}\n"
            f"{pid} charge={charge} multiplicity=1\n"
        )
        for atom, pos in zip(final_atoms, positions):
            f.write(
                f"{atom.element.symbol:2s} "
                f"{pos[0]:16.8f} "
                f"{pos[1]:16.8f} "
                f"{pos[2]:16.8f}\n"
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
        "c_terminus": "A(P)",
        "source_cif_sha256": sha(cif),
        "source_raw_sha256": sha(raw),
        "xyz_sha256": sha(xyz_path),
        "charge": charge,
        "multiplicity": 1,
        "pH_assumption": 7.4,
        "phosphonate_protonation": "-2",
        "ap_stereochemistry": (
            "R: verified for alafosfalin; "
            "working hypothesis for other peptides"
        ),
        "fragment_smiles": FRAGMENT,
        "fragment_optimization": "UFF",
        "terminal_carbonyl_oxygen_reconstructed": True,
        "original_terminal_CO_distance_A": original_co,
        "repaired_terminal_CO_distance_A": repaired_co,
        "phosphonate_PC_distance_A": pc,
        "carbonyl_OCN_angle_deg": carbonyl_angle,
        "coordinate_preservation_exception": (
            "Terminal carbonyl O reconstructed from "
            "UFF reference geometry; all other original "
            "AF3 heavy-atom positions retained."
        ),
        "fragment_atom_names": {
            str(i): atom_names[i] for i in keep
        },
        "fragment_bonds": reference_bonds,
        "amide_C_N_length_A": nc,
        "minimum_cap_peptide_heavy_separation_A":
            clearance,
        "embedded_conformer_id": conf_id,
        "atom_counts": dict(formula),
        "status": (
            "STRUCTURE_CANDIDATE_PRE_QC_PASS_"
            "XTB_NOT_STARTED"
        ),
        "limitations": (
            "Independent chemistry and stereochemistry "
            "QC required before xTB. Alternative "
            "phosphonate protonation remains possible."
        ),
    }

    (target / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )
    (target / "_PREP_COMPLETE").touch()

    print(
        f"PASS {pid} {seq} q={charge:+d} "
        f"atoms={len(final_atoms)} "
        f"clearance={clearance:.2f} A"
    )


def main():
    with COHORT.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        cohort = list(csv.DictReader(f))

    assert len(cohort) == 41

    selected = {
        r["peptide_id"]: r
        for r in cohort
        if r["c_terminus"] == "A(P)"
    }

    assert {
        pid: row["sequence"]
        for pid, row in selected.items()
    } == EXPECTED

    mol, conformers, keep = fragment_conformers()

    for pid in sorted(selected):
        prepare(selected[pid], mol, conformers, keep)

    print(
        "AP5_STRUCTURE_CANDIDATES_PREPARED "
        "(NO_XTB_EXECUTED)"
    )


if __name__ == "__main__":
    main()
