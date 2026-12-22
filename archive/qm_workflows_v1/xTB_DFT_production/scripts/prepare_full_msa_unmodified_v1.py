#!/usr/bin/env python3
"""Prepare Full-MSA unmodified disulfide peptides for QM.

Preserves original AF3 data.
Validates annotated disulfide topology before and after
PDBFixer heavy-atom/hydrogen completion.
No xTB calculations. No implicit correction of bad S-S pairs.
"""

import argparse
import csv
import hashlib
import json
import os
import tempfile
from pathlib import Path

from pdbfixer import PDBFixer
from openmm import unit
from openmm.app import PDBFile

ROOT = Path(__file__).resolve().parents[4]

MANIFEST = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "full_msa_qm_prescreen_v1.csv"
)

RAW = ROOT / "data/raw/dbaasp/peptides"

OUT = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_prepared_v1"
)

PH = 7.4

AA3 = dict(zip(
    "ACDEFGHIKLMNPQRSTVWY",
    (
        "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU "
        "MET ASN PRO GLN ARG SER THR VAL TRP TYR"
    ).split()
))

AA1 = {v: k for k, v in AA3.items()}


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_manifest():
    with MANIFEST.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    need(len(rows) == 1482, "Prescreen count mismatch")

    rows = [
        r for r in rows
        if r["prescreen_status"] == "PREP_UNMODIFIED"
    ]

    need(len(rows) == 1022, "Unmodified cohort mismatch")
    need(
        len({r["peptide_id"] for r in rows}) == 1022,
        "Duplicate peptide IDs"
    )
    return rows


def get_name(value):
    if isinstance(value, dict):
        return str(value.get("name") or "").strip()
    return str(value or "").strip()


def disulfide_pairs(raw, sequence, expected_count):
    bonds = raw.get("intrachainBonds") or []

    need(
        all(
            get_name(b.get("type")).upper() == "DSB"
            for b in bonds
        ),
        "Unexpected intrachain chemistry"
    )

    need(
        not any((
            raw.get("interchainBonds"),
            raw.get("coordinationBonds"),
            raw.get("unusualAminoAcids"),
        )),
        "Unexpected additional chemistry"
    )

    need(
        len(bonds) == expected_count,
        "Disulfide count mismatch"
    )

    pairs = []
    used = set()

    for bond in bonds:
        a = int(bond["position1"])
        b = int(bond["position2"])

        need(
            1 <= a < b <= len(sequence),
            f"Invalid disulfide positions: {a}-{b}"
        )
        need(
            sequence[a-1] == sequence[b-1] == "C",
            f"Disulfide endpoints not Cys: {a}-{b}"
        )
        need(
            a not in used and b not in used,
            f"Repeated disulfide endpoint: {a}-{b}"
        )

        pairs.append((a, b))
        used.update((a, b))

    return set(pairs)


def residues(topology, sequence):
    chains = list(topology.chains())
    need(len(chains) == 1, "Expected one protein chain")

    res = list(chains[0].residues())

    observed = "".join(
        AA1.get(r.name, "X") for r in res
    )

    need(
        observed == sequence,
        f"AF3 residue sequence mismatch: {observed}"
    )
    return res


def sulfur_atoms(topology, sequence):
    res = residues(topology, sequence)
    atoms = {}

    for i, r in enumerate(res, 1):
        if sequence[i-1] != "C":
            continue

        sg = [a for a in r.atoms() if a.name == "SG"]
        need(len(sg) == 1, f"Cys {i}: SG missing")
        atoms[i] = sg[0]

    return atoms


def topology_ss_pairs(topology, sequence):
    sg = sulfur_atoms(topology, sequence)
    reverse = {atom.index: i for i, atom in sg.items()}
    pairs = set()

    for a, b in topology.bonds():
        if a.index in reverse and b.index in reverse:
            i, j = sorted((reverse[a.index], reverse[b.index]))
            pairs.add((i, j))

    return pairs


def positions_angstrom(fixer):
    return fixer.positions.value_in_unit(unit.angstrom)


def sg_distance(positions, a, b):
    pa = positions[a.index]
    pb = positions[b.index]
    return sum(
        (float(pa[i]) - float(pb[i]))**2
        for i in range(3)
    )**0.5


def ensure_disulfides(fixer, sequence, expected):
    topology = fixer.topology
    sg = sulfur_atoms(topology, sequence)
    positions = positions_angstrom(fixer)

    current = topology_ss_pairs(topology, sequence)

    need(
        current <= expected,
        f"Unexpected S-S connections: {current - expected}"
    )

    for a, b in sorted(expected):
        distance = sg_distance(
            positions, sg[a], sg[b]
        )

        need(
            1.7 <= distance <= 2.5,
            f"Annotated SG-SG {a}-{b}: {distance:.3f} A"
        )

        if (a, b) not in current:
            topology.addBond(sg[a], sg[b])

    actual = topology_ss_pairs(topology, sequence)

    need(
        actual == expected,
        f"S-S topology mismatch: {actual} != {expected}"
    )


def validate_hydrogens(topology, sequence, expected):
    need(
        topology_ss_pairs(topology, sequence) == expected,
        "Disulfide connectivity changed after hydrogenation"
    )

    sg = sulfur_atoms(topology, sequence)
    bonded_cys = {
        i for pair in expected for i in pair
    }

    for i in bonded_cys:
        sulfur = sg[i]

        for a, b in topology.bonds():
            other = (
                b if a == sulfur
                else a if b == sulfur
                else None
            )
            if other is not None:
                need(
                    other.element.symbol != "H",
                    f"Disulfide Cys {i} has S-H bond"
                )


def check_terminal(topology, positions, sequence):
    res = residues(topology, sequence)
    last = {a.name: a for a in res[-1].atoms()}

    for name in ("C", "O", "OXT"):
        need(name in last, f"Missing terminal {name}")

    c = last["C"]
    o = last["O"]
    oxt = last["OXT"]

    d_coxt = sg_distance(positions, c, oxt)
    d_ooxt = sg_distance(positions, o, oxt)

    need(
        1.15 <= d_coxt <= 1.60,
        f"Unphysical C-OXT distance: {d_coxt:.3f}"
    )
    need(
        1.8 <= d_ooxt <= 2.8,
        f"Unphysical O-OXT distance: {d_ooxt:.3f}"
    )

    return {
        "c_oxt_distance_A": round(d_coxt, 4),
        "o_oxt_distance_A": round(d_ooxt, 4),
    }


def nominal_charge(sequence):
    # Standard charged termini cancel. Neutral His and
    # neutral disulfide-linked Cys are assumed at pH 7.4.
    return (
        sequence.count("K")
        + sequence.count("R")
        - sequence.count("D")
        - sequence.count("E")
    )


def write_xyz(path, topology, positions, comment):
    atoms = list(topology.atoms())

    need(
        len(atoms) == len(positions),
        "Atom-position count mismatch"
    )

    with path.open("w") as f:
        f.write(f"{len(atoms)}\n")
        f.write(comment + "\n")

        for atom, point in zip(atoms, positions):
            symbol = atom.element.symbol
            f.write(
                f"{symbol:<3} "
                f"{float(point[0]):16.8f} "
                f"{float(point[1]):16.8f} "
                f"{float(point[2]):16.8f}\n"
            )


def prepare(task_id, row):
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()
    raw_path = RAW / f"{pid}.json"
    cif = Path(row["canonical_ibu_cif"])

    need(cif.is_file(), f"Missing CIF: {cif}")

    raw = json.loads(raw_path.read_text())
    need(
        str(raw.get("sequence", "")).strip().upper()
        == sequence,
        "DBAASP sequence mismatch"
    )

    expected = disulfide_pairs(
        raw, sequence, int(row["disulfide_bond_count"])
    )

    source_sha = sha(cif)
    raw_sha = sha(raw_path)

    out = OUT / pid.lower()

    if out.exists():
        need(
            (out / "_PREP_COMPLETE").is_file(),
            f"Existing incomplete output: {out}"
        )

        meta = json.loads(
            (out / "metadata.json").read_text()
        )

        need(
            meta["source_cif_sha256"] == source_sha
            and meta["raw_json_sha256"] == raw_sha
            and sha(out / "input.xyz")
                == meta["input_xyz_sha256"],
            f"Previously prepared output changed: {pid}"
        )

        print(f"SKIP_VERIFIED {task_id} {pid}")
        return

    fixer = PDBFixer(filename=str(cif))

    residues(fixer.topology, sequence)

    fixer.findMissingResidues()
    fixer.missingResidues = {}

    fixer.findNonstandardResidues()
    need(
        not fixer.nonstandardResidues,
        "Nonstandard residues detected"
    )

    fixer.removeHeterogens(False)

    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    residues(fixer.topology, sequence)

    # Important: explicit covalent S-S topology
    # must exist BEFORE hydrogenation.
    ensure_disulfides(fixer, sequence, expected)

    fixer.addMissingHydrogens(PH)

    topology = fixer.topology
    atoms = list(topology.atoms())
    positions = positions_angstrom(fixer)

    validate_hydrogens(topology, sequence, expected)

    for a, b in expected:
        sg = sulfur_atoms(topology, sequence)
        distance = sg_distance(positions, sg[a], sg[b])
        need(
            1.7 <= distance <= 2.5,
            f"Final S-S distance outlier {a}-{b}: "
            f"{distance:.3f}"
        )

    terminal_qc = check_terminal(
        topology, positions, sequence
    )

    need(
        any(a.element.symbol == "H" for a in atoms),
        "No hydrogens added"
    )

    charge = nominal_charge(sequence)
    multiplicity = 1

    OUT.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        prefix=f".{pid.lower()}_",
        dir=OUT,
    ) as tmp:
        temp = Path(tmp)

        xyz = temp / "input.xyz"
        pdb = temp / "input.pdb"

        write_xyz(
            xyz, topology, positions,
            f"{pid} charge={charge:+d} "
            f"multiplicity=1 pH={PH}"
        )

        with pdb.open("w") as f:
            PDBFile.writeFile(
                topology, fixer.positions, f,
                keepIds=True
            )

        (temp / "charge.txt").write_text(
            f"{charge}\n"
        )
        (temp / "multiplicity.txt").write_text(
            "1\n"
        )

        meta = {
            "peptide_id": pid,
            "prepare_task_id": task_id,
            "sequence": sequence,
            "chemistry": "unmodified_disulfide",
            "source_cif": str(cif),
            "source_cif_sha256": source_sha,
            "raw_json_sha256": raw_sha,
            "input_xyz_sha256": sha(xyz),
            "input_pdb_sha256": sha(pdb),
            "disulfide_pairs_1based": sorted(expected),
            "atom_count": len(atoms),
            "hydrogen_count": sum(
                a.element.symbol == "H" for a in atoms
            ),
            "charge": charge,
            "multiplicity": multiplicity,
            "pH": PH,
            "charge_model": (
                "standard termini, charged K/R/D/E, "
                "neutral histidines and disulfide cysteines"
            ),
            "terminal_qc": terminal_qc,
            "status": "PREPARATION_QC_PASS",
            "chemistry_qc": "STILL_PENDING",
        }

        (temp / "metadata.json").write_text(
            json.dumps(meta, indent=2) + "\n"
        )

        (temp / "input.sha256").write_text(
            f'{meta["input_xyz_sha256"]}  input.xyz\n'
            f'{meta["input_pdb_sha256"]}  input.pdb\n'
        )

        (temp / "_PREP_COMPLETE").write_text(
            "PREPARATION_QC_PASS\n"
        )

        os.rename(temp, out)

    print(
        f"PREP_PASS task={task_id} id={pid} "
        f"atoms={len(atoms)} charge={charge:+d} "
        f"disulfides={len(expected)}"
    )


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--task-id", type=int)
    mode.add_argument("--pilot", type=int)
    args = parser.parse_args()

    rows = read_manifest()

    if args.task_id is not None:
        need(
            0 <= args.task_id < len(rows),
            "Task ID out of range"
        )
        jobs = [(args.task_id, rows[args.task_id])]
    else:
        need(
            1 <= args.pilot <= 10,
            "Pilot must have between 1 and 10 tasks"
        )
        jobs = sorted(
            enumerate(rows),
            key=lambda x: (
                len(x[1]["sequence"]),
                x[1]["peptide_id"],
            ),
        )[:args.pilot]

    print("=== FULL-MSA UNMODIFIED PREPARATION ===")
    print("Cohort:", len(rows))
    print("Selected:", len(jobs))
    print("No xTB calculations")

    for task_id, row in jobs:
        prepare(task_id, row)

    print("SELECTED_PREPARATION_COMPLETE")
    print("CHEMISTRY_QC_STILL_PENDING")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
