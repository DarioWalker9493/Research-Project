#!/usr/bin/env python3
"""Read-only preflight for the 41 Full-MSA contact-review peptides."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from openmm import NonbondedForce, unit
from openmm.app import ForceField, NoCutoff, PDBFile

import prepare_full_msa_unmodified_v1 as prep
import qc_full_msa_unmodified_prepared_v1 as qc
from write_full_msa_severe_pilot_conformers_v1 import (
    min_heavy_distance,
)

ROOT = Path(__file__).resolve().parents[4]
PROVENANCE = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_unmodified_clash_provenance_v1.csv"
)
PROVENANCE_SHA = (
    "1cfc4fe629e12a30edc8630ba5872acb5bbfe38f"
    "96e55d5087e12e77d7d6d2c8"
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def need(condition, message):
    if not condition:
        raise ValueError(message)


def check(task, record, rows, ff):
    row = rows[task]
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    need(
        record["peptide_id"].upper() == pid,
        "Provenance identity mismatch",
    )

    folder = prep.OUT / pid.lower()
    need(
        (folder / "_PREP_COMPLETE").is_file(),
        "Preparation completion marker missing",
    )

    metadata = json.loads(
        (folder / "metadata.json").read_text()
    )

    need(
        metadata["peptide_id"] == pid
        and metadata["sequence"] == sequence
        and int(metadata["prepare_task_id"]) == task
        and metadata["status"] == "PREPARATION_QC_PASS",
        "Prepared metadata mismatch",
    )

    cif = Path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"
    pdb_path = folder / "input.pdb"
    xyz_path = folder / "input.xyz"

    need(
        sha(cif) == metadata["source_cif_sha256"]
        and sha(raw_path) == metadata["raw_json_sha256"]
        and sha(pdb_path) == metadata["input_pdb_sha256"]
        and sha(xyz_path) == metadata["input_xyz_sha256"],
        "SHA256 provenance mismatch",
    )

    raw = json.loads(raw_path.read_text())
    expected = prep.disulfide_pairs(
        raw, sequence, int(row["disulfide_bond_count"])
    )

    need(
        set(map(tuple, metadata["disulfide_pairs_1based"]))
        == expected,
        "Disulfide annotations mismatch",
    )

    pdb = PDBFile(str(pdb_path))
    top = pdb.topology
    atoms = list(top.atoms())

    prep.residues(top, sequence)

    need(
        prep.topology_ss_pairs(top, sequence) == expected,
        "Disulfide topology mismatch",
    )

    elements, x = qc.read_xyz(xyz_path)

    x_pdb = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    need(
        elements == [
            a.element.symbol.upper() for a in atoms
        ]
        and x.shape == x_pdb.shape
        and np.max(np.linalg.norm(x-x_pdb, axis=1)) < 0.003,
        "XYZ/PDB mismatch",
    )

    adjacency = {a.index: set() for a in atoms}

    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    heavy = [
        a.index for a in atoms
        if a.element.symbol != "H"
    ]

    minimum = min_heavy_distance(
        x, heavy, adjacency
    )

    original_min = float(
        record["prepared_min_nonbonded_A"]
    )

    need(
        abs(minimum-original_min) < 0.01,
        "Frozen clash distance not reproduced",
    )

    need(
        1.6 <= minimum < 2.0,
        "Not a contact-review starting structure",
    )

    system = ff.createSystem(
        top,
        nonbondedMethod=NoCutoff,
        constraints=None,
    )

    nb = [
        f for f in system.getForces()
        if isinstance(f, NonbondedForce)
    ]

    need(len(nb) == 1, "NonbondedForce missing")

    charge = sum(
        nb[0].getParticleParameters(i)[0].value_in_unit(
            unit.elementary_charge
        )
        for i in range(len(atoms))
    )

    need(
        abs(charge-int(metadata["charge"])) < 0.01,
        "Force-field charge mismatch",
    )

    print(
        f"FF_READY TASK={task:4d} ID={pid:19s} "
        f"ATOMS={len(atoms):5d} "
        f"SS={len(expected)} "
        f"CHARGE={charge:+.0f} "
        f"MIN_CONTACT={minimum:.4f}",
        flush=True,
    )


def main():
    need(
        sha(PROVENANCE) == PROVENANCE_SHA,
        "Frozen provenance changed",
    )

    with PROVENANCE.open(newline="") as f:
        records = list(csv.DictReader(f))

    need(len(records) == 1022, "Provenance cohort mismatch")

    contacts = sorted(
        (
            r for r in records
            if r["review_status"] == "CONTACT_REVIEW"
        ),
        key=lambda r: int(r["task_id"]),
    )

    need(
        len(contacts) == 41
        and len({r["peptide_id"] for r in contacts}) == 41,
        "Contact cohort mismatch",
    )

    rows = prep.read_manifest()
    ff = ForceField(
        "amber14-all.xml",
        "implicit/gbn2.xml",
    )

    counts = Counter()

    for record in contacts:
        task = int(record["task_id"])
        try:
            check(task, record, rows, ff)
            counts["PASS"] += 1
        except Exception as exc:
            counts["REVIEW"] += 1
            print(
                f"FF_REVIEW TASK={task} "
                f"ID={record['peptide_id']} "
                f"{type(exc).__name__}: {exc}",
                flush=True,
            )

    print("\n=== CONTACT41 PREFLIGHT ===")
    print("TOTAL:", len(contacts))
    print("PASS:", counts["PASS"])
    print("REVIEW:", counts["REVIEW"])
    print("NO_FILES_MODIFIED")
    print("NO_RELAXATION")
    print("NO_XTB_EXECUTED")
    print("XTB_RELEASE_NO")

    if counts["REVIEW"] or counts["PASS"] != 41:
        raise SystemExit("PREFLIGHT_REVIEW")

    print("ALL_41_FORCEFIELD_PREFLIGHT_PASS")


if __name__ == "__main__":
    main()
