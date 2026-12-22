#!/usr/bin/env python3
"""Read-only diagnostic audit of 8 unresolved Full-MSA severe-clash cases."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBxFile
from pdbfixer import PDBFixer

import prepare_full_msa_unmodified_v1 as prep


ROOT = Path(__file__).resolve().parents[4]
BASE = ROOT / "artifacts/qm_full_msa"

PLAN = BASE / "full_msa_severe_recovery_plan_v1.csv"
SCREEN = BASE / "full_msa_remaining32_torsion_screen_v1.csv"

PLAN_SHA = (
    "0c16316d11379c23669f0fbe4c74e70bba65a32883bd255b9d36f9f0ad44b580"
)
SCREEN_SHA = (
    "2920da7e11cceb5b452606c3a9f343526815d88521a8a933680eb509f4d6a61f"
)

GRID_IDS = {
    "DBAASPR_4111",
    "DBAASPR_8050",
    "DBAASPS_1580",
    "DBAASPS_24207",
    "DBAASPS_4296",
}

PREP_IDS = {
    "DBAASPR_1669",
    "DBAASPS_1626",
    "DBAASPS_1627",
}


def need(value, message):
    if not value:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def source_path(value):
    path = Path(value)
    return path if path.is_absolute() else ROOT / path


def terminal_measurements(topology, positions, sequence):
    residues = prep.residues(topology, sequence)
    first = {a.name: a.index for a in residues[0].atoms()}
    last = {a.name: a.index for a in residues[-1].atoms()}

    x = np.asarray(
        positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    def distance(a, b):
        return float(np.linalg.norm(x[a] - x[b]))

    result = {
        "atom_count": len(list(topology.atoms())),
        "residue_count": len(residues),
        "terminal_atoms": sorted(
            name for name in last
            if name in ("C", "O", "OXT")
        ),
    }

    if "N" in first:
        for name in ("C", "O", "OXT"):
            if name in last:
                result[f"N_{name}_A"] = round(
                    distance(first["N"], last[name]), 4
                )

    if "C" in last and "OXT" in last:
        result["C_OXT_A"] = round(
            distance(last["C"], last["OXT"]), 4
        )

    if "O" in last and "OXT" in last:
        result["O_OXT_A"] = round(
            distance(last["O"], last["OXT"]), 4
        )

    return result


def show_stage(label, fixer, sequence):
    data = terminal_measurements(
        fixer.topology, fixer.positions, sequence
    )
    print(
        f"STAGE={label} "
        f"GEOMETRY={json.dumps(data, sort_keys=True)}",
        flush=True,
    )


def diagnose_preparation(task, row, plan):
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    cif = source_path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"

    need(cif.is_file(), "Original AF3 CIF missing")
    need(raw_path.is_file(), "Original DBAASP record missing")
    need(sha(cif) == plan["source_sha256"],
         "Original AF3 SHA mismatch")
    need(plan["structure_origin"] == "AF3_SOURCE",
         "Unexpected preparation origin")

    raw = json.loads(raw_path.read_text())
    need(
        raw.get("sequence", "").upper() == sequence,
        "Raw sequence mismatch",
    )

    expected = prep.disulfide_pairs(
        raw, sequence, int(row["disulfide_bond_count"])
    )

    print(f"\n=== PREPARATION CASE {task}: {pid} ===")
    print("CATEGORY:", plan["recovery_category"])
    print("SEQUENCE_LENGTH:", len(sequence))
    print("DISULFIDES:", sorted(expected))
    print("SAFE_AXES:", plan["bridge_axes"])
    print("RING_BLOCKED:", plan["ring_blocked_axes"])
    print("WORST_CONTACT:", plan["worst_contact"])

    original = PDBxFile(str(cif))
    print(
        "STAGE=ORIGINAL_AF3 GEOMETRY=",
        json.dumps(
            terminal_measurements(
                original.topology,
                original.positions,
                sequence,
            ),
            sort_keys=True,
        ),
        flush=True,
    )

    stage = "PDBFIXER_INITIALIZATION"

    try:
        fixer = PDBFixer(filename=str(cif))
        prep.residues(fixer.topology, sequence)
        show_stage("PDBFIXER_INITIAL", fixer, sequence)

        stage = "FIND_MISSING_RESIDUES"
        fixer.findMissingResidues()
        fixer.missingResidues = {}

        stage = "FIND_NONSTANDARD_RESIDUES"
        fixer.findNonstandardResidues()
        need(
            not fixer.nonstandardResidues,
            "Nonstandard residues",
        )

        stage = "REMOVE_HETEROGENS"
        fixer.removeHeterogens(False)

        stage = "FIND_MISSING_ATOMS"
        fixer.findMissingAtoms()

        print(
            "MISSING_ATOM_RESIDUES:",
            len(fixer.missingAtoms),
            flush=True,
        )
        print(
            "MISSING_TERMINAL_ATOM_RESIDUES:",
            len(fixer.missingTerminals),
            flush=True,
        )

        stage = "ADD_MISSING_ATOMS"
        fixer.addMissingAtoms()
        prep.residues(fixer.topology, sequence)
        show_stage("AFTER_ADD_MISSING_ATOMS", fixer, sequence)

        stage = "ENSURE_DISULFIDES"
        prep.ensure_disulfides(
            fixer, sequence, expected
        )

        print(
            "DISULFIDE_TOPOLOGY:",
            sorted(prep.topology_ss_pairs(
                fixer.topology, sequence
            )),
            flush=True,
        )

        stage = "ADD_HYDROGENS"
        fixer.addMissingHydrogens(prep.PH)
        show_stage("AFTER_ADD_HYDROGENS", fixer, sequence)

        stage = "CHECK_TERMINAL"
        result = prep.check_terminal(
            fixer.topology,
            prep.positions_angstrom(fixer),
            sequence,
        )

        print("TERMINAL_QC:", result)
        print("REPRODUCTION_STATUS=PREPARATION_STAGES_PASS")

    except Exception as exc:
        print(
            f"REPRODUCTION_STATUS=FAIL "
            f"STAGE={stage} "
            f"ERROR={type(exc).__name__}: {exc}",
            flush=True,
        )

    print("NO_PREPARED_FILES_WRITTEN", flush=True)


def diagnose_grid(task, row, plan, screen):
    pid = row["peptide_id"].upper()

    need(
        plan["structure_origin"] == "PREPARED",
        "Unexpected structure origin",
    )

    need(
        screen["status"] == "NO_CANDIDATES_IN_TESTED_GRID",
        "Unexpected screening status",
    )

    folder = prep.OUT / pid.lower()
    metadata = json.loads(
        (folder / "metadata.json").read_text()
    )

    need(
        sha(folder / "input.pdb")
        == plan["source_sha256"]
        == screen["source_pdb_sha256"]
        == metadata["input_pdb_sha256"],
        "Prepared structure SHA mismatch",
    )
    need(
        sha(folder / "input.xyz")
        == metadata["input_xyz_sha256"],
        "Prepared XYZ SHA mismatch",
    )

    rejected = json.loads(screen["rejections"])

    need(
        sum(rejected.values())
        == int(screen["tested_combinations"]),
        "Rejection counts do not cover tested grid",
    )

    print(f"\n=== TORSION GRID CASE {task}: {pid} ===")
    print("CATEGORY:", plan["recovery_category"])
    print("DISULFIDES:", plan["disulfide_count"])
    print("INITIAL_N_C_A:", plan["n_c_A"])
    print("INITIAL_MIN_NONBONDED_A:",
          plan["minimum_nonbonded_A"])
    print("WORST_CONTACT:", plan["worst_contact"])
    print("SAFE_AXIS_COUNT:", plan["bridge_axis_count"])
    print("SAFE_AXES:", plan["bridge_axes"])
    print("RING_BLOCKED_AXES:", plan["ring_blocked_axes"])
    print("TESTED:", screen["tested_combinations"])

    print(
        "REJECTIONS:",
        json.dumps(rejected, sort_keys=True),
    )

    print("SCREENING_STATUS=NO_CANDIDATES_IN_TESTED_GRID")
    print("ORIGINAL_FILES_UNCHANGED")


def main():
    need(sha(PLAN) == PLAN_SHA, "Plan hash mismatch")
    need(sha(SCREEN) == SCREEN_SHA, "Screen hash mismatch")

    rows = prep.read_manifest()
    plans = load_csv(PLAN)
    screens = load_csv(SCREEN)

    need(len(plans) == 38, "Expected 38 plan entries")
    need(len(screens) == 32, "Expected 32 screened entries")

    pmap = {int(p["task_id"]): p for p in plans}
    smap = {int(s["task_id"]): s for s in screens}

    need(len(pmap) == 38, "Duplicate plan tasks")
    need(len(smap) == 32, "Duplicate screen tasks")

    grid = {
        i for i, s in smap.items()
        if s["status"] == "NO_CANDIDATES_IN_TESTED_GRID"
    }

    source = {
        i for i, p in pmap.items()
        if p["structure_origin"] == "AF3_SOURCE"
    }

    need(len(grid) == 5, "Grid cohort mismatch")
    need(len(source) == 3, "AF3 cohort mismatch")

    need(
        {rows[i]["peptide_id"].upper() for i in grid}
        == GRID_IDS,
        "Unexpected unresolved grid peptides",
    )

    need(
        {rows[i]["peptide_id"].upper() for i in source}
        == PREP_IDS,
        "Unexpected unresolved preparation peptides",
    )

    for task in sorted(grid):
        need(
            pmap[task]["peptide_id"].upper()
            == smap[task]["peptide_id"].upper()
            == rows[task]["peptide_id"].upper(),
            "Grid identity mismatch",
        )
        diagnose_grid(
            task, rows[task], pmap[task], smap[task]
        )

    for task in sorted(source):
        need(
            pmap[task]["peptide_id"].upper()
            == rows[task]["peptide_id"].upper(),
            "Preparation identity mismatch",
        )
        diagnose_preparation(
            task, rows[task], pmap[task]
        )

    print("\n=== REMAINING EIGHT AUDIT ===")
    print("GRID_CASES:", len(grid))
    print("PREPARATION_CASES:", len(source))
    print("TOTAL:", len(grid | source))
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")
    print("XTB_RELEASE_NO")


if __name__ == "__main__":
    main()
