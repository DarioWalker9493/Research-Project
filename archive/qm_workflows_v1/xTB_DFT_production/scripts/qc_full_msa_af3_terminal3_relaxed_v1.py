#!/usr/bin/env python3
"""Independent QC of nine AF3-source Full-MSA relaxed candidates.

Reuses validated independent geometry, stereochemistry and
force-reproduction checks. Never modifies source structures.
"""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from openmm import (
    CustomExternalForce, NonbondedForce, unit
)
from openmm.app import ForceField, NoCutoff, PDBFile

import prepare_full_msa_unmodified_v1 as prep
import qc_full_msa_unmodified_prepared_v1 as xyzqc
import qc_full_msa_severe_relaxed_pilot_v2 as independent

ROOT = Path(__file__).resolve().parents[4]
BASE = ROOT / "data/qm/full_msa"
SOURCE = BASE / "unmodified_disulfide_recovery_af3_terminal3_v1"
RELAXED = BASE / "unmodified_disulfide_recovery_af3_terminal3_relaxed_v1"
REPORT = ROOT / "artifacts/qm_full_msa/full_msa_af3_terminal3_independent_qc_v1.csv"
PLAN = ROOT / "artifacts/qm_full_msa/full_msa_severe_recovery_plan_v1.csv"
PLAN_SHA = "0c16316d11379c23669f0fbe4c74e70bba65a32883bd255b9d36f9f0ad44b580"

TASKS = (101, 649, 650)


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text())


def check(task, rank, rows, ff):
    row = rows[task]
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()
    name = f"candidate_{rank:02d}"

    source = SOURCE / pid.lower() / name
    dest = RELAXED / pid.lower() / name

    cm = load(source / "metadata.json")
    rm = load(dest / "metadata.json")

    need(
        cm["peptide_id"] == rm["peptide_id"] == pid
        and int(cm["task_id"]) == int(rm["task_id"]) == task
        and int(cm["candidate_rank"]) == rank
        and rm["candidate"] == name
        and cm["sequence"] == sequence,
        "Identity or candidate mismatch",
    )

    need(
        cm["recovery_plan_sha256"] == PLAN_SHA
        and cm["method"] == "af3_source_bridge_safe_torsions_v1"
        and cm["status"] == "PROVISIONAL_AWAITING_OPENMM_QC"
        and cm["xtb_release"] is False
        and rm["xtb_release"] is False
        and rm["independent_chemistry_qc"] == "PENDING",
        "Unexpected preparation/recovery state",
    )

    need(
        rm["relaxation_status"] in (
            "RELAXATION_SCREEN_PASS", "RELAXATION_REVIEW"
        ),
        "Unexpected relaxation status",
    )

    cif = Path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"

    need(
        sha(cif) == cm["source_af3_sha256"]
        == rm["original_af3_sha256"],
        "AF3 source integrity mismatch",
    )
    need(
        sha(raw_path) == cm["raw_json_sha256"],
        "DBAASP source integrity mismatch",
    )

    raw = load(raw_path)
    expected = prep.disulfide_pairs(
        raw, sequence, int(row["disulfide_bond_count"])
    )

    need(
        set(map(tuple, cm["disulfide_pairs"])) == expected
        and set(map(tuple, rm["disulfide_pairs_1based"])) == expected,
        "Disulfide annotations inconsistent",
    )

    candidate_pdb = source / "input.pdb"
    candidate_xyz = source / "input.xyz"
    heavy_pdb = source / "input_heavy.pdb"
    relaxed_pdb = dest / "relaxed.pdb"
    relaxed_xyz = dest / "relaxed.xyz"

    need(
        sha(candidate_pdb) == cm["input_pdb_sha256"]
        == rm["original_candidate_pdb_sha256"]
        and sha(candidate_xyz) == cm["input_xyz_sha256"]
        and sha(heavy_pdb) == cm["input_heavy_pdb_sha256"],
        "Candidate input integrity mismatch",
    )
    need(
        sha(relaxed_pdb) == rm["relaxed_pdb_sha256"]
        and sha(relaxed_xyz) == rm["relaxed_xyz_sha256"],
        "Relaxed output integrity mismatch",
    )

    candidate = PDBFile(str(candidate_pdb))
    relaxed = PDBFile(str(relaxed_pdb))
    heavy = PDBFile(str(heavy_pdb))

    top = relaxed.topology
    atoms = list(top.atoms())
    residues = prep.residues(top, sequence)

    need(
        independent.topology_signature(candidate.topology)
        == independent.topology_signature(top),
        "Topology or atom ordering changed",
    )
    need(
        prep.topology_ss_pairs(top, sequence) == expected,
        "Final disulfide topology mismatch",
    )

    def signature(a):
        return a.residue.index, a.name, a.element.symbol

    heavy_atoms = [
        a for a in atoms if a.element.symbol != "H"
    ]
    need(
        [signature(a) for a in heavy_atoms]
        == [signature(a) for a in heavy.topology.atoms()],
        "Heavy atom identity changed",
    )

    x_initial = np.asarray(
        candidate.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )
    x_pdb = np.asarray(
        relaxed.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    original_elements, x_input = xyzqc.read_xyz(candidate_xyz)
    final_elements, x = xyzqc.read_xyz(relaxed_xyz)

    expected_elements = [
        a.element.symbol.upper() for a in atoms
    ]

    need(
        original_elements == final_elements == expected_elements,
        "XYZ element/atom ordering mismatch",
    )
    need(
        np.max(np.linalg.norm(x_initial-x_input, axis=1)) < 0.003
        and np.max(np.linalg.norm(x_pdb-x, axis=1)) < 0.003,
        "PDB/XYZ coordinate mismatch",
    )

    x_heavy = np.asarray(
        heavy.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )
    need(
        np.max(np.linalg.norm(
            x_input[[a.index for a in heavy_atoms]] - x_heavy,
            axis=1,
        )) < 0.003,
        "Heavy atom provenance mismatch",
    )

    # Independently check covalent bonds, backbone,
    # terminal separation, disulfides and clashes.
    geom = independent.geometry(top, x, sequence, expected)

    ca_checked, side_checked = independent.stereochemistry(
        x_initial, x, top, sequence, cif
    )

    sulfur = prep.sulfur_atoms(top, sequence)
    sg_indices = {
        sulfur[r].index
        for pair in expected for r in pair
    }

    sg_move = max(
        float(np.linalg.norm(x[i]-x_initial[i]))
        for i in sg_indices
    )

    core_ca = [
        independent.named(r, "CA")
        for r in residues[:-3]
    ]
    core_move = max(
        (float(np.linalg.norm(x[i]-x_initial[i]))
         for i in core_ca),
        default=0.0,
    )

    need(
        abs(sg_move-rm["geometry"]["max_sg_displacement_A"]) < 0.01,
        "SG displacement reproduction mismatch",
    )
    need(
        abs(core_move-rm["geometry"]["max_core_ca_displacement_A"]) < 0.01,
        "Core displacement reproduction mismatch",
    )
    need(
        core_move <= 1.5,
        "Core displacement exceeds limit",
    )

    # Reconstruct AMBER14/GBN2 forces independently.
    system = ff.createSystem(
        top, nonbondedMethod=NoCutoff, constraints=None
    )
    nb = [
        force for force in system.getForces()
        if isinstance(force, NonbondedForce)
    ]
    need(len(nb) == 1, "NonbondedForce missing")

    charge = sum(
        nb[0].getParticleParameters(i)[0].value_in_unit(
            unit.elementary_charge
        )
        for i in range(len(atoms))
    )
    need(
        abs(charge-int(cm["charge"])) < 0.01
        and abs(charge-float(rm["total_charge"])) < 0.01,
        "Charge mismatch",
    )

    unrestrained_energy, unrestrained_rms = (
        independent.evaluate_forces(
            system, x * unit.angstrom
        )
    )

    restraint = CustomExternalForce(
        "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)"
    )
    restraint.addGlobalParameter("k", 300.0)

    for label in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(label)

    anchors = set()
    for residue in residues[:-3]:
        for a in residue.atoms():
            if a.name in ("N", "CA", "C", "O"):
                anchors.add(a.index)

    for i in sg_indices:
        anchors.add(i)

    for i in sorted(anchors):
        restraint.addParticle(
            i, [float(v) for v in x_initial[i]/10.0]
        )

    system.addForce(restraint)

    energy, rms = independent.evaluate_forces(
        system, x * unit.angstrom
    )

    rms_error = abs(rms-float(rm["rms_force_kjmol_nm"]))
    energy_error = abs(
        energy-float(
            rm["restraint_energies"][-1]["energy_after_kjmol"]
        )
    )

    need(
        rms <= 15.5 and rms_error <= 0.1,
        "Restrained force convergence mismatch",
    )
    need(
        energy_error <= 0.1,
        "Restrained energy reproduction mismatch",
    )

    # Keep the original 1.0 A displacement criterion.
    sg_ok = sg_move <= 1.0
    expected_checks = rm["geometry"]["checks"]

    need(
        all(
            value is True
            for key, value in expected_checks.items()
            if key != "sulfur_displacement"
        ),
        "Additional relaxation geometry checks failed",
    )
    need(
        expected_checks["sulfur_displacement"] == sg_ok,
        "Displacement flag mismatch",
    )

    expected_relaxation = (
        "RELAXATION_SCREEN_PASS"
        if sg_ok else "RELAXATION_REVIEW"
    )
    need(
        rm["relaxation_status"] == expected_relaxation,
        "Relaxation status cannot be reproduced",
    )

    prep_status = (
        "PASS" if sg_ok
        else "REVIEW_SG_DISPLACEMENT"
    )

    return {
        "task_id": task,
        "peptide_id": pid,
        "candidate": name,
        "independent_chemistry_qc": "PASS",
        "preparation_qc_status": prep_status,
        "ss_count": len(expected),
        "ss_distances_A": json.dumps(
            [round(v, 5) for v in geom["ss_distances_A"]]
        ),
        "terminal_nc_A": round(geom["terminal_nc_A"], 4),
        "terminal_no_A": round(geom["terminal_no_A"], 4),
        "min_nonbonded_heavy_A": round(
            geom["min_heavy_A_capped_at_3"], 4
        ),
        "sg_displacement_A": round(sg_move, 4),
        "core_ca_displacement_A": round(core_move, 4),
        "ca_stereocenters_checked": ca_checked,
        "sidechain_stereocenters_checked": side_checked,
        "charge": round(charge, 4),
        "unrestrained_energy_kjmol": round(
            unrestrained_energy, 4
        ),
        "unrestrained_rms_force": round(unrestrained_rms, 4),
        "restrained_rms_force": round(rms, 6),
        "rms_reproduction_error": round(rms_error, 6),
        "energy_reproduction_error": round(energy_error, 6),
        "relaxed_xyz_sha256": sha(relaxed_xyz),
        "qc_detail": "",
        "xtb_release": "NO",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    need(sha(PLAN) == PLAN_SHA, "Recovery plan changed")

    rows = prep.read_manifest()
    ff = ForceField("amber14-all.xml", "implicit/gbn2.xml")

    results = []
    counts = Counter()

    for task in TASKS:
        for rank in (1, 2, 3):
            pid = rows[task]["peptide_id"].upper()

            try:
                record = check(task, rank, rows, ff)
            except Exception as exc:
                record = {
                    "task_id": task,
                    "peptide_id": pid,
                    "candidate": f"candidate_{rank:02d}",
                    "independent_chemistry_qc": "REVIEW",
                    "preparation_qc_status": "REVIEW",
                    "qc_detail": (
                        f"{type(exc).__name__}: {exc}"
                    ),
                    "xtb_release": "NO",
                }

            results.append(record)
            counts[record["independent_chemistry_qc"]] += 1
            counts[record["preparation_qc_status"]] += 1

            print(
                f"{pid} {record['candidate']} "
                f"CHEMISTRY={record['independent_chemistry_qc']} "
                f"PREPARATION={record['preparation_qc_status']} "
                f"{record['qc_detail']}",
                flush=True,
            )

    print("\n=== INDEPENDENT QC SUMMARY ===")
    print("TOTAL:", len(results))
    print("CHEMISTRY_PASS:", counts["PASS"])
    print("REVIEW_SG_DISPLACEMENT:",
          counts["REVIEW_SG_DISPLACEMENT"])
    print("CHEMISTRY_REVIEW:", counts["REVIEW"])
    print("XTB_RELEASE_NO")

    if args.write:
        REPORT.parent.mkdir(parents=True, exist_ok=True)
        checksum = REPORT.with_suffix(".sha256")
        need(
            not REPORT.exists() and not checksum.exists(),
            "Frozen QC report already exists",
        )

        fields = list(dict.fromkeys(
            key for record in results for key in record
        ))

        with REPORT.open("x", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(
                f, fieldnames=fields, lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(results)

        checksum.write_text(
            f"{sha(REPORT)}  {REPORT.name}\n"
        )

        print("REPORT:", REPORT)
        print("SHA256:", sha(REPORT))
    else:
        print("PREVIEW_ONLY")

    print("ORIGINAL_FILES_UNCHANGED")
    print("NO_XTB_EXECUTED")

    if counts["REVIEW"] or len(results) != 9:
        raise SystemExit("CHEMISTRY_QC_REVIEW")

    print("ALL_9_INDEPENDENT_CHEMISTRY_QC_PASS")


if __name__ == "__main__":
    main()
