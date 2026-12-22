#!/usr/bin/env python3
"""Independent read-only QC of 41 relaxed Full-MSA contact cases."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from openmm import CustomExternalForce, NonbondedForce, unit
from openmm.app import ForceField, NoCutoff, PDBFile

import prepare_full_msa_unmodified_v1 as prep
import qc_full_msa_unmodified_prepared_v1 as xyzqc
import qc_full_msa_severe_relaxed_pilot_v2 as independent
import preflight_full_msa_contact41_v1 as preflight

ROOT = Path(__file__).resolve().parents[4]

SOURCE = prep.OUT
RELAXED = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_contact41_relaxed_v1"
)
REPORT = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_contact41_relaxed_independent_qc_v1.csv"
)


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(record, rows, ff):
    task = int(record["task_id"])
    row = rows[task]
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    # Independent input validation from the tested preflight.
    preflight.check(task, record, rows, ff)

    source = SOURCE / pid.lower()
    dest = RELAXED / pid.lower()

    pm = json.loads((source / "metadata.json").read_text())
    rm = json.loads((dest / "metadata.json").read_text())

    need(
        pm["peptide_id"] == rm["peptide_id"] == pid
        and int(pm["prepare_task_id"]) == int(rm["task_id"]) == task
        and pm["sequence"] == sequence,
        "Metadata identity mismatch",
    )

    need(
        rm["method"] == "full_msa_contact41_openmm_v1"
        and rm["restraint_anchor_type"] == "all_CA_and_disulfide_SG"
        and rm["restraint_stages_kjmol_nm2"] == [2000.0, 300.0]
        and rm["relaxation_status"] in (
            "RELAXATION_SCREEN_PASS",
            "RELAXATION_REVIEW",
        )
        and rm["independent_chemistry_qc"] == "PENDING"
        and rm["xtb_release"] is False,
        "Unexpected recovery metadata",
    )

    cif = Path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"

    source_pdb = source / "input.pdb"
    source_xyz = source / "input.xyz"
    relaxed_pdb = dest / "relaxed.pdb"
    relaxed_xyz = dest / "relaxed.xyz"

    need(
        sha(source_pdb) == pm["input_pdb_sha256"]
        == rm["source_pdb_sha256"]
        and sha(source_xyz) == pm["input_xyz_sha256"]
        == rm["source_xyz_sha256"]
        and sha(cif) == pm["source_cif_sha256"]
        == rm["source_af3_sha256"]
        and sha(raw_path) == pm["raw_json_sha256"]
        == rm["source_raw_sha256"]
        and sha(relaxed_pdb) == rm["relaxed_pdb_sha256"]
        and sha(relaxed_xyz) == rm["relaxed_xyz_sha256"]
        and rm["provenance_report_sha256"]
        == preflight.PROVENANCE_SHA,
        "Provenance or structure SHA256 mismatch",
    )

    raw = json.loads(raw_path.read_text())
    expected = prep.disulfide_pairs(
        raw, sequence, int(row["disulfide_bond_count"])
    )

    need(
        set(map(tuple, rm["disulfide_pairs_1based"])) == expected,
        "Disulfide annotation mismatch",
    )

    original = PDBFile(str(source_pdb))
    relaxed = PDBFile(str(relaxed_pdb))

    top = relaxed.topology
    atoms = list(top.atoms())
    residues = prep.residues(top, sequence)

    need(
        independent.topology_signature(top)
        == independent.topology_signature(original.topology),
        "Topology or atom order changed",
    )
    need(
        prep.topology_ss_pairs(top, sequence) == expected,
        "Disulfide connectivity mismatch",
    )

    elem0, x0 = xyzqc.read_xyz(source_xyz)
    elem1, x = xyzqc.read_xyz(relaxed_xyz)

    expected_elements = [
        a.element.symbol.upper() for a in atoms
    ]

    pdb0 = np.asarray(
        original.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )
    pdb1 = np.asarray(
        relaxed.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    need(
        elem0 == elem1 == expected_elements
        and np.max(np.linalg.norm(pdb0-x0, axis=1)) < 0.003
        and np.max(np.linalg.norm(pdb1-x, axis=1)) < 0.003,
        "PDB/XYZ mismatch",
    )

    # Existing independently implemented chemistry checks.
    geometry = independent.geometry(
        top, x, sequence, expected
    )

    ca_checked, side_checked = independent.stereochemistry(
        x0, x, top, sequence, cif
    )

    sulfur = prep.sulfur_atoms(top, sequence)
    sg_indices = {
        sulfur[i].index
        for pair in expected
        for i in pair
    }

    sg_move = max(
        float(np.linalg.norm(x[i]-x0[i]))
        for i in sg_indices
    )

    ca_indices = {
        independent.named(r, "CA")
        for r in residues
    }

    core_ca = [
        independent.named(r, "CA")
        for r in residues[:-3]
    ]
    core_move = max(
        (
            float(np.linalg.norm(x[i]-x0[i]))
            for i in core_ca
        ),
        default=0.0,
    )

    recorded = rm["geometry"]

    need(
        abs(sg_move-recorded["max_sg_displacement_A"]) < 0.01
        and abs(core_move-recorded["max_core_ca_displacement_A"]) < 0.01,
        "Movement reproduction mismatch",
    )

    checks = recorded["checks"]

    need(
        checks["sulfur_displacement"] == (sg_move <= 1.0)
        and checks["core_displacement"] == (core_move <= 1.5),
        "Movement flag mismatch",
    )

    need(
        all(
            value is True
            for key, value in checks.items()
            if key not in (
                "sulfur_displacement",
                "core_displacement",
            )
        ),
        "Other relaxation checks failed",
    )

    screen_pass = sg_move <= 1.0 and core_move <= 1.5

    need(
        rm["relaxation_status"] == (
            "RELAXATION_SCREEN_PASS"
            if screen_pass else "RELAXATION_REVIEW"
        ),
        "Relaxation status mismatch",
    )

    system = ff.createSystem(
        top, nonbondedMethod=NoCutoff, constraints=None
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
        abs(charge-int(pm["charge"])) < 0.01
        and abs(charge-float(rm["total_charge"])) < 0.01,
        "Charge mismatch",
    )

    unrestrained_energy, unrestrained_rms = (
        independent.evaluate_forces(
            system, x * unit.angstrom
        )
    )

    # Reconstruct the final OpenMM positional restraints.
    restraint = CustomExternalForce(
        "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)"
    )
    restraint.addGlobalParameter("k", 300.0)

    for name in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(name)

    for i in sorted(ca_indices | sg_indices):
        restraint.addParticle(
            i, [float(v) for v in pdb0[i]/10.0]
        )

    system.addForce(restraint)

    energy, rms = independent.evaluate_forces(
        system, x * unit.angstrom
    )

    recorded_energy = float(
        rm["restraint_energies"][-1]["energy_after_kjmol"]
    )
    recorded_rms = float(rm["rms_force_kjmol_nm"])

    energy_error = abs(energy-recorded_energy)
    rms_error = abs(rms-recorded_rms)

    need(
        rms <= 15.5
        and rms_error <= 0.1
        and energy_error <= 0.1,
        "Independent force/energy reproduction failed",
    )

    return {
        "task_id": task,
        "peptide_id": pid,
        "independent_chemistry_qc": "PASS",
        "preparation_qc_status": (
            "PASS" if screen_pass
            else "REVIEW_DISPLACEMENT"
        ),
        "ss_count": len(expected),
        "ss_distances_A": json.dumps(
            [round(v, 5) for v in geometry["ss_distances_A"]]
        ),
        "terminal_nc_A": round(geometry["terminal_nc_A"], 4),
        "terminal_no_A": round(geometry["terminal_no_A"], 4),
        "min_nonbonded_heavy_A": round(
            geometry["min_heavy_A_capped_at_3"], 4
        ),
        "sg_displacement_A": round(sg_move, 4),
        "core_ca_displacement_A": round(core_move, 4),
        "ca_stereocenters_checked": ca_checked,
        "side_stereocenters_checked": side_checked,
        "charge": round(charge, 4),
        "unrestrained_energy_kjmol": round(
            unrestrained_energy, 4
        ),
        "unrestrained_rms_force": round(
            unrestrained_rms, 4
        ),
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

    need(
        sha(preflight.PROVENANCE) == preflight.PROVENANCE_SHA,
        "Provenance report changed",
    )

    with preflight.PROVENANCE.open(newline="") as f:
        records = list(csv.DictReader(f))

    selected = sorted(
        (
            r for r in records
            if r["review_status"] == "CONTACT_REVIEW"
        ),
        key=lambda r: int(r["task_id"]),
    )

    need(len(records) == 1022, "Cohort mismatch")
    need(len(selected) == 41, "Expected 41 contact cases")
    need(
        len({r["peptide_id"] for r in selected}) == 41,
        "Duplicate contact cases",
    )

    rows = prep.read_manifest()
    ff = ForceField("amber14-all.xml", "implicit/gbn2.xml")

    results = []
    chemistry = Counter()
    preparation = Counter()

    for record in selected:
        pid = record["peptide_id"].upper()

        try:
            result = check(record, rows, ff)
        except Exception as exc:
            result = {
                "task_id": int(record["task_id"]),
                "peptide_id": pid,
                "independent_chemistry_qc": "REVIEW",
                "preparation_qc_status": "REVIEW",
                "qc_detail": f"{type(exc).__name__}: {exc}",
                "xtb_release": "NO",
            }

        results.append(result)

        chemistry[result["independent_chemistry_qc"]] += 1
        preparation[result["preparation_qc_status"]] += 1

        print(
            f"QC {pid} "
            f"CHEMISTRY={result['independent_chemistry_qc']} "
            f"PREPARATION={result['preparation_qc_status']} "
            f"DETAIL={result['qc_detail']}",
            flush=True,
        )

    print("\n=== CONTACT41 INDEPENDENT QC ===")
    print("EXPECTED:", 41)
    print("CHECKED:", len(results))
    print("CHEMISTRY_PASS:", chemistry["PASS"])
    print("CHEMISTRY_REVIEW:", chemistry["REVIEW"])
    print("PREPARATION_PASS:", preparation["PASS"])
    print(
        "PREPARATION_REVIEW:",
        preparation["REVIEW_DISPLACEMENT"]
        + preparation["REVIEW"]
    )

    if args.write:
        REPORT.parent.mkdir(parents=True, exist_ok=True)
        checksum = REPORT.with_suffix(".sha256")

        need(
            not REPORT.exists() and not checksum.exists(),
            "QC report already exists",
        )

        fields = list(dict.fromkeys(
            key for result in results for key in result
        ))

        with REPORT.open("x", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(
                f, fieldnames=fields, lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(results)

        with checksum.open("x", encoding="utf-8") as f:
            f.write(f"{sha(REPORT)}  {REPORT.name}\n")

        print("REPORT:", REPORT)
        print("SHA256:", sha(REPORT))
    else:
        print("PREVIEW_ONLY")

    print("ORIGINAL_STRUCTURES_UNCHANGED")
    print("NO_XTB_EXECUTED")
    print("XTB_RELEASE_NO")

    if len(results) != 41 or chemistry["REVIEW"]:
        raise SystemExit("INDEPENDENT_CHEMISTRY_QC_REVIEW")

    print("ALL_41_INDEPENDENT_CHEMISTRY_QC_PASS")


if __name__ == "__main__":
    main()
