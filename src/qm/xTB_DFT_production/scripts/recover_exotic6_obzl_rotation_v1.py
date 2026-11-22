#!/usr/bin/env python3
"""Reproducible OBzl clash recovery for dbaasps_12462.

Reconstructs the original failed starting geometry, records the
initial clash, scans rotations, validates the selected geometry,
and writes a separate recovery provenance report.

The original preparation script and existing outputs are untouched.
No xTB or DFT calculations are performed.
"""

import csv
import json
import os
import tempfile
from pathlib import Path

import numpy as np
from openmm import Vec3, unit
from openmm.app import PDBFile

from prepare_exotic6_terminal_v1 import (
    ROOT, COHORT, PREFLIGHT, DEST, CASES,
    sha, prepare_standard, decorate_c, qc,
    topology_record, write_xyz,
)

PID = "dbaasps_12462"
STEP = 10
CLASH_LIMIT = 1.65

SCRIPTS = (
    ROOT / "src/qm/xTB_DFT_production/scripts"
)

ORIGINAL_RUNNER = (
    SCRIPTS / "prepare_exotic6_terminal_v1.py"
)

PREFLIGHT_RUNNER = (
    SCRIPTS / "preflight_exotic6_terminal_v1.py"
)

ACETYL_HELPER = (
    SCRIPTS / "prepare_one_terminal_n_acyl.py"
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def positions_from_xyz(xyz):
    return unit.Quantity(
        [Vec3(*map(float, p / 10.0)) for p in xyz],
        unit.nanometer,
    )


def check_provenance():
    nterm, cterm, charge = CASES[PID]

    require(
        (nterm, cterm, charge) == ("NONE", "OBzl", 3),
        "Unexpected target chemistry",
    )

    report = json.loads(PREFLIGHT.read_text())

    require(
        report.get("version") == 1
        and report.get("cohort_sha256") == sha(COHORT)
        and report.get("runner_sha256") == sha(PREFLIGHT_RUNNER),
        "Preflight provenance mismatch",
    )

    item = next(
        (
            x for x in report["peptides"]
            if x["peptide_id"] == PID
        ),
        None,
    )

    require(
        item is not None
        and item["status"] == "BACKBONE_PREFLIGHT_PASS",
        "Preflight not passed",
    )

    with COHORT.open(newline="", encoding="utf-8") as f:
        records = list(csv.DictReader(f))

    require(
        len(records) == 43
        and len({r["peptide_id"] for r in records}) == 43,
        "Frozen cohort mismatch",
    )

    row = next(r for r in records if r["peptide_id"] == PID)

    require(
        row["sequence"] == item["sequence"]
        and row["n_terminus"] == item["n_terminus"] == nterm
        and row["c_terminus"] == item["c_terminus"] == cterm
        and int(item["provisional_charge"]) == charge,
        "Chemical identity mismatch",
    )

    require(
        row["chemistry_exact"].lower() == "false"
        and row["qm_eligible"].lower() == "false",
        "Original review status changed",
    )

    expected_q = (
        row["sequence"].count("K")
        + row["sequence"].count("R")
        - row["sequence"].count("D")
        - row["sequence"].count("E")
        + 1
    )

    require(expected_q == charge, "Charge mismatch")

    source = Path(row["af3_model_cif"])

    require(
        source.is_file()
        and sha(source) == item["af3_sha256"],
        "AF3 source SHA mismatch",
    )

    return row, source


def contact_screen(top, xyz, added):
    atoms = list(top.atoms())
    added_ids = {a.index for a in added.values()}

    adj = [set() for _ in atoms]

    for a, b in top.bonds():
        adj[a.index].add(b.index)
        adj[b.index].add(a.index)

    heavy = [
        a.index for a in atoms
        if a.element.symbol != "H"
    ]

    clashes = []
    minimum = float("inf")

    for k, i in enumerate(heavy):
        excluded = {i} | adj[i]

        for neighbor in adj[i]:
            excluded.update(adj[neighbor])

        for j in heavy[k + 1:]:
            if i not in added_ids and j not in added_ids:
                continue

            if j in excluded:
                continue

            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            minimum = min(minimum, d)

            if d < CLASH_LIMIT:
                clashes.append({
                    "atom1_index_1based": i + 1,
                    "atom1_name": atoms[i].name,
                    "atom1_residue": atoms[i].residue.name,
                    "atom1_residue_index_1based":
                        atoms[i].residue.index + 1,
                    "atom2_index_1based": j + 1,
                    "atom2_name": atoms[j].name,
                    "atom2_residue": atoms[j].residue.name,
                    "atom2_residue_index_1based":
                        atoms[j].residue.index + 1,
                    "distance_A": round(d, 6),
                })

    clashes.sort(key=lambda x: x["distance_A"])

    return minimum, clashes


def rotate_cap(top, xyz, added, degrees):
    atoms = list(top.atoms())
    last = list(top.residues())[-1]

    carbon = next(
        a for a in last.atoms()
        if a.name == "C"
    )

    ox = added["OX"]
    pivot = xyz[ox.index].copy()

    axis = pivot - xyz[carbon.index]
    axis /= np.linalg.norm(axis)

    theta = np.radians(degrees)
    c, s = np.cos(theta), np.sin(theta)

    result = xyz.copy()

    for atom in added.values():
        if atom.index == ox.index:
            continue

        v = xyz[atom.index] - pivot

        result[atom.index] = pivot + (
            c * v
            + s * np.cross(axis, v)
            + (1 - c) * np.dot(axis, v) * axis
        )

    return result


def main():
    target = DEST / PID

    require(
        not target.exists(),
        f"Refusing overwrite: {target}",
    )

    row, source = check_provenance()
    nterm, cterm, charge = CASES[PID]

    # Recreate the original, unmodified geometry.
    top, pos = prepare_standard(
        source, row["sequence"]
    )

    top, pos, added = decorate_c(
        top, pos, cterm
    )

    xyz = np.asarray(
        pos.value_in_unit(unit.angstrom),
        dtype=float,
    )

    original_min, original_clashes = contact_screen(
        top, xyz, added
    )

    # Confirm that the unrotated geometry actually fails.
    try:
        qc(top, pos, added, cterm, charge)
    except ValueError as exc:
        original_error = str(exc)
    else:
        raise RuntimeError(
            "Original geometry no longer fails; "
            "recovery not justified"
        )

    require(
        "Added heavy-atom clash" in original_error,
        f"Unexpected original failure: {original_error}",
    )

    require(
        any(
            {
                c["atom1_index_1based"],
                c["atom2_index_1based"],
            } == {77, 106}
            and abs(c["distance_A"] - 1.184) < 0.02
            for c in original_clashes
        ),
        "Expected original clash 77-106 not reproduced",
    )

    print("===== ORIGINAL GEOMETRY =====", flush=True)
    print("Peptide:", PID)
    print("Original QC failure:", original_error)
    print("Minimum heavy distance:",
          f"{original_min:.3f} A")
    print("Severe clashes:", len(original_clashes))

    for clash in original_clashes[:10]:
        print("INITIAL_CLASH", clash)

    # Deterministic 10-degree rotational scan.
    screen = []

    for degrees in range(0, 360, STEP):
        rotated = rotate_cap(
            top, xyz, added, degrees
        )

        minimum, clashes = contact_screen(
            top, rotated, added
        )

        screen.append({
            "angle_degrees": degrees,
            "minimum_nonbonded_heavy_A": round(
                minimum, 6
            ),
            "severe_clash_count": len(clashes),
        })

    # Choose the clash-free candidate with the
    # largest minimum nonbonded heavy-atom distance.
    candidates = sorted(
        (
            r for r in screen
            if r["severe_clash_count"] == 0
        ),
        key=lambda r: (
            -r["minimum_nonbonded_heavy_A"],
            r["angle_degrees"],
        ),
    )

    require(candidates, "No clash-free rotation found")

    selected = None
    selected_xyz = None
    selected_pos = None
    selected_metrics = None
    rejected = []

    # Reapply the original preparation QC to each candidate
    # until the highest-ranked valid geometry is found.
    for candidate in candidates:
        angle = candidate["angle_degrees"]

        trial_xyz = rotate_cap(
            top, xyz, added, angle
        )

        trial_pos = positions_from_xyz(
            trial_xyz
        )

        try:
            metrics = qc(
                top, trial_pos, added,
                cterm, charge
            )
        except (ValueError, AssertionError) as exc:
            rejected.append({
                "angle_degrees": angle,
                "reason": str(exc),
            })
            continue

        selected = candidate
        selected_xyz = trial_xyz
        selected_pos = trial_pos
        selected_metrics = metrics
        break

    require(
        selected is not None,
        "All clash-free rotations failed preparation QC",
    )

    final_min, final_clashes = contact_screen(
        top, selected_xyz, added
    )

    require(
        not final_clashes,
        "Selected geometry still contains severe clashes",
    )

    print()
    print("===== OBZL ROTATION RECOVERY =====")

    for candidate in screen:
        print(
            f"ROTATION {candidate['angle_degrees']:3d} "
            f"minHeavy="
            f"{candidate['minimum_nonbonded_heavy_A']:.3f} A "
            f"clashes={candidate['severe_clash_count']}"
        )

    print()
    print(
        "SELECTED_ROTATION:",
        selected["angle_degrees"],
    )
    print(
        "FINAL_MIN_HEAVY_A:",
        round(final_min, 3),
    )
    print("FINAL_SEVERE_CLASHES:", len(final_clashes))
    print("RECOVERY_PREP_QC_PASS")

    rotation_audit = {
        "version": 1,
        "peptide_id": PID,
        "method": "C-OX_axis_rigid_rotation",
        "original_runner_sha256": sha(ORIGINAL_RUNNER),
        "recovery_runner_sha256": sha(Path(__file__)),
        "source_af3_sha256": sha(source),
        "original_geometry": {
            "status": "CLASH_CONFIRMED",
            "original_qc_exception": original_error,
            "minimum_nonbonded_heavy_A":
                round(original_min, 6),
            "severe_clashes": original_clashes,
        },
        "screen": {
            "start_degrees": 0,
            "stop_exclusive_degrees": 360,
            "step_degrees": STEP,
            "clash_threshold_A": CLASH_LIMIT,
            "evaluated_angles": screen,
            "qc_rejected_candidates": rejected,
        },
        "selection": {
            "angle_degrees": selected["angle_degrees"],
            "criterion": (
                "Zero severe heavy-atom clashes, "
                "maximize minimum heavy-atom distance, "
                "then pass original preparation QC"
            ),
            "minimum_nonbonded_heavy_A":
                round(final_min, 6),
            "severe_clash_count": len(final_clashes),
            "original_preparation_qc": "PASS",
        },
        "limitations": [
            "Geometric correction only",
            "No xTB or DFT optimization",
            "No energetic conformer ranking",
            "Final independent chemistry QC still required",
        ],
    }

    # Only create outputs once all checks have passed.
    DEST.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        dir=DEST,
        prefix=f".{PID}_rotation_staging_",
    ) as tmp:
        staging = Path(tmp) / PID
        staging.mkdir()

        xyz_file = staging / "input.xyz"
        pdb_file = staging / "input.pdb"
        topology_file = staging / "topology.json"
        rotation_file = staging / "rotation_audit.json"

        write_xyz(
            xyz_file, top, selected_pos,
            f"{PID} N=NONE C=OBzl q=+3 "
            f"rotation={selected['angle_degrees']}deg "
            "| unoptimized",
        )

        with pdb_file.open("x") as out:
            PDBFile.writeFile(
                top, selected_pos, out, keepIds=True
            )

        with topology_file.open("x") as out:
            json.dump(topology_record(top), out, indent=2)
            out.write("\n")

        with rotation_file.open("x") as out:
            json.dump(rotation_audit, out, indent=2)
            out.write("\n")

        manifest = {
            "peptide_id": PID,
            "status": "PREP_QC_PASS_NOT_QM",
            "preparation_method": "OBZL_ROTATION_RECOVERY",
            "source_af3_sha256": sha(source),
            "preflight_sha256": sha(PREFLIGHT),
            "cohort_sha256": sha(COHORT),
            "runner_sha256": sha(Path(__file__)),
            "original_runner_sha256": sha(ORIGINAL_RUNNER),
            "acetyl_helper_sha256": sha(ACETYL_HELPER),
            "n_terminus": nterm,
            "c_terminus": cterm,
            "charge_provisional": charge,
            "multiplicity_provisional": 1,
            "qc": selected_metrics,
            "rotation_degrees": selected["angle_degrees"],
            "original_qc_failure": original_error,
            "xyz_sha256": sha(xyz_file),
            "pdb_sha256": sha(pdb_file),
            "topology_sha256": sha(topology_file),
            "rotation_audit_sha256": sha(rotation_file),
            "note": (
                "Recovered initial OBzl clash by documented "
                "rigid C-OX axis rotation. "
                "Independent QC pending. "
                "No xTB or final QM release."
            ),
        }

        with (staging / "prep_report.json").open("x") as out:
            json.dump(manifest, out, indent=2)
            out.write("\n")

        require(
            not target.exists(),
            "Target appeared concurrently",
        )

        os.rename(staging, target)

    print()
    print("RECOVERY_OUTPUT:", target)
    print("RECOVERY_PROVENANCE:", target / "rotation_audit.json")
    print("OBZL_ROTATION_RECOVERY_PASS_NOT_QM")
    print("NO_XTB_OR_DFT")


if __name__ == "__main__":
    main()
