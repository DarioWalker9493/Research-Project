#!/usr/bin/env python3
"""Restrained OpenMM relaxation for targeted OXT16574 recovery.

Immutable input and versioned output. No xTB.
Independent chemistry QC required after relaxation.
"""

import argparse
import hashlib
import json
import math
import os
import tempfile
from pathlib import Path

import numpy as np

from openmm import (
    Context, CustomExternalForce, LocalEnergyMinimizer,
    NonbondedForce, Platform, VerletIntegrator, unit,
)
from openmm.app import ForceField, NoCutoff, PDBFile

import prepare_full_msa_unmodified_v1 as prep
import qc_full_msa_unmodified_prepared_v1 as qc
import qc_full_msa_severe_relaxed_pilot_v2 as independent
import relax_full_msa_severe_pilot_v1 as recovery


ROOT = Path(__file__).resolve().parents[4]
TASK = 657
PID = "DBAASPS_16574"

SOURCE = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_oxt16574_v1/"
    "dbaasps_16574"
)

DEST = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_oxt16574_relaxed_v1/"
    "dbaasps_16574"
)

AF3_SHA = (
    "210c6d4edfdec4d52f647ef03beda4ab4bfcdbde"
    "ff1497b0bf2afa350bbb4c98"
)


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(check_only):
    row = prep.read_manifest()[TASK]
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    need(pid == PID, "Manifest identity mismatch")
    need(not DEST.exists(), "Relaxed output already exists")

    meta = json.loads(
        (SOURCE / "metadata.json").read_text()
    )

    need(
        meta["peptide_id"] == pid
        and int(meta["task_id"]) == TASK
        and meta["sequence"] == sequence
        and meta["method"] == "targeted_terminal_oxt_rebuild_v1"
        and meta["status"] == "PROVISIONAL_AWAITING_OPENMM_QC"
        and meta["independent_chemistry_qc"] == "PENDING"
        and meta["xtb_release"] is False,
        "Source metadata mismatch",
    )

    cif = Path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"

    need(
        sha(cif) == AF3_SHA == meta["source_cif_sha256"]
        and sha(raw_path) == meta["raw_json_sha256"],
        "Original source SHA mismatch",
    )

    original_raw = json.loads(raw_path.read_text())

    expected = prep.disulfide_pairs(
        original_raw,
        sequence,
        int(row["disulfide_bond_count"]),
    )

    need(
        set(map(tuple, meta["disulfide_pairs_1based"]))
        == expected,
        "Disulfide annotation mismatch",
    )

    input_pdb = SOURCE / "input.pdb"
    input_xyz = SOURCE / "input.xyz"
    heavy_pdb = SOURCE / "input_heavy.pdb"

    need(
        sha(input_pdb) == meta["input_pdb_sha256"]
        and sha(input_xyz) == meta["input_xyz_sha256"]
        and sha(heavy_pdb) == meta["input_heavy_pdb_sha256"],
        "Prepared input SHA mismatch",
    )

    pdb = PDBFile(str(input_pdb))
    top = pdb.topology
    atoms = list(top.atoms())
    residues = prep.residues(top, sequence)

    need(
        prep.topology_ss_pairs(top, sequence) == expected,
        "Disulfide connectivity mismatch",
    )

    x0 = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    elements, xyz = qc.read_xyz(input_xyz)

    need(
        elements == [
            a.element.symbol.upper()
            for a in atoms
        ]
        and np.max(np.linalg.norm(
            x0 - xyz, axis=1
        )) < 0.003,
        "PDB/XYZ mismatch",
    )

    # Independently validate input chemistry.
    initial = independent.geometry(
        top, xyz, sequence, expected
    )

    independent.stereochemistry(
        xyz, xyz, top, sequence, cif
    )

    ff = ForceField(
        "amber14-all.xml",
        "implicit/gbn2.xml",
    )

    system = ff.createSystem(
        top,
        nonbondedMethod=NoCutoff,
        constraints=None,
    )

    nb = [
        force for force in system.getForces()
        if isinstance(force, NonbondedForce)
    ]

    need(len(nb) == 1, "NonbondedForce mismatch")

    charge = sum(
        nb[0].getParticleParameters(i)[0].value_in_unit(
            unit.elementary_charge
        )
        for i in range(len(atoms))
    )

    need(
        abs(charge - int(meta["charge"])) < 0.01
        and abs(charge - 12.0) < 0.01,
        "Force-field charge mismatch",
    )

    # Restrain the complete original backbone.
    # Reconstructed OXT is deliberately not an anchor.
    anchors = set()

    for residue in residues:
        for a in residue.atoms():
            if a.name in ("N", "CA", "C", "O"):
                anchors.add(a.index)

    sulfur = prep.sulfur_atoms(top, sequence)

    for i, j in expected:
        anchors.add(sulfur[i].index)
        anchors.add(sulfur[j].index)

    need(bool(anchors), "No restraint anchors")

    restraint = CustomExternalForce(
        "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)"
    )

    restraint.addGlobalParameter("k", 2000.0)

    for label in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(label)

    for i in sorted(anchors):
        restraint.addParticle(
            i, [float(v) for v in x0[i] / 10.0]
        )

    system.addForce(restraint)

    print("=== OXT16574 OPENMM ===", flush=True)
    print("PEPTIDE:", pid, flush=True)
    print("ATOMS:", len(atoms), flush=True)
    print("CHARGE:", charge, flush=True)
    print("DISULFIDES:", len(expected), flush=True)
    print("RESTRAINT_ANCHORS:", len(anchors), flush=True)
    print(
        "INITIAL_MIN_HEAVY:",
        initial["min_heavy_A_capped_at_3"],
        flush=True,
    )

    if check_only:
        print("OPENMM_PREFLIGHT_PASS")
        print("NO_FILES_MODIFIED")
        print("NO_XTB_EXECUTED")
        return

    integrator = VerletIntegrator(
        0.001 * unit.picoseconds
    )

    context = Context(
        system,
        integrator,
        Platform.getPlatformByName("CPU"),
        {"Threads": "2"},
    )

    try:
        context.setPositions(pdb.positions)
        energies = []

        for k in (2000.0, 300.0):
            context.setParameter("k", k)

            e0 = (
                context.getState(getEnergy=True)
                .getPotentialEnergy()
                .value_in_unit(unit.kilojoule_per_mole)
            )

            LocalEnergyMinimizer.minimize(
                context,
                tolerance=10.0,
                maxIterations=2500,
            )

            e1 = (
                context.getState(getEnergy=True)
                .getPotentialEnergy()
                .value_in_unit(unit.kilojoule_per_mole)
            )

            energies.append({
                "restraint_k_kjmol_nm2": k,
                "energy_before_kjmol": float(e0),
                "energy_after_kjmol": float(e1),
            })

        state = context.getState(
            getPositions=True,
            getForces=True,
            getEnergy=True,
        )

        positions = state.getPositions(asNumpy=True)

        x = np.asarray(
            positions.value_in_unit(unit.angstrom),
            dtype=float,
        )

        forces = np.asarray(
            state.getForces(asNumpy=True).value_in_unit(
                unit.kilojoule_per_mole / unit.nanometer
            ),
            dtype=float,
        )

    finally:
        del context
        del integrator

    need(
        np.isfinite(x).all()
        and np.isfinite(forces).all(),
        "Nonfinite minimization result",
    )

    rms_force = float(
        np.sqrt(np.mean(np.sum(forces**2, axis=1)))
    )

    need(
        math.isfinite(rms_force)
        and all(
            math.isfinite(value)
            for stage in energies
            for value in (
                stage["energy_before_kjmol"],
                stage["energy_after_kjmol"],
            )
        ),
        "Nonfinite energy or RMS force",
    )

    reference = qc.cif_backbone(cif)

    geom = recovery.geometry(
        top, x, reference, sequence, expected, x0
    )

    geom["checks"]["residual_force"] = (
        rms_force <= 15.0
    )

    # Additional tracking for the entire restrained backbone.
    ca_indices = [
        recovery.atom(residue, "CA")
        for residue in residues
    ]

    max_ca_move = max(
        float(np.linalg.norm(x[i] - x0[i]))
        for i in ca_indices
    )

    geom["max_all_ca_displacement_A"] = max_ca_move
    geom["checks"]["all_ca_displacement"] = (
        max_ca_move <= 1.5
    )

    passed = all(geom["checks"].values())

    print(
        "GEOMETRY_CHECKS:",
        json.dumps(geom["checks"], sort_keys=True),
        flush=True,
    )

    print(
        "C_OXT_A:", round(geom["terminal_coxt_A"], 4),
        "O_OXT_A:", round(geom["terminal_ooxt_A"], 4),
        "MIN_HEAVY_A:",
        round(
            geom["min_nonbonded_heavy_A_capped_at_2_5"], 4
        ),
        "MAX_CA_MOVE_A:", round(max_ca_move, 4),
        "RMS_FORCE:", round(rms_force, 4),
        flush=True,
    )

    DEST.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        dir=DEST.parent,
        prefix=".oxt16574_relax_",
    ) as temp:
        staging = Path(temp)

        pdb_out = staging / "relaxed.pdb"
        xyz_out = staging / "relaxed.xyz"

        with pdb_out.open("x") as f:
            PDBFile.writeFile(
                top, positions, f, keepIds=True
            )

        prep.write_xyz(
            xyz_out, top, x,
            f"{pid} targeted OXT OpenMM relaxation",
        )

        reread = PDBFile(str(pdb_out))

        rt = np.asarray(
            reread.positions.value_in_unit(
                unit.angstrom
            ),
            dtype=float,
        )

        need(
            recovery.signature(reread.topology)
            == recovery.signature(top)
            and rt.shape == x.shape
            and np.max(np.linalg.norm(
                rt - x, axis=1
            )) < 0.003,
            "PDB roundtrip mismatch",
        )

        record = {
            "peptide_id": pid,
            "task_id": TASK,
            "method": "restrained_openmm_oxt16574_v1",
            "forcefield": "amber14-all + implicit/gbn2",
            "restraint_anchor_type":
                "all_backbone_N_CA_C_O_and_disulfide_SG",
            "restraint_stages_kjmol_nm2": [2000.0, 300.0],
            "source_pdb_sha256": sha(input_pdb),
            "source_xyz_sha256": sha(input_xyz),
            "source_af3_sha256": sha(cif),
            "source_raw_sha256": sha(raw_path),
            "relaxed_pdb_sha256": sha(pdb_out),
            "relaxed_xyz_sha256": sha(xyz_out),
            "disulfide_pairs_1based": sorted(expected),
            "total_charge": charge,
            "restraint_energies": energies,
            "rms_force_kjmol_nm": rms_force,
            "geometry": geom,
            "relaxation_status": (
                "RELAXATION_SCREEN_PASS"
                if passed else "RELAXATION_REVIEW"
            ),
            "independent_chemistry_qc": "PENDING",
            "xtb_release": False,
        }

        (staging / "metadata.json").write_text(
            json.dumps(record, indent=2) + "\n"
        )

        os.rename(staging, DEST)

    print("RELAXATION_STATUS:", record["relaxation_status"])
    print("OUTPUT:", DEST)
    print("ORIGINAL_FILES_UNCHANGED")
    print("INDEPENDENT_CHEMISTRY_QC_PENDING")
    print("XTB_RELEASE_NO")

    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-only", action="store_true")
    arguments = parser.parse_args()
    run(arguments.check_only)
