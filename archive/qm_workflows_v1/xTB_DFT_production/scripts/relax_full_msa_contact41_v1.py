#!/usr/bin/env python3
"""Restrained OpenMM relaxation of 41 Full-MSA contact cases.

Uses original prepared structures, never overwrites them.
Independent chemistry QC remains mandatory. No xTB.
"""

import argparse
import csv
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
import preflight_full_msa_contact41_v1 as preflight
import relax_full_msa_screen27_v1 as existing

ROOT = Path(__file__).resolve().parents[4]
PROVENANCE = preflight.PROVENANCE
PROVENANCE_SHA = preflight.PROVENANCE_SHA

DEST = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_contact41_relaxed_v1"
)


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cohort():
    need(
        sha(PROVENANCE) == PROVENANCE_SHA,
        "Frozen provenance changed",
    )

    with PROVENANCE.open(newline="", encoding="utf-8") as f:
        records = list(csv.DictReader(f))

    need(len(records) == 1022, "Cohort size mismatch")

    selected = sorted(
        (
            r for r in records
            if r["review_status"] == "CONTACT_REVIEW"
        ),
        key=lambda r: int(r["task_id"]),
    )

    need(len(selected) == 41, "Expected 41 contact cases")
    need(
        len({r["peptide_id"] for r in selected}) == 41,
        "Duplicate peptides",
    )

    return selected


def run(index, check_only):
    selected = cohort()
    need(0 <= index < 41, "Index must be 0..40")

    record = selected[index]
    task = int(record["task_id"])
    row = prep.read_manifest()[task]

    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()
    folder = prep.OUT / pid.lower()
    target = DEST / pid.lower()

    need(
        record["peptide_id"].upper() == pid,
        "Manifest mismatch",
    )
    need(not target.exists(), f"Output exists: {target}")

    ff = ForceField(
        "amber14-all.xml",
        "implicit/gbn2.xml",
    )

    # Reuse the already tested independent input preflight.
    preflight.check(task, record, prep.read_manifest(), ff)

    meta = json.loads(
        (folder / "metadata.json").read_text()
    )

    pdb_path = folder / "input.pdb"
    xyz_path = folder / "input.xyz"
    cif = Path(row["canonical_ibu_cif"])

    pdb = PDBFile(str(pdb_path))
    top = pdb.topology
    atoms = list(top.atoms())
    residues = prep.residues(top, sequence)

    elements, xyz = qc.read_xyz(xyz_path)
    x0 = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    need(
        elements == [
            a.element.symbol.upper() for a in atoms
        ]
        and np.max(np.linalg.norm(
            x0 - xyz, axis=1
        )) < 0.003,
        "PDB/XYZ coordinate mismatch",
    )

    raw_path = prep.RAW / f"{pid}.json"
    raw = json.loads(raw_path.read_text())

    expected_ss = prep.disulfide_pairs(
        raw,
        sequence,
        int(row["disulfide_bond_count"]),
    )

    reference = qc.cif_backbone(cif)

    pre = existing.geometry(
        top, xyz, reference, sequence, expected_ss, xyz
    )

    need(
        pre["checks"]["disulfide_geometry"]
        and pre["checks"]["chirality"]
        and pre["checks"]["covalent_bonds"]
        and pre["checks"]["terminal_coxt"]
        and pre["checks"]["terminal_ooxt"],
        "Invalid starting chemistry",
    )

    system = ff.createSystem(
        top, nonbondedMethod=NoCutoff, constraints=None
    )

    nb = [
        f for f in system.getForces()
        if isinstance(f, NonbondedForce)
    ]
    need(len(nb) == 1, "Nonbonded force missing")

    charge = sum(
        nb[0].getParticleParameters(i)[0].value_in_unit(
            unit.elementary_charge
        )
        for i in range(len(atoms))
    )

    need(
        abs(charge-int(meta["charge"])) < 0.01,
        "Charge mismatch",
    )

    # Restrain C-alpha positions and disulfide SG atoms.
    # Allow sidechains and other backbone atoms to relax.
    anchors = {
        existing.atom(r, "CA") for r in residues
    }

    sulfur = prep.sulfur_atoms(top, sequence)
    sg_indices = set()

    for i, j in expected_ss:
        sg_indices.add(sulfur[i].index)
        sg_indices.add(sulfur[j].index)

    anchors.update(sg_indices)

    restraint = CustomExternalForce(
        "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)"
    )
    restraint.addGlobalParameter("k", 2000.0)

    for label in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(label)

    for i in sorted(anchors):
        restraint.addParticle(
            i, [float(v) for v in x0[i]/10.0]
        )

    system.addForce(restraint)

    print(
        f"INDEX={index} TASK={task} ID={pid} "
        f"ATOMS={len(atoms)} SS={len(expected_ss)} "
        f"ANCHORS={len(anchors)}",
        flush=True,
    )

    if check_only:
        print("RELAXATION_PREFLIGHT_PASS")
        print("NO_FILES_MODIFIED")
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

            e0 = context.getState(
                getEnergy=True
            ).getPotentialEnergy().value_in_unit(
                unit.kilojoule_per_mole
            )

            LocalEnergyMinimizer.minimize(
                context,
                tolerance=10.0,
                maxIterations=2500,
            )

            e1 = context.getState(
                getEnergy=True
            ).getPotentialEnergy().value_in_unit(
                unit.kilojoule_per_mole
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

    need(np.isfinite(x).all(), "Nonfinite positions")
    need(np.isfinite(forces).all(), "Nonfinite forces")

    rms_force = float(
        np.sqrt(np.mean(np.sum(forces**2, axis=1)))
    )

    need(
        math.isfinite(rms_force)
        and all(
            math.isfinite(v)
            for stage in energies
            for v in (
                stage["energy_before_kjmol"],
                stage["energy_after_kjmol"],
            )
        ),
        "Nonfinite minimization result",
    )

    geometry = existing.geometry(
        top, x, reference, sequence, expected_ss, xyz
    )

    geometry["checks"]["residual_force"] = (
        rms_force <= 15.0
    )

    passed = all(geometry["checks"].values())

    print(
        f"INITIAL_MIN_HEAVY="
        f"{pre['min_nonbonded_heavy_A_capped_at_2_5']:.4f}"
    )
    print(
        f"FINAL_MIN_HEAVY="
        f"{geometry['min_nonbonded_heavy_A_capped_at_2_5']:.4f}"
    )
    print(
        f"MAX_CA_MOVE="
        f"{geometry['max_core_ca_displacement_A']:.4f}"
    )
    print(
        f"MAX_SG_MOVE="
        f"{geometry['max_sg_displacement_A']:.4f}"
    )
    print(f"RMS_FORCE={rms_force:.4f}")
    print(
        "CHECKS="
        + json.dumps(geometry["checks"], sort_keys=True)
    )

    DEST.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        dir=DEST,
        prefix=f".{pid.lower()}_"
    ) as tmp:
        staging = Path(tmp)

        pdb_out = staging / "relaxed.pdb"
        xyz_out = staging / "relaxed.xyz"

        with pdb_out.open("x") as f:
            PDBFile.writeFile(
                top, positions, f, keepIds=True
            )

        prep.write_xyz(
            xyz_out, top, x,
            f"{pid} contact41 restrained OpenMM v1",
        )

        roundtrip = PDBFile(str(pdb_out))
        rt = np.asarray(
            roundtrip.positions.value_in_unit(unit.angstrom),
            dtype=float,
        )

        need(
            existing.signature(roundtrip.topology)
            == existing.signature(top)
            and rt.shape == x.shape
            and np.max(np.linalg.norm(rt-x, axis=1)) < 0.003,
            "Relaxed PDB roundtrip mismatch",
        )

        result = {
            "peptide_id": pid,
            "task_id": task,
            "method": "full_msa_contact41_openmm_v1",
            "forcefield": "amber14-all + implicit/gbn2",
            "restraint_anchor_type": "all_CA_and_disulfide_SG",
            "restraint_stages_kjmol_nm2": [2000.0, 300.0],
            "source_pdb_sha256": sha(pdb_path),
            "source_xyz_sha256": sha(xyz_path),
            "source_af3_sha256": sha(cif),
            "source_raw_sha256": sha(raw_path),
            "provenance_report_sha256": PROVENANCE_SHA,
            "relaxed_pdb_sha256": sha(pdb_out),
            "relaxed_xyz_sha256": sha(xyz_out),
            "disulfide_pairs_1based": sorted(expected_ss),
            "total_charge": charge,
            "restraint_energies": energies,
            "rms_force_kjmol_nm": rms_force,
            "geometry": geometry,
            "relaxation_status": (
                "RELAXATION_SCREEN_PASS"
                if passed else "RELAXATION_REVIEW"
            ),
            "independent_chemistry_qc": "PENDING",
            "xtb_release": False,
        }

        (staging / "metadata.json").write_text(
            json.dumps(result, indent=2) + "\n"
        )

        os.rename(staging, target)

    print(
        f"RELAXATION_STATUS={result['relaxation_status']}",
        flush=True,
    )
    print(f"OUTPUT={target}", flush=True)
    print("ORIGINAL_FILES_UNCHANGED")
    print("INDEPENDENT_QC_PENDING")
    print("XTB_RELEASE_NO")

    if not passed:
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--index", type=int, required=True)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()

    run(args.index, args.check_only)


if __name__ == "__main__":
    main()
