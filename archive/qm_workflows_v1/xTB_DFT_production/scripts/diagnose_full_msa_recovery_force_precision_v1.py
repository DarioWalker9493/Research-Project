#!/usr/bin/env python3
"""Read-only force-precision audit for nine Full-MSA recovery pilots."""

import hashlib
import json
from pathlib import Path

import numpy as np

from openmm import CustomExternalForce, unit
from openmm.app import ForceField, NoCutoff, PDBFile

import qc_full_msa_unmodified_prepared_v1 as qc
import qc_full_msa_severe_relaxed_pilot_v1 as independent


ROOT = Path(__file__).resolve().parents[4]

SOURCE = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_pilot_v1"
)

RELAXED = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_relaxed_pilot_v1"
)

PILOTS = (
    "dbaaspr_1521",
    "dbaasps_17218",
    "dbaasps_3857",
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inspect(pid, rank, forcefield):
    name = f"candidate_{rank:02d}"

    source = SOURCE / pid / name
    final = RELAXED / pid / name

    cm = json.loads(
        (source / "metadata.json").read_text()
    )
    rm = json.loads(
        (final / "metadata.json").read_text()
    )

    candidate_pdb = source / "input.pdb"
    relaxed_pdb = final / "relaxed.pdb"
    relaxed_xyz = final / "relaxed.xyz"

    assert sha(candidate_pdb) == cm["input_pdb_sha256"]
    assert sha(relaxed_pdb) == rm["relaxed_pdb_sha256"]
    assert sha(relaxed_xyz) == rm["relaxed_xyz_sha256"]

    candidate = PDBFile(str(candidate_pdb))
    model = PDBFile(str(relaxed_pdb))

    assert (
        independent.topology_signature(candidate.topology)
        == independent.topology_signature(model.topology)
    )

    top = model.topology
    atoms = list(top.atoms())
    residues = list(top.residues())

    elements, xyz = qc.read_xyz(relaxed_xyz)

    assert elements == [
        a.element.symbol.upper() for a in atoms
    ]

    pdb_xyz = np.asarray(
        model.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    candidate_xyz = np.asarray(
        candidate.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    delta = np.linalg.norm(
        pdb_xyz - xyz, axis=1
    )

    assert len(xyz) == len(atoms)
    assert np.isfinite(xyz).all()
    assert float(delta.max()) < 0.003

    system = forcefield.createSystem(
        top,
        nonbondedMethod=NoCutoff,
        constraints=None,
    )

    restraint = CustomExternalForce(
        "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)"
    )

    restraint.addGlobalParameter("k", 300.0)

    for label in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(label)

    anchors = set()

    for residue in residues[:-3]:
        for atom in residue.atoms():
            if atom.name in ("N", "CA", "C", "O"):
                anchors.add(atom.index)

    for a, b in rm["disulfide_pairs_1based"]:
        for position in (a, b):
            residue = residues[position - 1]
            sulfur = [
                atom.index
                for atom in residue.atoms()
                if atom.name == "SG"
            ]

            assert len(sulfur) == 1
            anchors.add(sulfur[0])

    for i in sorted(anchors):
        restraint.addParticle(
            i,
            [float(v) for v in candidate_xyz[i] / 10.0],
        )

    restraint.setForceGroup(1)
    system.addForce(restraint)

    e_pdb, rms_pdb = independent.evaluate_forces(
        system, model.positions
    )

    e_xyz, rms_xyz = independent.evaluate_forces(
        system, xyz * unit.angstrom
    )

    reported_rms = float(
        rm["rms_force_kjmol_nm"]
    )

    reported_energy = float(
        rm["restraint_energies"][-1][
            "energy_after_kjmol"
        ]
    )

    print(
        f"\nPEPTIDE={pid.upper()} CANDIDATE={name}"
    )

    print(
        f"MAX_PDB_XYZ_DELTA_A={float(delta.max()):.6f}"
    )

    print(
        f"REPORTED_RMS={reported_rms:.6f} "
        f"PDB_RMS={rms_pdb:.6f} "
        f"XYZ_RMS={rms_xyz:.6f}"
    )

    print(
        f"PDB_RMS_ERROR={abs(rms_pdb-reported_rms):.6f} "
        f"XYZ_RMS_ERROR={abs(rms_xyz-reported_rms):.6f}"
    )

    print(
        f"REPORTED_ENERGY={reported_energy:.6f} "
        f"PDB_ENERGY={e_pdb:.6f} "
        f"XYZ_ENERGY={e_xyz:.6f}"
    )

    if (
        abs(rms_xyz - reported_rms) <= 2.0
        and abs(rms_pdb - reported_rms) > 2.0
    ):
        print("DIAGNOSIS=PDB_ROUNDING_SUPPORTED")
    elif abs(rms_xyz - reported_rms) <= 2.0:
        print("DIAGNOSIS=XYZ_REPRODUCES_RECORDED_FORCE")
    else:
        print("DIAGNOSIS=FURTHER_INVESTIGATION_REQUIRED")


def main():
    ff = ForceField(
        "amber14-all.xml",
        "implicit/gbn2.xml",
    )

    for pid in PILOTS:
        for rank in (1, 2, 3):
            inspect(pid, rank, ff)

    print("\nFORCE_PRECISION_DIAGNOSTIC_COMPLETE")
    print("NO_FILES_MODIFIED")
    print("ORIGINAL_QC_REPORT_PRESERVED")
    print("XTB_RELEASE_NO")


if __name__ == "__main__":
    main()
