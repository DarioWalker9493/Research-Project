#!/usr/bin/env python3
"""Restrained OpenMM recovery of nine Full-MSA pilot conformers.

Immutable inputs. Independent chemistry QC remains mandatory.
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
from scipy.spatial import cKDTree

from openmm import (
    Context, CustomExternalForce, LocalEnergyMinimizer,
    NonbondedForce, Platform, VerletIntegrator, unit,
)
from openmm.app import ForceField, NoCutoff, PDBFile

import prepare_full_msa_unmodified_v1 as prep
import qc_full_msa_unmodified_prepared_v1 as qc


ROOT = Path(__file__).resolve().parents[4]
SOURCE = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_screen27_v1"
)
DEST = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_screen27_relaxed_v1"
)

PLAN_SHA = (
    "0c16316d11379c23669f0fbe4c74e70bba65a32883bd255b9d36f9f0ad44b580"
)

SCREEN = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_remaining32_torsion_screen_v1.csv"
)

SCREEN_SHA = (
    "2920da7e11cceb5b452606c3a9f343526815d88521a8a933680eb509f4d6a61f"
)

PLAN = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_severe_recovery_plan_v1.csv"
)


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def atom(residue, name):
    hits = [a.index for a in residue.atoms() if a.name == name]
    need(len(hits) == 1, f"Invalid atom {name}")
    return hits[0]


def signature(topology):
    atoms = tuple(
        (a.index, a.name, a.element.symbol, a.residue.index)
        for a in topology.atoms()
    )
    bonds = frozenset(
        tuple(sorted((a.index, b.index)))
        for a, b in topology.bonds()
    )
    return atoms, bonds


def geometry(top, x, reference, sequence, expected, x0):
    atoms = list(top.atoms())
    residues = list(top.residues())
    sulfur = prep.sulfur_atoms(top, sequence)

    adjacency = {a.index: set() for a in atoms}
    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    first_n = atom(residues[0], "N")
    last_c = atom(residues[-1], "C")
    last_o = atom(residues[-1], "O")
    last_oxt = atom(residues[-1], "OXT")

    def dist(a, b):
        return float(np.linalg.norm(x[a] - x[b]))

    nc = dist(first_n, last_c)
    no = min(dist(first_n, last_o), dist(first_n, last_oxt))
    coxt = dist(last_c, last_oxt)
    ooxt = dist(last_o, last_oxt)

    heavy = [
        a.index for a in atoms
        if a.element.symbol != "H"
    ]

    tree = cKDTree(x[heavy])
    min_heavy = 2.5

    for i, j in tree.query_pairs(r=2.5):
        a, b = heavy[i], heavy[j]

        if b in adjacency[a]:
            continue
        if any(b in adjacency[k] for k in adjacency[a]):
            continue

        min_heavy = min(min_heavy, dist(a, b))

    bond_ok = True
    worst_bond = ""

    for a, b in top.bonds():
        d = dist(a.index, b.index)

        if "H" in (a.element.symbol, b.element.symbol):
            low, high = 0.65, 1.40
        elif a.element.symbol == b.element.symbol == "S":
            low, high = 1.70, 2.50
        else:
            low, high = 0.90, 2.25

        if not low <= d <= high:
            bond_ok = False
            worst_bond = f"{a.index}-{b.index}:{d:.3f}"
            break

    ss_values = [
        dist(sulfur[a].index, sulfur[b].index)
        for a, b in sorted(expected)
    ]

    ss_ok = (
        prep.topology_ss_pairs(top, sequence) == expected
        and all(1.70 <= d <= 2.50 for d in ss_values)
    )

    stereo_checked = 0
    stereo_ok = True

    for i, aa in enumerate(sequence, 1):
        if aa == "G":
            continue

        old = qc.volume(reference, i)

        if old is None:
            continue

        names = {
            a.name: a.index
            for a in residues[i-1].atoms()
        }

        if not all(
            k in names for k in ("CA", "N", "C", "CB")
        ):
            continue

        ca, n, c, cb = [
            x[names[k]]
            for k in ("CA", "N", "C", "CB")
        ]

        new = float(np.linalg.det(
            np.stack((n-ca, c-ca, cb-ca))
        ))

        stereo_checked += 1

        if abs(old) <= 0.20 or abs(new) <= 0.20 or old * new <= 0:
            stereo_ok = False

    core_ca = [
        atom(r, "CA")
        for r in residues[:-3]
    ]

    max_core_move = max(
        (
            float(np.linalg.norm(x[i] - x0[i]))
            for i in core_ca
        ),
        default=0.0,
    )

    sg_indices = {
        sulfur[i].index
        for pair in expected
        for i in pair
    }

    max_sg_move = max(
        (
            float(np.linalg.norm(x[i] - x0[i]))
            for i in sg_indices
        ),
        default=0.0,
    )

    checks = {
        "terminal_nc": nc >= 3.0,
        "terminal_no": no >= 2.3,
        "terminal_coxt": 1.15 <= coxt <= 1.60,
        "terminal_ooxt": 1.8 <= ooxt <= 2.8,
        "nonbonded_heavy": min_heavy >= 2.0,
        "all_atom_overlap": not bool(
            cKDTree(x).query_pairs(r=0.55)
        ),
        "covalent_bonds": bond_ok,
        "disulfide_geometry": ss_ok,
        "chirality": stereo_ok and stereo_checked > 0,
        "core_displacement": max_core_move <= 1.5,
        "sulfur_displacement": max_sg_move <= 1.0,
    }

    return {
        "checks": checks,
        "terminal_nc_A": nc,
        "terminal_no_min_A": no,
        "terminal_coxt_A": coxt,
        "terminal_ooxt_A": ooxt,
        "min_nonbonded_heavy_A_capped_at_2_5": min_heavy,
        "ss_distances_A": ss_values,
        "max_core_ca_displacement_A": max_core_move,
        "max_sg_displacement_A": max_sg_move,
        "stereo_checked": stereo_checked,
        "first_bad_bond": worst_bond,
    }


def screen27_task_for_index(index):
    need(sha(SCREEN) == SCREEN_SHA, "Screen SHA256 mismatch")
    need(sha(PLAN) == PLAN_SHA, "Plan SHA256 mismatch")

    with SCREEN.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    need(len(rows) == 32, "Expected 32 screening rows")

    tasks = []
    seen = set()

    for row in rows:
        task = int(row["task_id"])
        need(task not in seen, "Duplicate task in screen")
        seen.add(task)

        status = row["status"]

        if status == "SCREEN_CANDIDATES_FOUND":
            need(
                int(row["selected_count"]) == 3,
                "Expected three candidates per peptide",
            )
            tasks.append(task)
        else:
            need(
                status == "NO_CANDIDATES_IN_TESTED_GRID",
                f"Unexpected screen status: {status}",
            )

    tasks.sort()

    need(len(tasks) == 27, "Expected 27 selected peptides")
    need(0 <= index < 81, "Array index out of range")

    return tasks[index // 3]


def run(index, check_only):
    need(0 <= index < 81, "Index must be 0..80")

    task = screen27_task_for_index(index)
    rank = index % 3 + 1

    row = prep.read_manifest()[task]
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()
    cname = f"candidate_{rank:02d}"

    folder = SOURCE / pid.lower() / cname
    target = DEST / pid.lower() / cname

    need(not target.exists(), f"Output exists: {target}")

    meta = json.loads((folder / "metadata.json").read_text())

    need(
        meta["peptide_id"] == pid
        and int(meta["task_id"]) == task
        and int(meta["candidate_rank"]) == rank
        and meta["recovery_plan_sha256"] == PLAN_SHA
        and meta["torsion_screen_sha256"] == SCREEN_SHA
        and meta["status"] == "PRELIMINARY_GEOMETRY_SCREEN_PASS"
        and meta["xtb_release"] is False,
        "Candidate metadata mismatch",
    )

    input_pdb = folder / "input.pdb"
    input_xyz = folder / "input.xyz"

    need(
        sha(input_pdb) == meta["input_pdb_sha256"]
        and sha(input_xyz) == meta["input_xyz_sha256"],
        "Candidate SHA256 mismatch",
    )

    original = prep.OUT / pid.lower()
    original_pdb = original / "input.pdb"
    original_meta = json.loads(
        (original / "metadata.json").read_text()
    )

    need(
        sha(original_pdb)
        == original_meta["input_pdb_sha256"]
        == meta["source_pdb_sha256"],
        "Original prepared PDB changed",
    )

    cif = Path(row["canonical_ibu_cif"])

    need(
        sha(cif)
        == original_meta["source_cif_sha256"]
        == meta["source_af3_sha256"],
        "Original AF3 CIF changed",
    )

    raw = json.loads(
        (prep.RAW / f"{pid}.json").read_text()
    )

    expected = prep.disulfide_pairs(
        raw, sequence, int(row["disulfide_bond_count"])
    )

    need(
        sorted(expected) == sorted(
            tuple(v) for v in meta["disulfide_pairs"]
        ),
        "Disulfide annotation mismatch",
    )

    pdb = PDBFile(str(input_pdb))
    source_pdb = PDBFile(str(original_pdb))

    top = pdb.topology
    atoms = list(top.atoms())
    residues = prep.residues(top, sequence)

    need(
        signature(top) == signature(source_pdb.topology),
        "Candidate topology differs from original",
    )

    need(
        prep.topology_ss_pairs(top, sequence) == expected,
        "Disulfide connectivity mismatch",
    )

    x0 = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    xyz_elements, xyz_coords = qc.read_xyz(input_xyz)

    need(
        xyz_elements == [
            a.element.symbol.upper() for a in atoms
        ]
        and np.max(np.linalg.norm(
            x0 - xyz_coords, axis=1
        )) < 0.003,
        "PDB/XYZ inconsistency",
    )

    reference = qc.cif_backbone(cif)

    pre = geometry(
        top, x0, reference, sequence, expected, x0
    )

    need(
        pre["checks"]["terminal_nc"]
        and pre["checks"]["terminal_no"]
        and pre["checks"]["disulfide_geometry"]
        and pre["checks"]["chirality"]
        and pre["min_nonbonded_heavy_A_capped_at_2_5"] >= 1.6,
        "Starting conformer failed preliminary QC",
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

    forces = [
        f for f in system.getForces()
        if isinstance(f, NonbondedForce)
    ]

    need(len(forces) == 1, "NonbondedForce mismatch")
    nb = forces[0]

    charge = sum(
        nb.getParticleParameters(i)[0].value_in_unit(
            unit.elementary_charge
        )
        for i in range(len(atoms))
    )

    need(
        abs(charge - int(original_meta["charge"])) < 0.01,
        "Force-field charge mismatch",
    )

    print(
        f"INDEX={index} TASK={task} ID={pid} "
        f"CANDIDATE={cname} SS={len(expected)}",
        flush=True,
    )

    if check_only:
        print("RELAXATION_PREFLIGHT_PASS")
        print("NO_FILES_MODIFIED")
        return

    # Retain the original folded core while allowing
    # terminal conformational relaxation.
    anchor_indices = set()

    for residue in residues[:-3]:
        for a in residue.atoms():
            if a.name in ("N", "CA", "C", "O"):
                anchor_indices.add(a.index)

    sulfur = prep.sulfur_atoms(top, sequence)

    for pair in expected:
        for i in pair:
            anchor_indices.add(sulfur[i].index)

    need(bool(anchor_indices), "No restraint anchors")

    restraint = CustomExternalForce(
        "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)"
    )

    restraint.addGlobalParameter("k", 2000.0)

    for name in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(name)

    for i in sorted(anchor_indices):
        restraint.addParticle(
            i, [float(v) for v in x0[i] / 10.0]
        )

    restraint.setForceGroup(1)
    system.addForce(restraint)

    integrator = VerletIntegrator(
        0.001 * unit.picoseconds
    )
    platform = Platform.getPlatformByName("CPU")

    context = Context(
        system, integrator, platform,
        {"Threads": "2"},
    )

    try:
        context.setPositions(pdb.positions)

        energies = []

        for k in (2000.0, 300.0):
            context.setParameter("k", k)

            initial = context.getState(getEnergy=True)
            e0 = initial.getPotentialEnergy().value_in_unit(
                unit.kilojoule_per_mole
            )

            LocalEnergyMinimizer.minimize(
                context,
                tolerance=10.0,
                maxIterations=2500,
            )

            finished = context.getState(getEnergy=True)
            e1 = finished.getPotentialEnergy().value_in_unit(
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

        force = np.asarray(
            state.getForces(asNumpy=True).value_in_unit(
                unit.kilojoule_per_mole / unit.nanometer
            ),
            dtype=float,
        )

    finally:
        del context
        del integrator

    need(np.isfinite(x).all(), "Nonfinite coordinates")
    need(np.isfinite(force).all(), "Nonfinite forces")

    rms_force = float(
        np.sqrt(np.mean(np.sum(force**2, axis=1)))
    )

    need(
        math.isfinite(rms_force)
        and all(
            math.isfinite(v)
            for entry in energies
            for v in (
                entry["energy_before_kjmol"],
                entry["energy_after_kjmol"],
            )
        ),
        "Nonfinite minimization result",
    )

    result = geometry(
        top, x, reference, sequence, expected, x0
    )

    result["checks"]["residual_force"] = (
        rms_force <= 15.0
    )

    passed = all(result["checks"].values())

    print(
        f"ENERGIES={json.dumps(energies)}",
        flush=True,
    )
    print(
        f"RMS_FORCE={rms_force:.3f} "
        f"NC={result['terminal_nc_A']:.3f} "
        f"NO={result['terminal_no_min_A']:.3f} "
        f"MIN_HEAVY={result['min_nonbonded_heavy_A_capped_at_2_5']:.3f}",
        flush=True,
    )
    print(
        f"CHECKS={json.dumps(result['checks'], sort_keys=True)}",
        flush=True,
    )

    target.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        dir=target.parent,
        prefix=f".{cname}_",
    ) as scratch:

        staging = Path(scratch)
        pdb_out = staging / "relaxed.pdb"
        xyz_out = staging / "relaxed.xyz"

        with pdb_out.open("x") as f:
            PDBFile.writeFile(
                top, positions, f, keepIds=True
            )

        prep.write_xyz(
            xyz_out, top, x,
            f"{pid} {cname} OpenMM restrained relaxation",
        )

        roundtrip = PDBFile(str(pdb_out))

        rt = np.asarray(
            roundtrip.positions.value_in_unit(unit.angstrom),
            dtype=float,
        )

        need(
            signature(roundtrip.topology) == signature(top)
            and rt.shape == x.shape
            and np.max(np.linalg.norm(rt-x, axis=1)) < 0.003,
            "Relaxed PDB round-trip mismatch",
        )

        record = {
            "peptide_id": pid,
            "task_id": task,
            "candidate": cname,
            "method": "restrained_openmm_full_msa_screen27_v1",
            "forcefield": "amber14-all + implicit/gbn2",
            "original_candidate_pdb_sha256": sha(input_pdb),
            "original_af3_sha256": sha(cif),
            "relaxed_pdb_sha256": sha(pdb_out),
            "relaxed_xyz_sha256": sha(xyz_out),
            "disulfide_pairs_1based": sorted(expected),
            "total_charge": charge,
            "restraint_energies": energies,
            "rms_force_kjmol_nm": rms_force,
            "geometry": result,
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

        os.rename(staging, target)

    print(
        f"RELAXATION_STATUS={record['relaxation_status']}",
        flush=True,
    )
    print("OUTPUT:", target, flush=True)
    print("ORIGINAL_FILES_UNCHANGED")
    print("INDEPENDENT_QC_PENDING")
    print("NO_XTB_EXECUTED")

    if not passed:
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--index", type=int, required=True
    )
    parser.add_argument(
        "--check-only", action="store_true"
    )
    args = parser.parse_args()
    run(args.index, args.check_only)


if __name__ == "__main__":
    main()
