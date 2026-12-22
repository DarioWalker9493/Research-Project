#!/usr/bin/env python3
"""Independent, read-only QC of nine relaxed Full-MSA conformers."""

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from openmm import (
    Context, CustomExternalForce, NonbondedForce,
    Platform, VerletIntegrator, unit,
)
from openmm.app import ForceField, NoCutoff, PDBFile

import prepare_full_msa_unmodified_v1 as prep
import qc_full_msa_unmodified_prepared_v1 as qc


ROOT = Path(__file__).resolve().parents[4]
CANDIDATES = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_pilot_v1"
)
RELAXED = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_relaxed_pilot_v1"
)
REPORT = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_severe_relaxed_independent_qc_v2.csv"
)
PLAN = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_severe_recovery_plan_v1.csv"
)
PLAN_SHA = (
    "0c16316d11379c23669f0fbe4c74e70bba65a32883bd255b9d36f9f0ad44b580"
)
TASKS = (82, 658, 912)


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def topology_signature(top):
    return (
        tuple(
            (a.index, a.name, a.element.symbol, a.residue.index)
            for a in top.atoms()
        ),
        frozenset(
            tuple(sorted((a.index, b.index)))
            for a, b in top.bonds()
        ),
    )


def named(residue, name):
    hits = [a.index for a in residue.atoms() if a.name == name]
    need(len(hits) == 1, f"Invalid atom {name}")
    return hits[0]


def signed_volume(x, residue, center, neighbours):
    c = named(residue, center)
    ids = [named(residue, n) for n in neighbours]
    return float(np.linalg.det(np.stack([
        x[i] - x[c] for i in ids
    ])))


def stereochemistry(original, relaxed, top, sequence, cif):
    residues = list(top.residues())
    ca_reference = qc.cif_backbone(cif)
    checked_ca = 0
    checked_sidechain = 0

    for i, (residue, aa) in enumerate(zip(residues, sequence), 1):
        if aa != "G":
            old = signed_volume(
                original, residue, "CA", ("N", "C", "CB")
            )
            new = signed_volume(
                relaxed, residue, "CA", ("N", "C", "CB")
            )
            af3 = qc.volume(ca_reference, i)

            need(
                abs(old) > 0.20 and abs(new) > 0.20
                and old * new > 0,
                f"C-alpha inversion/degeneracy at residue {i}",
            )
            if af3 is not None:
                need(
                    abs(af3) > 0.20 and af3 * new > 0,
                    f"AF3 chirality mismatch at residue {i}",
                )
            checked_ca += 1

        if aa in ("I", "T"):
            neighbours = (
                ("CA", "CG1", "CG2")
                if aa == "I"
                else ("CA", "OG1", "CG2")
            )
            old = signed_volume(
                original, residue, "CB", neighbours
            )
            new = signed_volume(
                relaxed, residue, "CB", neighbours
            )
            need(
                abs(old) > 0.20 and abs(new) > 0.20
                and old * new > 0,
                f"Sidechain stereochemistry changed at residue {i}",
            )
            checked_sidechain += 1

    need(checked_ca > 0, "No stereocenters checked")
    return checked_ca, checked_sidechain


def geometry(top, x, sequence, expected):
    residues = list(top.residues())
    atoms = list(top.atoms())
    adjacency = {a.index: set() for a in atoms}

    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

        d = float(np.linalg.norm(x[a.index] - x[b.index]))

        if "H" in (a.element.symbol, b.element.symbol):
            lo, hi = 0.65, 1.40
        elif a.element.symbol == b.element.symbol == "S":
            lo, hi = 1.70, 2.50
        else:
            lo, hi = 0.90, 2.25

        need(
            lo <= d <= hi,
            f"Invalid covalent bond {a.index}-{b.index}: {d:.3f} A",
        )

    def distance(a, b):
        return float(np.linalg.norm(x[a] - x[b]))

    first_n = named(residues[0], "N")
    last_c = named(residues[-1], "C")
    last_o = named(residues[-1], "O")
    last_oxt = named(residues[-1], "OXT")

    need(
        last_c not in adjacency[first_n],
        "Unexpected head-to-tail covalent bond",
    )

    nc = distance(first_n, last_c)
    no = min(
        distance(first_n, last_o),
        distance(first_n, last_oxt),
    )

    need(nc >= 3.0, f"Terminal N-C overlap: {nc:.3f}")
    need(no >= 2.3, f"Terminal N-O overlap: {no:.3f}")

    coxt = distance(last_c, last_oxt)
    ooxt = distance(last_o, last_oxt)

    need(1.15 <= coxt <= 1.60, "C-OXT geometry invalid")
    need(1.80 <= ooxt <= 2.80, "O-OXT geometry invalid")

    for i, residue in enumerate(residues):
        n = named(residue, "N")
        ca = named(residue, "CA")
        c = named(residue, "C")
        o = named(residue, "O")

        need(
            1.25 <= distance(n, ca) <= 1.65,
            f"N-CA geometry: residue {i+1}",
        )
        need(
            1.30 <= distance(ca, c) <= 1.70,
            f"CA-C geometry: residue {i+1}",
        )
        need(
            1.10 <= distance(c, o) <= 1.55,
            f"C-O geometry: residue {i+1}",
        )

        if i + 1 < len(residues):
            next_n = named(residues[i+1], "N")
            need(
                1.20 <= distance(c, next_n) <= 1.60,
                f"Peptide bond geometry: {i+1}-{i+2}",
            )

    actual = prep.topology_ss_pairs(top, sequence)
    need(actual == expected, "Disulfide topology mismatch")

    sulfur = prep.sulfur_atoms(top, sequence)
    ss_distances = []

    for a, b in sorted(expected):
        d = distance(sulfur[a].index, sulfur[b].index)
        need(
            1.70 <= d <= 2.50,
            f"Disulfide {a}-{b} invalid: {d:.3f}",
        )
        ss_distances.append(d)

        for atom_index in (sulfur[a].index, sulfur[b].index):
            for neighbour in adjacency[atom_index]:
                need(
                    atoms[neighbour].element.symbol != "H",
                    "Disulfide sulfur carries hydrogen",
                )

    need(
        not cKDTree(x).query_pairs(r=0.55),
        "Severe all-atom overlap",
    )

    heavy = [
        a.index for a in atoms
        if a.element.symbol != "H"
    ]

    tree = cKDTree(x[heavy])
    minimum = 3.0
    worst = ""

    for i, j in tree.query_pairs(r=3.0):
        a, b = heavy[i], heavy[j]

        if b in adjacency[a]:
            continue
        if any(b in adjacency[k] for k in adjacency[a]):
            continue

        d = distance(a, b)

        if d < minimum:
            minimum = d
            worst = f"{a}-{b}"

    need(
        minimum >= 2.0,
        f"Nonbonded heavy-atom clash: {minimum:.3f} A {worst}",
    )

    return {
        "terminal_nc_A": nc,
        "terminal_no_A": no,
        "min_heavy_A_capped_at_3": minimum,
        "ss_distances_A": ss_distances,
    }


def evaluate_forces(system, positions):
    integrator = VerletIntegrator(0.001 * unit.picoseconds)
    context = Context(
        system,
        integrator,
        Platform.getPlatformByName("CPU"),
        {"Threads": "2"},
    )

    try:
        context.setPositions(positions)
        state = context.getState(
            getEnergy=True,
            getForces=True,
        )

        energy = float(
            state.getPotentialEnergy().value_in_unit(
                unit.kilojoule_per_mole
            )
        )
        forces = np.asarray(
            state.getForces(asNumpy=True).value_in_unit(
                unit.kilojoule_per_mole / unit.nanometer
            ),
            dtype=float,
        )
        rms = float(
            np.sqrt(np.mean(np.sum(forces**2, axis=1)))
        )

        need(
            math.isfinite(energy)
            and np.isfinite(forces).all()
            and math.isfinite(rms),
            "Nonfinite energy or forces",
        )
        return energy, rms
    finally:
        del context
        del integrator


def check(task, rank, rows, ff):
    row = rows[task]
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()
    name = f"candidate_{rank:02d}"

    prepared = prep.OUT / pid.lower()
    source = CANDIDATES / pid.lower() / name
    relaxed = RELAXED / pid.lower() / name

    pm = json.loads((prepared / "metadata.json").read_text())
    cm = json.loads((source / "metadata.json").read_text())
    rm = json.loads((relaxed / "metadata.json").read_text())

    need(
        pm["peptide_id"] == pid
        and cm["peptide_id"] == pid
        and rm["peptide_id"] == pid
        and cm["task_id"] == task
        and rm["task_id"] == task
        and cm["candidate_rank"] == rank
        and rm["candidate"] == name,
        "Metadata identity mismatch",
    )

    need(
        cm["recovery_plan_sha256"] == PLAN_SHA,
        "Recovery plan mismatch",
    )
    need(
        rm["relaxation_status"] == "RELAXATION_SCREEN_PASS"
        and rm["independent_chemistry_qc"] == "PENDING"
        and rm["xtb_release"] is False,
        "Unexpected relaxation status",
    )

    original_pdb = prepared / "input.pdb"
    candidate_pdb = source / "input.pdb"
    candidate_xyz = source / "input.xyz"
    relaxed_pdb = relaxed / "relaxed.pdb"
    relaxed_xyz = relaxed / "relaxed.xyz"
    cif = Path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"

    need(
        sha(original_pdb) == pm["input_pdb_sha256"]
        == cm["source_pdb_sha256"],
        "Original prepared structure SHA mismatch",
    )
    need(
        sha(cif) == pm["source_cif_sha256"]
        == cm["source_af3_sha256"]
        == rm["original_af3_sha256"],
        "AF3 structure SHA mismatch",
    )
    need(
        sha(raw_path) == pm["raw_json_sha256"],
        "DBAASP source changed",
    )
    need(
        sha(candidate_pdb) == cm["input_pdb_sha256"]
        == rm["original_candidate_pdb_sha256"]
        and sha(candidate_xyz) == cm["input_xyz_sha256"],
        "Recovery input SHA mismatch",
    )
    need(
        sha(relaxed_pdb) == rm["relaxed_pdb_sha256"]
        and sha(relaxed_xyz) == rm["relaxed_xyz_sha256"],
        "Relaxed structure SHA mismatch",
    )

    original = PDBFile(str(original_pdb))
    candidate = PDBFile(str(candidate_pdb))
    model = PDBFile(str(relaxed_pdb))
    top = model.topology
    residues = prep.residues(top, sequence)
    atoms = list(top.atoms())

    need(
        topology_signature(top)
        == topology_signature(original.topology)
        == topology_signature(candidate.topology),
        "Topology/atom order changed",
    )

    raw = json.loads(raw_path.read_text())
    expected = prep.disulfide_pairs(
        raw, sequence,
        int(row["disulfide_bond_count"]),
    )

    need(
        prep.topology_ss_pairs(top, sequence) == expected
        and sorted(expected) == sorted(
            tuple(p) for p in rm["disulfide_pairs_1based"]
        ),
        "Disulfide annotation mismatch",
    )

    x = np.asarray(
        model.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )
    x_original = np.asarray(
        original.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )
    x_candidate = np.asarray(
        candidate.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    elements, xyz = qc.read_xyz(relaxed_xyz)
    input_elements, input_xyz = qc.read_xyz(candidate_xyz)

    need(
        elements == input_elements
        == [a.element.symbol.upper() for a in atoms],
        "XYZ atom order mismatch",
    )
    need(
        np.max(np.linalg.norm(x-xyz, axis=1)) < 0.003
        and np.max(np.linalg.norm(
            x_candidate-input_xyz, axis=1
        )) < 0.003,
        "PDB/XYZ coordinate mismatch",
    )

    # PDB is retained for topology and atom mapping.
    # XYZ is the high-precision geometry reference.
    x = xyz.copy()

    geom = geometry(top, x, sequence, expected)
    ca_count, side_count = stereochemistry(
        x_original, x, top, sequence, cif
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
        abs(charge - int(pm["charge"])) < 0.01,
        "Force-field charge mismatch",
    )

    # Independent evaluation without positional restraints.
    unrestrained_energy, unrestrained_rms = evaluate_forces(
        system, xyz * unit.angstrom
    )

    # Rebuild the final-stage restraint independently
    # to check the reported minimization convergence.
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

    sulfur = prep.sulfur_atoms(top, sequence)
    for a, b in expected:
        anchors.add(sulfur[a].index)
        anchors.add(sulfur[b].index)

    for i in sorted(anchors):
        restraint.addParticle(
            i, [float(v) for v in x_candidate[i]/10.0]
        )

    system.addForce(restraint)

    restrained_energy, restrained_rms = evaluate_forces(
        system, xyz * unit.angstrom
    )

    recorded_rms = float(rm["rms_force_kjmol_nm"])
    recorded_energy = float(
        rm["restraint_energies"][-1]["energy_after_kjmol"]
    )

    rms_error = abs(restrained_rms - recorded_rms)
    energy_error = abs(restrained_energy - recorded_energy)

    need(
        restrained_rms <= 15.5
        and rms_error <= 0.1,
        f"Restrained RMS mismatch: "
        f"computed={restrained_rms:.6f}, "
        f"recorded={recorded_rms:.6f}, "
        f"error={rms_error:.6f}",
    )

    need(
        energy_error <= 0.1,
        f"Restrained energy mismatch: "
        f"computed={restrained_energy:.6f}, "
        f"recorded={recorded_energy:.6f}, "
        f"error={energy_error:.6f}",
    )

    first_energy = float(
        rm["restraint_energies"][0]["energy_before_kjmol"]
    )

    return {
        "task_id": task,
        "peptide_id": pid,
        "candidate": name,
        "ss_count": len(expected),
        "ca_stereo_checked": ca_count,
        "side_stereo_checked": side_count,
        "terminal_nc_A": round(geom["terminal_nc_A"], 4),
        "terminal_no_A": round(geom["terminal_no_A"], 4),
        "min_heavy_A_capped_at_3": round(
            geom["min_heavy_A_capped_at_3"], 4
        ),
        "ss_distances_A": json.dumps(
            [round(v, 4) for v in geom["ss_distances_A"]]
        ),
        "charge": round(charge, 4),
        "unrestrained_energy_kjmol": round(
            unrestrained_energy, 4
        ),
        "unrestrained_rms_force_kjmol_nm": round(
            unrestrained_rms, 4
        ),
        "restrained_rms_force_kjmol_nm": round(
            restrained_rms, 6
        ),
        "recorded_rms_force_kjmol_nm": round(
            recorded_rms, 6
        ),
        "rms_reproduction_error_kjmol_nm": round(
            rms_error, 6
        ),
        "restrained_energy_kjmol": round(
            restrained_energy, 6
        ),
        "recorded_energy_kjmol": round(
            recorded_energy, 6
        ),
        "energy_reproduction_error_kjmol": round(
            energy_error, 6
        ),
        "high_initial_energy_flag": first_energy > 1e5,
        "relaxed_pdb_sha256": sha(relaxed_pdb),
        "independent_qc_status": "PASS",
        "qc_detail": "",
        "xtb_release": "NO",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    need(sha(PLAN) == PLAN_SHA, "Recovery plan changed")

    rows = prep.read_manifest()
    ff = ForceField(
        "amber14-all.xml",
        "implicit/gbn2.xml",
    )

    results = []
    counts = Counter()

    for task in TASKS:
        for rank in (1, 2, 3):
            try:
                record = check(task, rank, rows, ff)
            except Exception as exc:
                record = {
                    "task_id": task,
                    "peptide_id": rows[task]["peptide_id"].upper(),
                    "candidate": f"candidate_{rank:02d}",
                    "independent_qc_status": "REVIEW",
                    "qc_detail": f"{type(exc).__name__}: {exc}",
                    "xtb_release": "NO",
                }

            results.append(record)
            status = record["independent_qc_status"]
            counts[status] += 1

            print(
                f"QC_{status} "
                f"{record['peptide_id']} "
                f"{record['candidate']} "
                f"{record['qc_detail']}",
                flush=True,
            )

    print("\n=== FULL-MSA RECOVERY INDEPENDENT QC ===")
    print("Checked:", len(results))
    print("PASS:", counts["PASS"])
    print("REVIEW:", counts["REVIEW"])

    if args.write:
        REPORT.parent.mkdir(parents=True, exist_ok=True)
        checksum = REPORT.with_suffix(".sha256")

        need(
            not REPORT.exists() and not checksum.exists(),
            "Report already exists; refusing overwrite",
        )

        fields = list(dict.fromkeys(
            key for row in results for key in row
        ))

        with REPORT.open(
            "x", newline="", encoding="utf-8"
        ) as stream:
            writer = csv.DictWriter(
                stream,
                fieldnames=fields,
                lineterminator="\n",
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

    print("ORIGINAL_STRUCTURES_UNCHANGED")
    print("NO_XTB_EXECUTED")
    print("XTB_RELEASE_NO")

    if counts["REVIEW"] or len(results) != 9:
        raise SystemExit("INDEPENDENT_QC_REVIEW")

    print("ALL_9_INDEPENDENT_QC_V2_PASS")


if __name__ == "__main__":
    main()
