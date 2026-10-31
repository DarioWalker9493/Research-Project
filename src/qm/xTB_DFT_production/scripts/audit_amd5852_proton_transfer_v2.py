#!/usr/bin/env python3
"""Independent AMD5852 geometry audit.

Explicitly handles:
1. Observed LYS18 N358-H359 -> LYS14 O287 proton transfer.
2. Pre-existing missing GLY21 N428-H429 topology bond.

The GLY21 bond is repaired IN MEMORY ONLY.
Original QM structures, logs, reports and PDBs remain unchanged.

A pass confirms numerical convergence and geometric QC, not the
thermodynamic correctness of the transferred protonation state.
"""

import json
import re
import sys
from pathlib import Path

import numpy as np
from openmm import unit

from audit_amd28_restart_topology_v2 import (
    read_xyz, sha, check_candidate
)
from prepare_amd_linear_recovery_inputs import (
    validate as amd_validate
)
from run_amd_proton_retention_v1 import (
    CASES, get_context
)

ROOT = Path("/data/users/dwalker/Research-Project")
PID = "dbaasps_5852"

RUN = ROOT / (
    "data/qm/msa_free/xtb_recovery/"
    "amd2_final_fire_recovery_v1/"
    "dbaasps_5852/job_20695177"
)

STEP = RUN / "unconstrained_fire"

OUTPUT = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "amd5852_proton_transfer_audit_v2.json"
)

SOURCE_SHA = (
    "8ac83a2f184bc160c15bed6fbdc9dd97"
    "ca6677cc83cf75bb96a85de33d4e4ef5"
)

FINAL_SHA = (
    "36e414209f202cb18262a34581a684"
    "f96ad2a6961c71bc45e42b52154270a381"
)

# Zero-based atom indices.
DONOR_N = 357     # LYS18 N358
TRANSFER_H = 358  # LYS18 H359
ACCEPTOR_O = 286  # LYS14 O287
ACCEPTOR_C = 285  # LYS14 C286

GLY_N = 427       # GLY21 N428
GLY_H = 428       # GLY21 H429

issues = []


def require(label, condition, details=""):
    status = "PASS" if condition else "FAIL"
    print(f"{label}: {status} {details}", flush=True)
    if not condition:
        issues.append(label)


def distance(x, i, j):
    return float(np.linalg.norm(x[i] - x[j]))


def arg(command, flag):
    return command[command.index(flag) + 1]


def chiral_volume(x, n, ca, c, cb):
    return float(np.dot(
        np.cross(x[n] - x[ca], x[c] - x[ca]),
        x[cb] - x[ca]
    ))


def main():
    meta, top, elements, original, _, _ = (
        get_context(CASES[1])
    )

    atoms = list(top.atoms())

    assert len(atoms) == 437
    assert int(meta["charge"]) == 13
    assert int(meta["multiplicity"]) == 1

    # Confirm chemical identity before applying exceptions.
    expected = (
        (DONOR_N, "LYS", 18, "N"),
        (TRANSFER_H, "LYS", 18, "H"),
        (ACCEPTOR_O, "LYS", 14, "O"),
        (ACCEPTOR_C, "LYS", 14, "C"),
        (GLY_N, "GLY", 21, "N"),
        (GLY_H, "GLY", 21, "H"),
    )

    for index, residue, number, name in expected:
        atom = atoms[index]
        assert atom.residue.name == residue
        assert atom.residue.index + 1 == number
        assert atom.name == name

    print("\n=== PROVENANCE ===")

    report = json.loads(
        (RUN / "result.json").read_text()
    )
    stage = report["stages"]["unconstrained_fire"]

    require(
        "PEPTIDE_ID",
        report["peptide_id"] == PID
    )

    input_xyz = STEP / "input.xyz"
    final_xyz = STEP / "xtbopt.xyz"

    require(
        "INPUT_HASH",
        sha(input_xyz) == SOURCE_SHA
        and stage["input_sha256"] == SOURCE_SHA
    )

    require(
        "OUTPUT_HASH",
        sha(final_xyz) == FINAL_SHA
        and stage["xyz_sha256"] == FINAL_SHA
    )

    e0, x0 = read_xyz(input_xyz)
    e1, x1 = read_xyz(final_xyz)

    require(
        "ATOM_ORDER",
        e0 == e1 == elements
        and x0.shape == x1.shape == (437, 3)
    )

    print("\n=== NUMERICAL CONVERGENCE ===")

    command = json.loads(
        (STEP / "command.json").read_text()
    )
    control = (STEP / "xcontrol").read_text()

    require(
        "GFN2_ALPB_WATER",
        arg(command, "--gfn") == "2"
        and arg(command, "--alpb").lower() == "water"
    )

    require(
        "CHARGE_AND_SPIN",
        arg(command, "--chrg") == "13"
        and arg(command, "--uhf") == "0"
    )

    require(
        "FIRE_ELECTRONIC_300K",
        arg(command, "--etemp") == "300"
        and re.search(
            r"engine\s*=\s*inertial",
            control, re.I
        ) is not None
    )

    require(
        "UNCONSTRAINED",
        "$constrain" not in control.lower()
        and "--norestart" in command
    )

    log = (
        (STEP / "xtb.out").read_text(errors="replace")
        + "\n"
        + (STEP / "xtb.err").read_text(errors="replace")
    )

    normal = re.search(
        r"^\s*normal termination of xtb\s*$",
        log, re.I | re.M
    ) is not None

    converged = re.search(
        r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
        log, re.I
    ) is not None

    failed = re.search(
        r"abnormal termination of xtb|"
        r"geometry optimization did not converge|"
        r"self consistent charge iterator did not converge|"
        r"scf (?:is )?not converged",
        log, re.I
    ) is not None

    require(
        "GFN2_CONVERGED",
        normal and converged and not failed
        and stage["return_code"] == 0
        and stage["geometry_converged"] is True
        and stage["timed_out"] is False
    )

    print("\n=== GLY21 TOPOLOGY INVESTIGATION ===")

    adjacency = {
        a.index: set() for a in atoms
    }

    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    orphan_h = [
        a.index for a in atoms
        if a.element.symbol == "H"
        and not any(
            atoms[j].element.symbol != "H"
            for j in adjacency[a.index]
        )
    ]

    require(
        "SOLE_ORPHAN_IS_H429",
        orphan_h == [GLY_H],
        f"orphan_atoms_1based={[i+1 for i in orphan_h]}"
    )

    require(
        "GLY21_NH_INITIAL_GEOMETRY",
        0.90 <= distance(original, GLY_N, GLY_H) <= 1.35
        and 0.90 <= distance(x0, GLY_N, GLY_H) <= 1.15
    )

    require(
        "GLY21_NH_FINAL_GEOMETRY",
        0.90 <= distance(x1, GLY_N, GLY_H) <= 1.15
    )

    # Add missing GLY21 N-H bond to the temporary,
    # in-memory OpenMM topology only.
    # No source file is edited.
    if orphan_h == [GLY_H]:
        top.addBond(atoms[GLY_N], atoms[GLY_H])
        adjacency[GLY_N].add(GLY_H)
        adjacency[GLY_H].add(GLY_N)

    require(
        "IN_MEMORY_TOPOLOGY_REPAIRED",
        adjacency[GLY_H] == {GLY_N}
    )

    print("\n=== PROTON TRANSFER ===")

    nh0 = distance(x0, DONOR_N, TRANSFER_H)
    nh1 = distance(x1, DONOR_N, TRANSFER_H)
    oh0 = distance(x0, ACCEPTOR_O, TRANSFER_H)
    oh1 = distance(x1, ACCEPTOR_O, TRANSFER_H)

    no1 = distance(x1, DONOR_N, ACCEPTOR_O)
    co0 = distance(x0, ACCEPTOR_C, ACCEPTOR_O)
    co1 = distance(x1, ACCEPTOR_C, ACCEPTOR_O)

    print(f"LYS18 N-H: {nh0:.4f} -> {nh1:.4f} Å")
    print(f"LYS14 O-H: {oh0:.4f} -> {oh1:.4f} Å")
    print(f"N...O: {no1:.4f} Å")
    print(f"C-O: {co0:.4f} -> {co1:.4f} Å")

    require(
        "IDENTIFIED_PROTON_TRANSFER",
        0.90 <= nh0 <= 1.15
        and 1.40 <= nh1 <= 2.40
        and oh0 > 1.30
        and 0.85 <= oh1 <= 1.20
    )

    print("\n=== STARTING STRUCTURE QC ===")

    try:
        check_candidate(
            top, elements, original,
            x0, len(meta["sequence"])
        )
        require("STARTING_TOPOLOGY", True)
    except Exception as exc:
        require("STARTING_TOPOLOGY", False, str(exc))

    print("\n=== ALL OTHER ORIGINAL BONDS ===")

    broken = []
    changed = []
    checked = 0

    for a, b in top.bonds():
        i, j = a.index, b.index

        # The only permitted original bond disruption.
        if {i, j} == {DONOR_N, TRANSFER_H}:
            continue

        checked += 1

        d0 = distance(original, i, j)
        d1 = distance(x1, i, j)

        if "H" in (a.element.symbol, b.element.symbol):
            low, high = 0.68, 1.35
        else:
            low, high = 0.92, 1.95

        if not low <= d1 <= high:
            broken.append(
                (i+1, j+1, round(d1, 5))
            )

        if abs(d1-d0) > 0.45:
            changed.append(
                (i+1, j+1, round(d0, 5), round(d1, 5))
            )

    require(
        "ALL_OTHER_BONDS_INTACT",
        not broken,
        f"checked={checked}, outliers={broken[:8]}"
    )

    require(
        "ALL_OTHER_BOND_CHANGES",
        not changed,
        f"outliers={changed[:8]}"
    )

    print("\n=== OTHER HYDROGENS ===")

    heavy = [
        a.index for a in atoms
        if a.element.symbol != "H"
    ]

    suspect_h = []

    for atom in atoms:
        h = atom.index

        if atom.element.symbol != "H" or h == TRANSFER_H:
            continue

        parents = [
            j for j in adjacency[h]
            if atoms[j].element.symbol != "H"
        ]

        if len(parents) != 1:
            suspect_h.append(
                (h+1, "parent_count", len(parents))
            )
            continue

        parent = parents[0]
        own_dist = distance(x1, h, parent)

        alternatives = sorted(
            (
                distance(x1, h, i), i
            )
            for i in heavy if i != parent
        )

        nearest_dist, nearest = alternatives[0]

        if (
            nearest_dist < 1.15
            and nearest_dist < own_dist-0.10
        ):
            suspect_h.append((
                h+1,
                nearest+1,
                round(nearest_dist, 5)
            ))

    require(
        "NO_OTHER_PROTON_TRANSFER_FLAGS",
        not suspect_h,
        f"flags={suspect_h[:8]}"
    )

    print("\n=== TERMINAL AMIDATION ===")

    try:
        terminal_metrics = amd_validate(
            top,
            unit.Quantity(x1, unit.angstrom),
            elements,
            len(meta["sequence"])
        )
        require("TERMINAL_AMIDATION", True)
        print("METRICS:", terminal_metrics)
    except Exception as exc:
        terminal_metrics = None
        require("TERMINAL_AMIDATION", False, str(exc))

    print("\n=== STERIC QC ===")

    delta = x1[:, None, :] - x1[None, :, :]
    distances = np.linalg.norm(delta, axis=2)
    np.fill_diagonal(distances, np.inf)

    min_all = float(distances.min())

    require(
        "NO_SEVERE_ATOM_OVERLAP",
        min_all >= 0.55,
        f"minimum={min_all:.4f} Å"
    )

    clashes = []

    for k, i in enumerate(heavy):
        excluded = {i} | adjacency[i]

        for neighbour in adjacency[i]:
            excluded.update(adjacency[neighbour])

        for j in heavy[k+1:]:
            if j in excluded:
                continue

            d = float(distances[i, j])

            if d < 1.35:
                clashes.append(
                    (i+1, j+1, round(d, 5))
                )

    require(
        "NO_NONLOCAL_HEAVY_CLASHES",
        not clashes,
        f"flags={clashes[:8]}"
    )

    print("\n=== CHIRALITY ===")

    inversions = []
    screened = 0

    for residue in top.residues():
        names = {
            a.name: a.index
            for a in residue.atoms()
        }

        if not all(
            name in names
            for name in ("N", "CA", "C", "CB")
        ):
            continue

        indices = [
            names[name]
            for name in ("N", "CA", "C", "CB")
        ]

        v0 = chiral_volume(original, *indices)
        v1 = chiral_volume(x1, *indices)

        screened += 1

        if (
            abs(v0) < 0.50
            or abs(v1) < 0.50
            or v0 * v1 <= 0
        ):
            inversions.append(
                (residue.index+1, residue.name)
            )

    require(
        "NO_CA_CHIRALITY_INVERSIONS",
        screened == 19 and not inversions,
        f"screened={screened}, flags={inversions}"
    )

    print("\n=== FINAL CLASSIFICATION ===")

    if issues:
        print("AMD5852_PROTON_TRANSFER_QC_REVIEW")
        print("FAILED_CHECKS:", issues)
        return 1

    audit = {
        "peptide_id": PID,
        "job_id": "20695177",
        "classification": (
            "CONVERGED_PROTON_TRANSFER_"
            "GEOMETRY_QC_PASS"
        ),
        "method": "GFN2-xTB ALPB(water) FIRE",
        "charge": 13,
        "multiplicity": 1,
        "atoms": 437,
        "numerical_convergence": True,
        "final_unconstrained": True,
        "original_topology_unchanged": False,
        "accepted_as_original_protonation": False,
        "original_chemistry_qc": "REVIEW",
        "source_sha256": SOURCE_SHA,
        "final_sha256": FINAL_SHA,
        "final_xyz": str(final_xyz),
        "proton_transfer": {
            "donor": "LYS18 N358",
            "hydrogen": "H359",
            "acceptor": "LYS14 O287",
            "initial_NH_A": nh0,
            "final_NH_A": nh1,
            "initial_OH_A": oh0,
            "final_OH_A": oh1,
            "final_NO_A": no1,
            "initial_CO_A": co0,
            "final_CO_A": co1,
        },
        "topology_mapping_exception": {
            "atom": "GLY21 H429",
            "parent": "GLY21 N428",
            "reason": "Missing bond in original topology",
            "corrected_in_memory_only": True,
            "initial_NH_A": distance(x0, GLY_N, GLY_H),
            "final_NH_A": distance(x1, GLY_N, GLY_H),
        },
        "other_bonds_checked": checked,
        "other_bond_outliers": broken,
        "other_hydrogen_flags": suspect_h,
        "heavy_clashes": clashes,
        "ca_chirality_centers": screened,
        "terminal_amidation": terminal_metrics,
        "limitations": (
            "Geometric QC only. The altered protonation "
            "state has not been independently validated "
            "by higher-level electronic-structure methods. "
            "Original-topology atomistic GNNs must not "
            "silently use this changed bonding pattern."
        ),
    }

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    content = json.dumps(
        audit, indent=2, sort_keys=True
    ) + "\n"

    if OUTPUT.exists():
        if OUTPUT.read_text() != content:
            raise FileExistsError(
                "Different audit already exists"
            )
        print("EXISTING_IDENTICAL_AUDIT:", OUTPUT)
    else:
        with OUTPUT.open("x") as f:
            f.write(content)
        print("AUDIT_WRITTEN:", OUTPUT)

    print("FINAL_SHA256:", FINAL_SHA)
    print("AMD5852_PROTON_TRANSFER_GEOMETRY_QC_PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
