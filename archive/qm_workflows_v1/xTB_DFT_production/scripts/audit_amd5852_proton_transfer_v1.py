#!/usr/bin/env python3
"""Independent QC of AMD5852 with one explicit proton-transfer exception.

Preserves original calculations and audit reports.
Allows N358-H359 -> O287-H359, but no other bond disruption.
Does not establish thermodynamic protonation-state validity.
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
    "amd5852_proton_transfer_audit_v1.json"
)

SOURCE_SHA = (
    "8ac83a2f184bc160c15bed6fbdc9dd97ca6677cc83cf75bb96a85de33d4e4ef5"
)
FINAL_SHA = (
    "36e414209f202cb18262a34581a684f96ad2a6961c71bc45e42b52154270a381"
)

# Zero-based indices. Original xTB numbering is one-based.
N, H, O, C = 357, 358, 286, 285
DONOR = frozenset((N, H))

issues = []


def require(label, condition, detail=""):
    status = "PASS" if condition else "FAIL"
    print(f"{label}: {status} {detail}", flush=True)
    if not condition:
        issues.append(label)


def dist(x, i, j):
    return float(np.linalg.norm(x[i] - x[j]))


def arg(cmd, flag):
    return cmd[cmd.index(flag) + 1]


def signed_volume(x, ni, cai, ci, cbi):
    a = x[ni] - x[cai]
    b = x[ci] - x[cai]
    c = x[cbi] - x[cai]
    return float(np.dot(np.cross(a, b), c))


def main():
    meta, top, elements, original, _, _ = (
        get_context(CASES[1])
    )
    atoms = list(top.atoms())

    assert int(meta["charge"]) == 13
    assert int(meta["multiplicity"]) == 1
    assert len(elements) == 437

    assert atoms[N].name == "N"
    assert atoms[N].residue.name == "LYS"
    assert atoms[N].residue.index == 17

    assert atoms[H].name == "H"
    assert atoms[H].residue.index == 17

    assert atoms[O].name == "O"
    assert atoms[O].residue.name == "LYS"
    assert atoms[O].residue.index == 13

    assert atoms[C].name == "C"
    assert atoms[C].residue.index == 13

    edges = {
        frozenset((a.index, b.index))
        for a, b in top.bonds()
    }

    assert DONOR in edges
    assert frozenset((C, O)) in edges
    assert frozenset((O, H)) not in edges

    report = json.loads(
        (RUN / "result.json").read_text()
    )

    stage = report["stages"]["unconstrained_fire"]

    require(
        "CORRECT_PEPTIDE",
        report["peptide_id"] == PID
    )
    require(
        "EXPECTED_ORIGINAL_REVIEW",
        report["status"] == "NOT_FINAL_QM_RESULT"
        and stage["chemistry_qc"] == "REVIEW"
    )

    input_path = STEP / "input.xyz"
    xyz_path = STEP / "xtbopt.xyz"

    require(
        "SOURCE_SHA256",
        sha(input_path) == SOURCE_SHA
        and stage["input_sha256"] == SOURCE_SHA
    )

    require(
        "FINAL_SHA256",
        sha(xyz_path) == FINAL_SHA
        and stage["xyz_sha256"] == FINAL_SHA
    )

    s0, x0 = read_xyz(input_path)
    s1, x1 = read_xyz(xyz_path)

    assert s0 == elements
    assert s1 == elements
    assert x0.shape == x1.shape == (437, 3)

    print("\n=== INDEPENDENT NUMERICAL QC ===")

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
        "CHARGE_SPIN",
        arg(command, "--chrg") == "13"
        and arg(command, "--uhf") == "0"
    )
    require(
        "FIRE_300K",
        arg(command, "--etemp") == "300"
        and re.search(
            r"engine\s*=\s*inertial",
            control, re.I
        ) is not None
    )
    require(
        "UNCONSTRAINED_LOOSE_OPT",
        "$constrain" not in control.lower()
        and arg(command, "--opt") == "loose"
        and "--norestart" in command
    )

    log = (
        (STEP / "xtb.out").read_text(errors="replace")
        + "\n"
        + (STEP / "xtb.err").read_text(errors="replace")
    )

    converged = bool(re.search(
        r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
        log, re.I
    ))
    normal = bool(re.search(
        r"normal termination of xtb",
        log, re.I
    ))
    bad = bool(re.search(
        r"abnormal termination of xtb|"
        r"self consistent charge iterator did not converge|"
        r"scf (?:is )?not converged|"
        r"geometry optimization did not converge",
        log, re.I
    ))

    require(
        "NUMERICAL_CONVERGENCE",
        converged and normal and not bad
        and stage["return_code"] == 0
        and stage["geometry_converged"] is True
        and stage["timed_out"] is False
    )

    print("\n=== ORIGINAL STARTING CHEMISTRY ===")

    try:
        check_candidate(
            top, elements, original,
            x0, len(meta["sequence"])
        )
        require("SOURCE_TOPOLOGY_QC", True)
    except Exception as exc:
        require("SOURCE_TOPOLOGY_QC", False, str(exc))

    print("\n=== PROTON TRANSFER ===")

    nh0 = dist(x0, N, H)
    nh1 = dist(x1, N, H)
    oh0 = dist(x0, O, H)
    oh1 = dist(x1, O, H)
    no1 = dist(x1, N, O)
    co0 = dist(x0, C, O)
    co1 = dist(x1, C, O)

    print(f"N358-H359: {nh0:.4f} -> {nh1:.4f} Å")
    print(f"O287-H359: {oh0:.4f} -> {oh1:.4f} Å")
    print(f"N358-O287: {no1:.4f} Å")
    print(f"C286-O287: {co0:.4f} -> {co1:.4f} Å")

    require(
        "EXPECTED_PROTON_TRANSFER",
        1.40 <= nh1 <= 2.40
        and 0.85 <= oh1 <= 1.20
        and 0.90 <= nh0 <= 1.15
        and oh0 > 1.30
    )

    heavy = [
        a.index for a in atoms
        if a.element.symbol != "H"
    ]

    closest = min(
        heavy,
        key=lambda i: dist(x1, i, H)
    )

    require(
        "EXPECTED_ACCEPTOR_IS_CLOSEST",
        closest == O
    )

    print("\n=== ALL OTHER COVALENT BONDS ===")

    broken = []
    excessive_change = []
    other_bonds = 0

    for a, b in top.bonds():
        i, j = a.index, b.index

        # The ONE intentional broken starting-topology bond.
        if frozenset((i, j)) == DONOR:
            continue

        other_bonds += 1
        d0 = dist(original, i, j)
        d1 = dist(x1, i, j)

        if "H" in (
            a.element.symbol, b.element.symbol
        ):
            low, high = 0.68, 1.35
        else:
            low, high = 0.92, 1.95

        if not low <= d1 <= high:
            broken.append((i+1, j+1, d1))

        if abs(d1 - d0) > 0.45:
            excessive_change.append(
                (i+1, j+1, d0, d1)
            )

    require(
        "ALL_OTHER_BOND_LENGTHS",
        not broken,
        f"checked={other_bonds} outliers={broken[:8]}"
    )
    require(
        "ALL_OTHER_BOND_CHANGES",
        not excessive_change,
        f"outliers={excessive_change[:8]}"
    )

    print("\n=== TERMINAL AMIDATION QC ===")

    try:
        terminal = amd_validate(
            top,
            unit.Quantity(x1, unit.angstrom),
            elements,
            len(meta["sequence"])
        )
        require("TERMINAL_AMIDATION", True)
        print("TERMINAL_METRICS:", terminal)
    except Exception as exc:
        terminal = None
        require(
            "TERMINAL_AMIDATION", False, str(exc)
        )

    print("\n=== STERIC QC ===")

    # Global all-atom overlap check.
    delta = x1[:, None, :] - x1[None, :, :]
    distance_matrix = np.linalg.norm(delta, axis=2)

    np.fill_diagonal(distance_matrix, np.inf)
    min_all = float(distance_matrix.min())

    require(
        "NO_SEVERE_ALL_ATOM_OVERLAP",
        min_all >= 0.55,
        f"minimum={min_all:.4f} Å"
    )

    # Exclude heavy pairs separated by <=2 covalent bonds.
    adjacency = {
        a.index: set() for a in atoms
    }

    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    nonlocal_clashes = []

    for k, i in enumerate(heavy):
        excluded = {i} | adjacency[i]

        for neighbour in adjacency[i]:
            excluded.update(adjacency[neighbour])

        for j in heavy[k+1:]:
            if j in excluded:
                continue

            d = float(distance_matrix[i, j])

            if d < 1.35:
                nonlocal_clashes.append(
                    (i+1, j+1, round(d, 4))
                )

    require(
        "NO_NONLOCAL_HEAVY_ATOM_CLASHES",
        not nonlocal_clashes,
        f"outliers={nonlocal_clashes[:8]}"
    )

    print("\n=== OTHER HYDROGEN ATTACHMENTS ===")

    ambiguous_h = []

    for atom in atoms:
        if atom.element.symbol != "H":
            continue

        h = atom.index
        if h == H:
            continue

        parents = [
            i for i in adjacency[h]
            if atoms[i].element.symbol != "H"
        ]

        if len(parents) != 1:
            ambiguous_h.append(
                (h+1, "unexpected parent count")
            )
            continue

        parent = parents[0]
        own_distance = dist(x1, h, parent)

        alternatives = [
            (dist(x1, h, i), i)
            for i in heavy if i != parent
        ]

        nearest_distance, nearest = min(alternatives)

        if (
            nearest_distance < 1.15
            and nearest_distance < own_distance - 0.10
        ):
            ambiguous_h.append(
                (h+1, nearest+1, round(nearest_distance, 4))
            )

    require(
        "NO_OTHER_CLEAR_PROTON_TRANSFERS",
        not ambiguous_h,
        f"flags={ambiguous_h[:8]}"
    )

    print("\n=== CA CHIRALITY SCREEN ===")

    chirality_issues = []
    screened = 0

    for residue in top.residues():
        amap = {
            atom.name: atom.index
            for atom in residue.atoms()
        }

        if not all(
            name in amap
            for name in ("N", "CA", "C", "CB")
        ):
            continue

        idx = [
            amap[name]
            for name in ("N", "CA", "C", "CB")
        ]

        v0 = signed_volume(original, *idx)
        v1 = signed_volume(x1, *idx)
        screened += 1

        if (
            abs(v0) < 0.50
            or abs(v1) < 0.50
            or v0 * v1 <= 0
        ):
            chirality_issues.append(
                (residue.index+1, residue.name, v0, v1)
            )

    require(
        "NO_CA_CHIRALITY_INVERSION",
        screened > 0 and not chirality_issues,
        f"checked={screened} flags={chirality_issues[:8]}"
    )

    print("\n=== FINAL CLASSIFICATION ===")

    if issues:
        print("PROTON_TRANSFER_QC_REVIEW")
        print("FAILED_CHECKS:", issues)
        return 1

    audit = {
        "peptide_id": PID,
        "classification": (
            "GFN2_CONVERGED_PROTON_TRANSFER_"
            "OTHER_GEOMETRY_QC_PASS"
        ),
        "job_id": "20695177",
        "method": "GFN2-xTB ALPB(water) FIRE",
        "charge": 13,
        "atom_count": 437,
        "source_xyz": str(input_path),
        "source_sha256": SOURCE_SHA,
        "final_xyz": str(xyz_path),
        "final_sha256": FINAL_SHA,
        "converged": True,
        "unconstrained": True,
        "original_chemistry_qc": "REVIEW",
        "proton_transfer": {
            "donor": "LYS18 backbone N358",
            "acceptor": "LYS14 carbonyl O287",
            "hydrogen": 359,
            "initial_NH_A": nh0,
            "final_NH_A": nh1,
            "initial_OH_A": oh0,
            "final_OH_A": oh1,
            "final_NO_A": no1,
            "initial_CO_A": co0,
            "final_CO_A": co1
        },
        "other_original_bonds_checked": other_bonds,
        "other_bond_outliers": broken,
        "other_bond_change_outliers": excessive_change,
        "ca_centers_screened": screened,
        "ca_chirality_flags": chirality_issues,
        "nonlocal_heavy_clashes": nonlocal_clashes,
        "other_proton_transfer_flags": ambiguous_h,
        "terminal_amidation_qc": terminal,
        "minimum_all_atom_distance_A": min_all,
        "limitations": (
            "Altered protonation/bonding pattern. "
            "Geometric QC does not establish thermodynamic "
            "or experimental stability, correct formal bond "
            "orders, or validity for the original-topology GNN."
        )
    }

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    content = json.dumps(
        audit, indent=2, sort_keys=True
    ) + "\n"

    if OUTPUT.exists():
        if OUTPUT.read_text() != content:
            raise FileExistsError(
                "Existing audit differs; refusing overwrite"
            )
        print("EXISTING_IDENTICAL_AUDIT:", OUTPUT)
    else:
        with OUTPUT.open("x") as f:
            f.write(content)
        print("NEW_AUDIT:", OUTPUT)

    print("FINAL_XYZ:", xyz_path)
    print("FINAL_SHA256:", FINAL_SHA)
    print(
        "AMD5852_PROTON_TRANSFER_OTHER_QC_PASS"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
