#!/usr/bin/env python3
"""Read-only torsion feasibility screen for 32 prepared Full-MSA cases."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from openmm import unit
from openmm.app import PDBFile

import prepare_full_msa_unmodified_v1 as prep
import qc_full_msa_unmodified_prepared_v1 as qc
from generate_amd_linear_recovery_conformers import (
    moving_side, rotate, angular_distance,
)
from write_full_msa_severe_pilot_conformers_v1 import (
    min_heavy_distance,
)

ROOT = Path(__file__).resolve().parents[4]

PLAN = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_severe_recovery_plan_v1.csv"
)
PLAN_SHA = (
    "0c16316d11379c23669f0fbe4c74e70bba65a32883bd255b9d36f9f0ad44b580"
)

REPORT = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_remaining32_torsion_screen_v1.csv"
)

PILOT_TASKS = {82, 658, 912}
ANGLES = (0, -60, 60, -120, 120, 180)


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def named(residue, name):
    hits = [
        a.index for a in residue.atoms()
        if a.name == name
    ]
    need(len(hits) == 1, f"Invalid atom {name}")
    return hits[0]


def screen(task, row, plan):
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    need(
        plan["peptide_id"].upper() == pid
        and int(plan["task_id"]) == task
        and plan["review_status"] != "NOT_STARTED"
        if False else (
            plan["peptide_id"].upper() == pid
            and int(plan["task_id"]) == task
            and plan["recovery_status"] == "NOT_STARTED"
            and plan["structure_origin"] == "PREPARED"
        ),
        "Plan identity/status mismatch",
    )

    folder = prep.OUT / pid.lower()
    source = folder / "input.pdb"
    xyzpath = folder / "input.xyz"

    need(
        (folder / "_PREP_COMPLETE").is_file(),
        "Incomplete original preparation",
    )

    meta = json.loads((folder / "metadata.json").read_text())
    cif = Path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"

    need(
        meta["peptide_id"] == pid
        and meta["sequence"] == sequence
        and meta["status"] == "PREPARATION_QC_PASS",
        "Preparation metadata mismatch",
    )

    need(
        sha(source) == meta["input_pdb_sha256"]
        == plan["source_sha256"],
        "Original PDB SHA256 mismatch",
    )
    need(
        sha(xyzpath) == meta["input_xyz_sha256"],
        "Original XYZ SHA256 mismatch",
    )
    need(
        sha(cif) == meta["source_cif_sha256"]
        and sha(raw_path) == meta["raw_json_sha256"],
        "Original AF3/DBAASP SHA256 mismatch",
    )

    raw = json.loads(raw_path.read_text())
    expected = prep.disulfide_pairs(
        raw, sequence, int(row["disulfide_bond_count"])
    )

    pdb = PDBFile(str(source))
    top = pdb.topology
    residues = prep.residues(top, sequence)
    atoms = list(top.atoms())
    sulfur = prep.sulfur_atoms(top, sequence)

    need(
        prep.topology_ss_pairs(top, sequence) == expected,
        "Disulfide topology mismatch",
    )

    x0 = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    elements, original_xyz = qc.read_xyz(xyzpath)

    need(
        elements == [a.element.symbol.upper() for a in atoms]
        and x0.shape == original_xyz.shape
        and np.max(np.linalg.norm(
            x0 - original_xyz, axis=1
        )) < 0.003,
        "Original PDB/XYZ inconsistency",
    )

    adjacency = {a.index: set() for a in atoms}
    bonds = list(top.bonds())

    for a, b in bonds:
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    first_n = named(residues[0], "N")
    last_c = named(residues[-1], "C")
    last_o = named(residues[-1], "O")
    last_oxt = named(residues[-1], "OXT")

    need(
        first_n not in adjacency[last_c],
        "Unexpected head-to-tail covalent bond",
    )

    allowed = []

    for descriptor in plan["bridge_axes"].split(";"):
        residue_number, bond_names = descriptor.split(":")
        left, right = bond_names.split("-")

        residue = residues[int(residue_number) - 1]
        a = named(residue, left)
        b = named(residue, right)

        moving = moving_side(adjacency, a, b)

        need(
            last_oxt in moving and first_n not in moving,
            f"Unsafe torsion axis: {descriptor}",
        )

        allowed.append((descriptor, a, b, moving))

    need(
        len(allowed) == int(plan["bridge_axis_count"])
        and len(allowed) >= 1,
        "Safe-axis count mismatch",
    )

    # Sliding windows permit one-, two-, or three-axis
    # searches without rotating disulfide-ring bonds.
    if len(allowed) <= 3:
        windows = [tuple(range(len(allowed)))]
    else:
        windows = [
            tuple(range(i, i + 3))
            for i in range(len(allowed) - 2)
        ]

    bi = np.asarray(
        [a.index for a, b in bonds], dtype=int
    )
    bj = np.asarray(
        [b.index for a, b in bonds], dtype=int
    )

    initial_lengths = np.linalg.norm(
        x0[bi] - x0[bj], axis=1
    )

    ss = [
        (sulfur[a].index, sulfur[b].index)
        for a, b in sorted(expected)
    ]

    heavy = [
        a.index for a in atoms
        if a.element.symbol != "H"
    ]

    reference = qc.cif_backbone(cif)
    stereo = []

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
            name in names
            for name in ("CA", "N", "C", "CB")
        ):
            continue

        need(
            abs(old) > 0.20,
            f"Degenerate AF3 stereocenter: residue {i}",
        )

        stereo.append((
            old,
            tuple(
                names[name]
                for name in ("CA", "N", "C", "CB")
            ),
        ))

    need(stereo, "No stereochemistry reference")

    seen = set()
    passing = []
    rejected = Counter()

    for window in windows:
        for angles in product(ANGLES, repeat=len(window)):
            if not any(angles):
                continue

            full = [0] * len(allowed)

            for axis_index, angle in zip(window, angles):
                full[axis_index] = angle

            key = tuple(full)

            if key in seen:
                continue

            seen.add(key)
            x = x0.copy()

            for (_, a, b, moving), angle in zip(allowed, full):
                if angle:
                    x = rotate(x, a, b, moving, angle)

            nc = float(np.linalg.norm(x[first_n] - x[last_c]))
            no = min(
                float(np.linalg.norm(x[first_n] - x[o]))
                for o in (last_o, last_oxt)
            )

            if nc < 3.0 or no < 2.3:
                rejected["TERMINAL_OVERLAP"] += 1
                continue

            if cKDTree(x).query_pairs(r=0.55):
                rejected["ALL_ATOM_OVERLAP"] += 1
                continue

            bond_error = float(np.max(np.abs(
                np.linalg.norm(x[bi] - x[bj], axis=1)
                - initial_lengths
            )))

            if bond_error > 0.02:
                rejected["BOND_CHANGE"] += 1
                continue

            if any(
                not 1.70 <= np.linalg.norm(x[a] - x[b]) <= 2.50
                for a, b in ss
            ):
                rejected["DISULFIDE_GEOMETRY"] += 1
                continue

            stereo_ok = True

            for old, indices in stereo:
                ca, n, c, cb = [x[j] for j in indices]

                new = float(np.linalg.det(np.stack(
                    (n-ca, c-ca, cb-ca)
                )))

                if abs(new) <= 0.20 or old * new <= 0:
                    stereo_ok = False
                    break

            if not stereo_ok:
                rejected["STEREOCHEMISTRY"] += 1
                continue

            minimum = min_heavy_distance(
                x, heavy, adjacency
            )

            if minimum < 1.60:
                rejected["SEVERE_HEAVY_CLASH"] += 1
                continue

            passing.append({
                "angles": key,
                "nc_A": round(nc, 4),
                "no_A": round(no, 4),
                "min_heavy_A_capped_3": round(minimum, 4),
            })

    passing.sort(key=lambda r: (
        -r["min_heavy_A_capped_3"],
        sum(abs(v) for v in r["angles"]),
        -r["no_A"],
    ))

    selected = []

    for candidate in passing:
        if all(
            angular_distance(
                candidate["angles"], previous["angles"]
            ) >= 120
            for previous in selected
        ):
            selected.append(candidate)

        if len(selected) >= 3:
            break

    return {
        "task_id": task,
        "peptide_id": pid,
        "recovery_category": plan["recovery_category"],
        "disulfide_count": len(expected),
        "safe_axis_count": len(allowed),
        "safe_axes": ";".join(a[0] for a in allowed),
        "tested_combinations": len(seen),
        "preliminary_screen_pass": len(passing),
        "pass_min_heavy_2A": sum(
            r["min_heavy_A_capped_3"] >= 2.0
            for r in passing
        ),
        "selected_count": len(selected),
        "selected_candidates": json.dumps(selected),
        "rejections": json.dumps(dict(rejected), sort_keys=True),
        "source_pdb_sha256": sha(source),
        "recovery_plan_sha256": PLAN_SHA,
        "status": (
            "SCREEN_CANDIDATES_FOUND"
            if selected
            else "NO_CANDIDATES_IN_TESTED_GRID"
        ),
        "xtb_release": "NO",
        "error": "",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    need(sha(PLAN) == PLAN_SHA, "Frozen recovery plan changed")

    rows = prep.read_manifest()

    with PLAN.open(newline="", encoding="utf-8") as stream:
        plan = list(csv.DictReader(stream))

    need(len(plan) == 38, "Recovery plan must contain 38 cases")

    by_task = {int(r["task_id"]): r for r in plan}
    need(len(by_task) == 38, "Duplicate recovery task IDs")

    prepared = {
        i for i, r in by_task.items()
        if r["structure_origin"] == "PREPARED"
    }

    need(
        len(prepared) == 35
        and PILOT_TASKS <= prepared,
        "Unexpected prepared recovery cohort",
    )

    remaining = sorted(prepared - PILOT_TASKS)
    need(len(remaining) == 32, "Expected 32 remaining cases")

    results = []
    counts = Counter()

    for task in remaining:
        pid = rows[task]["peptide_id"].upper()

        try:
            result = screen(task, rows[task], by_task[task])
        except Exception as exc:
            result = {
                "task_id": task,
                "peptide_id": pid,
                "status": "INPUT_REVIEW",
                "xtb_release": "NO",
                "error": f"{type(exc).__name__}: {exc}",
            }

        results.append(result)
        counts[result["status"]] += 1

        print(
            f"TASK={task} ID={pid} "
            f"STATUS={result['status']} "
            f"TESTED={result.get('tested_combinations', 0)} "
            f"PASS={result.get('preliminary_screen_pass', 0)} "
            f"SELECTED={result.get('selected_count', 0)} "
            f"ERROR={result.get('error', '')}",
            flush=True,
        )

    print("\n=== REMAINING 32 FULL-MSA SCREEN ===")
    print("Expected:", 32)
    print("Inspected:", len(results))

    for key, count in sorted(counts.items()):
        print(f"{key}: {count}")

    if args.write:
        checksum = REPORT.with_suffix(".sha256")

        need(
            not REPORT.exists() and not checksum.exists(),
            "Frozen report already exists",
        )

        REPORT.parent.mkdir(parents=True, exist_ok=True)

        fields = list(dict.fromkeys(
            key for item in results for key in item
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

    print("ORIGINAL_FILES_UNCHANGED")
    print("NO_RECOVERY_GEOMETRIES_WRITTEN")
    print("NO_XTB_EXECUTED")
    print("XTB_RELEASE_NO")

    if counts["INPUT_REVIEW"]:
        raise SystemExit("INPUT_REVIEW_PRESENT")

    print("REMAINING32_SCREEN_COMPLETE")


if __name__ == "__main__":
    main()
