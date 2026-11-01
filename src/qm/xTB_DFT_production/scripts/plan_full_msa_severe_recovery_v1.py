#!/usr/bin/env python3
"""Plan disulfide-aware recovery for 38 severe Full-MSA cases.

Read-only structural analysis.
Does not rotate atoms, modify structures or execute xTB.
"""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile, PDBxFile

import prepare_full_msa_unmodified_v1 as prep
from audit_full_msa_unmodified_clashes_v1 import inspect


ROOT = Path(__file__).resolve().parents[4]

PROVENANCE = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_unmodified_clash_provenance_v1.csv"
)

PROVENANCE_SHA = (
    "1cfc4fe629e12a30edc8630ba5872acb5bbfe38f"
    "96e55d5087e12e77d7d6d2c8"
)

OUT = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_severe_recovery_plan_v1.csv"
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def component(adjacency, start, blocked):
    """Connected component after removing one specified bond."""

    a, b = blocked
    seen = {start}
    pending = [start]

    while pending:
        current = pending.pop()

        for neighbour in adjacency[current]:
            if (
                (current == a and neighbour == b)
                or (current == b and neighbour == a)
            ):
                continue

            if neighbour not in seen:
                seen.add(neighbour)
                pending.append(neighbour)

    return seen


def named(residue, name):
    hits = [
        a for a in residue.atoms()
        if a.name == name
    ]
    require(
        len(hits) == 1,
        f"Missing or duplicate {name}",
    )
    return hits[0]


def evaluate(task_id, row, previous):
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    require(
        int(previous["task_id"]) == task_id
        and previous["peptide_id"].upper() == pid,
        f"Provenance mismatch: {pid}",
    )

    require(
        previous["review_status"] == "STRUCTURE_REVIEW",
        f"Not a severe-review peptide: {pid}",
    )

    raw_path = prep.RAW / f"{pid}.json"
    raw = json.loads(raw_path.read_text())

    pairs = prep.disulfide_pairs(
        raw,
        sequence,
        int(row["disulfide_bond_count"]),
    )

    folder = prep.OUT / pid.lower()

    if (folder / "_PREP_COMPLETE").is_file():
        structure = folder / "input.pdb"
        model = PDBFile(str(structure))
        origin = "PREPARED"
    else:
        structure = Path(row["canonical_ibu_cif"])
        model = PDBxFile(str(structure))
        origin = "AF3_SOURCE"

    top = model.topology
    residues = prep.residues(top, sequence)
    atoms = list(top.atoms())

    xyz = np.asarray(
        model.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    require(
        xyz.shape == (len(atoms), 3),
        f"Invalid coordinate shape: {pid}",
    )
    require(
        np.isfinite(xyz).all(),
        f"Nonfinite coordinates: {pid}",
    )

    sulfur = prep.sulfur_atoms(top, sequence)

    observed_ss = prep.topology_ss_pairs(top, sequence)

    require(
        observed_ss <= pairs,
        f"Unexpected S-S topology: {pid}",
    )

    ss_distances = []

    adjacency = {
        atom.index: set()
        for atom in atoms
    }

    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    # Add chemically annotated S-S connectivity to
    # the analysis graph, even if an AF3 CIF parser
    # did not explicitly expose the bond.
    # This does NOT modify the OpenMM topology.
    for a, b in sorted(pairs):
        ia = sulfur[a].index
        ib = sulfur[b].index

        d = float(np.linalg.norm(xyz[ia] - xyz[ib]))

        require(
            1.7 <= d <= 2.5,
            f"{pid}: invalid S-S {a}-{b}, {d:.3f} A",
        )

        ss_distances.append(d)

        adjacency[ia].add(ib)
        adjacency[ib].add(ia)

    first_n = named(residues[0], "N").index
    last_c = named(residues[-1], "C").index
    last_oxt = named(residues[-1], "OXT").index

    def distance(a, b):
        return float(np.linalg.norm(xyz[a] - xyz[b]))

    n_c = distance(first_n, last_c)
    n_oxt = distance(first_n, last_oxt)
    c_oxt = distance(last_c, last_oxt)

    if n_c < 1.8:
        category = "HEAD_TAIL_NC_OVERLAP"
    elif n_oxt < 1.8:
        category = "HEAD_TAIL_OXT_OVERLAP"
    else:
        category = "OTHER_SEVERE_CLASH"

    # Inspect the last five residues for rotatable
    # N-CA and CA-C single bonds.
    # C-N peptide bonds and S-S bonds are not rotated.
    # A candidate is allowed only if cutting its bond
    # separates the molecular graph.
    # Therefore no disulfide cycle is broken.
    axes = []
    ring_blocked = []

    start = max(0, len(residues) - 5)

    for ri in range(start, len(residues)):
        residue = residues[ri]

        for left, right in (
            ("N", "CA"),
            ("CA", "C"),
        ):
            a = named(residue, left)
            b = named(residue, right)

            require(
                b.index in adjacency[a.index],
                f"Backbone bond absent: {pid} "
                f"{ri+1} {left}-{right}",
            )

            moving = component(
                adjacency,
                b.index,
                (a.index, b.index),
            )

            descriptor = (
                f"{ri+1}:{left}-{right}"
            )

            if a.index in moving:
                ring_blocked.append(descriptor)
                continue

            # Only count rotations capable of
            # moving the C-terminal branch.
            if last_oxt in moving:
                axes.append(descriptor)

    base = inspect(task_id, row)

    require(
        base["severe_below_1_6A"] > 0,
        f"Severe clash no longer reproducible: {pid}",
    )

    require(
        base["origin"] == origin,
        f"Origin mismatch: {pid}",
    )

    return {
        "task_id": task_id,
        "peptide_id": pid,
        "recovery_category": category,
        "structure_origin": origin,
        "sequence_length": len(sequence),
        "disulfide_count": len(pairs),
        "disulfide_pairs_1based": json.dumps(
            sorted(pairs)
        ),
        "ss_min_A": round(min(ss_distances), 4),
        "ss_max_A": round(max(ss_distances), 4),
        "n_c_A": round(n_c, 4),
        "n_oxt_A": round(n_oxt, 4),
        "c_oxt_A": round(c_oxt, 4),
        "severe_contact_count": base[
            "severe_below_1_6A"
        ],
        "minimum_nonbonded_A": base[
            "min_nonbonded"
        ],
        "worst_contact": str(base["worst_pair"]),
        "bridge_axis_count": len(axes),
        "bridge_axes": ";".join(axes),
        "ring_blocked_axes": ";".join(ring_blocked),
        "recovery_route": (
            "TORSION_PILOT_CANDIDATE"
            if axes
            else "CONSTRAINED_REMODELLING_REVIEW"
        ),
        "recovery_status": "NOT_STARTED",
        "independent_chemistry_qc": "PENDING",
        "xtb_release": "NO",
        "source_sha256": sha(structure),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--write",
        action="store_true",
    )
    args = parser.parse_args()

    require(
        sha(PROVENANCE) == PROVENANCE_SHA,
        "Frozen provenance SHA256 mismatch",
    )

    original = prep.read_manifest()

    with PROVENANCE.open(
        newline="", encoding="utf-8"
    ) as stream:
        review = list(csv.DictReader(stream))

    require(
        len(original) == len(review) == 1022,
        "Manifest size mismatch",
    )

    results = []
    errors = []

    for i, (row, previous) in enumerate(
        zip(original, review)
    ):
        require(
            int(previous["task_id"]) == i
            and previous["peptide_id"].upper()
            == row["peptide_id"].upper(),
            f"Global manifest mismatch at task {i}",
        )

        if previous["review_status"] != "STRUCTURE_REVIEW":
            continue

        try:
            result = evaluate(i, row, previous)
            results.append(result)
        except Exception as exc:
            errors.append((
                i,
                row["peptide_id"],
                f"{type(exc).__name__}: {exc}",
            ))

    print("=== FULL-MSA SEVERE RECOVERY PLAN ===")
    print("Expected: 38")
    print("Evaluated:", len(results))
    print("Errors:", len(errors))

    print("\nRECOVERY CATEGORIES")
    for category, count in sorted(
        Counter(
            r["recovery_category"]
            for r in results
        ).items()
    ):
        print(f"{category}: {count}")

    print("\nRECOVERY ROUTES")
    for category, count in sorted(
        Counter(
            r["recovery_route"]
            for r in results
        ).items()
    ):
        print(f"{category}: {count}")

    print("\nDISULFIDE COUNTS")
    for count, n in sorted(
        Counter(
            r["disulfide_count"]
            for r in results
        ).items()
    ):
        print(f"{count} S-S bonds: {n}")

    print("\nALL 38 CASES")
    for r in results:
        print(
            f"task={r['task_id']:4d} "
            f"id={r['peptide_id']:18s} "
            f"{r['recovery_category']:23s} "
            f"SS={r['disulfide_count']} "
            f"bridge_axes={r['bridge_axis_count']} "
            f"source={r['structure_origin']}"
        )

    print("\nERRORS")
    for item in errors:
        print(*item)

    if len(results) != 38 or errors:
        raise SystemExit(
            "RECOVERY_PLAN_INCOMPLETE"
        )

    if args.write:
        OUT.parent.mkdir(
            parents=True, exist_ok=True
        )

        checksum = OUT.with_suffix(".sha256")

        require(
            not OUT.exists()
            and not checksum.exists(),
            "Recovery plan already exists",
        )

        with OUT.open(
            "x", newline="", encoding="utf-8"
        ) as stream:
            writer = csv.DictWriter(
                stream,
                fieldnames=list(results[0]),
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(results)

        with checksum.open(
            "x", encoding="utf-8"
        ) as stream:
            stream.write(
                f"{sha(OUT)}  {OUT.name}\n"
            )

        print("\nREPORT:", OUT)
        print("SHA256:", sha(OUT))
    else:
        print("\nPREVIEW_ONLY")

    print("ORIGINAL_STRUCTURES_UNCHANGED")
    print("NO_RECOVERY_GEOMETRIES_CREATED")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
