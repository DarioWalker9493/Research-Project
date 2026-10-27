#!/usr/bin/env python3
"""Recover terminal clashes by rotating existing covalent torsions.

No atoms/bonds are added or removed. Original inputs are read only.
Repaired structures are starting geometries, not final QM results.
"""
import itertools
import json
from collections import Counter
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from generate_amd_linear_recovery_conformers import (
    moving_side, rotate
)
from audit_amd28_restart_topology_v2 import read_xyz, sha
from run_msa_free_supported_fallback_v1 import (
    table, MANIFEST, ORIG, BASE,
    capped_topology, chemistry_qc
)

IDS = (
    "dbaasps_14325",
    "dbaasps_14326",
    "dbaasps_14340",
    "dbaasps_16356",
    "dbaasps_17340",
    "dbaasps_17436",
    "dbaasps_512",
    "dbaasps_516",
    "dbaasps_518",
    "dbaasps_5197",
)

DEST = BASE / "msa_free_terminal_clash_repair_v1"
ANGLES = (0, 60, -60, 120, -120, 180)


def adjacencies(top):
    adj = {a.index: set() for a in top.atoms()}

    for a, b in top.bonds():
        adj[a.index].add(b.index)
        adj[b.index].add(a.index)

    return adj


def atom(residue, name):
    hits = [
        a.index for a in residue.atoms()
        if a.name == name
    ]

    if len(hits) != 1:
        raise ValueError(
            f"Missing/duplicate {name} in {residue.name}"
        )

    return hits[0]


def axes_for(row, top):
    residues = list(top.residues())
    n = len(residues)

    if n < 4:
        raise ValueError("Too few residues for torsion recovery")

    # For the long N-acyl peptide, rotate the acyl chain.
    if row["peptide_id"] == "dbaasps_17436":
        first = residues[0]

        return [
            (atom(first, "N"), atom(first, "AC")),
            (atom(first, "AC"), atom(first, "C1")),
            (atom(first, "C6"), atom(first, "C7")),
        ]

    # Targeted N-terminal backbone repair.
    # Previous search failed because the N-acyl/ACT carbonyl
    # collided with backbone or side-chain atoms near residue 1.
    # All five axes are rotatable single bonds; no amide
    # C-N bond is rotated.
    if row["peptide_id"] in {
        "dbaasps_14326",
        "dbaasps_14340",
        "dbaasps_17340",
        "dbaasps_516",
    }:
        return [
            # Phi of residue 1: reorient backbone relative to cap.
            (
                atom(residues[0], "N"),
                atom(residues[0], "CA")
            ),
            # Psi of residue 1: move residue 2 away from AO.
            (
                atom(residues[0], "CA"),
                atom(residues[0], "C")
            ),
            # Distal backbone flexibility.
            (
                atom(residues[n-3], "CA"),
                atom(residues[n-3], "C")
            ),
            (
                atom(residues[n-2], "CA"),
                atom(residues[n-2], "C")
            ),
            (
                atom(residues[n-1], "N"),
                atom(residues[n-1], "CA")
            ),
        ]

    # Open compact head-to-tail geometries at the C terminus.
    return [
        (
            atom(residues[n-3], "CA"),
            atom(residues[n-3], "C")
        ),
        (
            atom(residues[n-2], "CA"),
            atom(residues[n-2], "C")
        ),
        (
            atom(residues[n-1], "N"),
            atom(residues[n-1], "CA")
        ),
    ]


def write_xyz(path, symbols, x):
    with path.open("x") as f:
        f.write(f"{len(symbols)}\n")
        f.write(
            "Torsion-repaired geometry; not xTB optimized\n"
        )

        for sym, point in zip(symbols, x):
            f.write(
                f"{sym} "
                f"{point[0]:.8f} "
                f"{point[1]:.8f} "
                f"{point[2]:.8f}\n"
            )


def do_one(index, check_only=False):
    pid = IDS[index]

    matches = [
        r for r in table(MANIFEST)
        if r["peptide_id"] == pid
    ]

    if (
        len(matches) != 1
        or matches[0]["group"] not in ("act_amd", "n_acyl")
    ):
        raise ValueError(f"Unexpected manifest chemistry: {pid}")

    row = matches[0]
    reference = ORIG / pid / "input.xyz"

    if sha(reference) != row["original_xtb_input_sha256"]:
        raise ValueError("Original input SHA256 mismatch")

    top, elements, original = capped_topology(
        pid, row["group"], row["sequence"]
    )

    actual, x = read_xyz(reference)

    if (
        actual != elements
        or not np.array_equal(x, original)
    ):
        raise ValueError("Atom order/reference mismatch")

    axes = axes_for(row, top)
    adj = adjacencies(top)

    moving = [
        moving_side(adj, a, b)
        for a, b in axes
    ]

    target = DEST / pid

    if target.exists():
        raise FileExistsError(
            f"Refusing to overwrite: {target}"
        )

    print(
        f"CHECK {pid} {row['group']} "
        f"atoms={len(elements)}",
        flush=True
    )

    if check_only:
        return 0

    offsets = sorted(
        itertools.product(
            ANGLES, repeat=len(axes)
        ),
        key=lambda a: (
            sum(abs(v) for v in a), a
        )
    )

    first_n = atom(
        list(top.residues())[0], "N"
    )

    last_residue = list(top.residues())[-1]

    nt = next(
        (
            a.index
            for a in last_residue.atoms()
            if a.name == "NT"
        ),
        None
    )

    selected = []
    attempted_qc = 0
    rejected = Counter()

    with tempfile.TemporaryDirectory(
        prefix="msa_free_clash_audit_"
    ) as scratch:

        trial = Path(scratch) / "trial.xyz"

        for changes in offsets:
            candidate = x.copy()

            for (a, b), indices, degrees in zip(
                axes, moving, changes
            ):
                if degrees:
                    candidate = rotate(
                        candidate,
                        a, b,
                        indices,
                        degrees
                    )

            # Keep N and C-terminal amide well separated.
            if nt is not None:
                separation = np.linalg.norm(
                    candidate[first_n] - candidate[nt]
                )

                if separation < 3.0:
                    rejected["terminal_N_NT_under_3A"] += 1
                    continue

            # Reject all-atom overlaps before full QC.
            if cKDTree(candidate).query_pairs(r=0.55):
                rejected["all_atom_clash_under_0.55A"] += 1
                continue

            attempted_qc += 1

            if trial.exists():
                trial.unlink()

            write_xyz(
                trial, elements, candidate
            )

            try:
                chemistry_qc(
                    row, top, elements,
                    original, trial
                )
            except Exception as exc:
                msg = str(exc)

                if msg.startswith("Nonlocal heavy-atom clash"):
                    reason = "NONLOCAL_HEAVY_CLASH"
                elif msg.startswith("Broken bond"):
                    reason = "BROKEN_BOND"
                elif msg.startswith("Bond-length change"):
                    reason = "BOND_LENGTH_CHANGE"
                elif msg.startswith("N-acyl geometry"):
                    reason = "N_ACYL_GEOMETRY"
                elif msg.startswith("C-terminal amide"):
                    reason = "C_AMIDE_GEOMETRY"
                else:
                    reason = f"OTHER_QC: {msg[:100]}"

                rejected[reason] += 1
                continue

            selected.append((
                changes,
                candidate.copy()
            ))

            if len(selected) >= 3:
                break

        if not selected:
            print(
                "REJECTION_SUMMARY "
                + json.dumps(dict(rejected), sort_keys=True),
                flush=True
            )
            raise ValueError(
                "No QC-valid repaired geometry found "
                f"among {len(offsets)} torsion settings; "
                f"{attempted_qc} full QC evaluations"
            )

        target.parent.mkdir(
            parents=True, exist_ok=True
        )

        # Publish outputs atomically.
        with tempfile.TemporaryDirectory(
            dir=target.parent,
            prefix=".terminal_repair_staging_"
        ) as staging:

            staged = Path(staging) / pid
            staged.mkdir()

            report = []

            for k, (angles, coords) in enumerate(
                selected, 1
            ):
                name = f"candidate_{k:02d}"
                folder = staged / name
                folder.mkdir()

                output = folder / "repaired_input.xyz"

                write_xyz(
                    output, elements, coords
                )

                metrics = chemistry_qc(
                    row, top, elements,
                    original, output
                )

                report.append({
                    "peptide_id": pid,
                    "group": row["group"],
                    "candidate": name,
                    "source_xyz_sha256": sha(reference),
                    "repaired_xyz_sha256": sha(output),
                    "torsion_offsets_deg": angles,
                    "chemistry_qc": metrics,
                })

            with (
                staged / "repair_manifest.json"
            ).open("x") as f:
                json.dump(report, f, indent=2)
                f.write("\n")

            if target.exists():
                raise FileExistsError(target)

            os.rename(staged, target)

    print(
        f"REPAIR_PASS {pid}: "
        f"{len(selected)} geometries, "
        f"{attempted_qc} full QC evaluations",
        flush=True
    )

    return 0


if __name__ == "__main__":
    try:
        if (
            len(sys.argv) == 2
            and sys.argv[1] == "--check-all"
        ):
            for i in range(len(IDS)):
                do_one(i, check_only=True)

        elif (
            len(sys.argv) == 2
            and sys.argv[1].isdigit()
            and 0 <= int(sys.argv[1]) < len(IDS)
        ):
            do_one(int(sys.argv[1]))

        else:
            raise ValueError(
                "Usage: script.py --check-all | INDEX(0..9)"
            )

    except Exception as exc:
        print(
            f"FATAL {type(exc).__name__}: {exc}",
            file=sys.stderr,
            flush=True
        )
        sys.exit(2)
