#!/usr/bin/env python3
"""Independent posthoc xTB audit for seven unmodified and three AMD peptides.

Read-only for QM files. Creates new, non-overwriting CSV reports.
"""
import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile

from audit_amd28_restart_topology_v2 import (
    build_topology, check_candidate, read_xyz, sha
)
from relax_exact_linear_recovery_conformers import (
    AA3, make_geometry_checker
)
from run_three_unmodified_xtb_v1 import (
    all_atom_min, validate_bonds
)

ROOT = Path("/data/users/dwalker/Research-Project")
BASE = ROOT / "data/qm/msa_free/xtb_recovery"
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

MANIFEST = ART / "msa_free_remaining_recovery_v1.csv"
PREVIOUS = ART / "unmodified_completed_15_accepted_v1.csv"

QC_OUT = ART / "msa_free_new10_independent_qc_v1.csv"
ACCEPTED_OUT = ART / "msa_free_new10_accepted_v1.csv"

UNMOD = (
    "dbaasps_10341",
    "dbaasps_11119",
    "dbaasps_11519",
    "dbaasps_13356",
    "dbaasps_13373",
    "dbaasps_19353",
    "dbaasps_25211",
)

AMD = (
    "dbaasps_10391",
    "dbaasps_10396",
    "dbaasps_14082",
)

NORMAL = re.compile(
    r"^\s*normal termination of xtb\s*$",
    re.I | re.M
)

CONVERGED = re.compile(
    r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED", re.I
)

BAD = re.compile(
    r"abnormal termination of xtb|"
    r"self consistent charge iterator did not converge|"
    r"scf (?:is )?not converged|"
    r"geometry optimization did not converge|"
    r"optimizer_relax: internal rational function error",
    re.I
)

FIELDS = [
    "peptide_id", "group", "status", "sequence", "charge",
    "atoms", "geometry_path", "geometry_sha256",
    "source_batch", "optimization_stage",
    "qc_metrics_json", "reason"
]


def metadata():
    with MANIFEST.open(newline="") as f:
        rows = list(csv.DictReader(f))

    ids = [r["peptide_id"] for r in rows]

    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate manifest IDs")

    return {r["peptide_id"]: r for r in rows}


def check_xtb(stage, phase, charge):
    """Recheck raw logs and command, not just the pipeline status."""

    command = json.loads(
        (stage / "command.json").read_text()
    )

    if command != phase.get("command"):
        raise ValueError("Command provenance mismatch")

    def option(flag):
        positions = [
            i for i, v in enumerate(command) if v == flag
        ]

        if len(positions) != 1 or positions[0] + 1 >= len(command):
            raise ValueError(f"Missing command option {flag}")

        return command[positions[0] + 1]

    required = {
        "--gfn": "2",
        "--chrg": str(charge),
        "--uhf": "0",
        "--alpb": "water",
        "--etemp": "300",
        "--opt": "loose",
    }

    for key, expected in required.items():
        if option(key) != expected:
            raise ValueError(f"Incorrect xTB option {key}")

    if "--norestart" not in command:
        raise ValueError("Unexpected restart setting")

    stdout = (stage / "xtb.out").read_text(
        errors="replace"
    )

    stderr = (stage / "xtb.err").read_text(
        errors="replace"
    )

    combined = stdout + "\n" + stderr

    if phase.get("return_code") != 0:
        raise ValueError("Nonzero xTB exit code")

    if phase.get("geometry_converged") is not True:
        raise ValueError("Pipeline convergence flag missing")

    if phase.get("timeout", False):
        raise ValueError("xTB timed out")

    if not NORMAL.search(combined):
        raise ValueError("Normal termination not confirmed")

    if not CONVERGED.search(stdout):
        raise ValueError("Geometry convergence not confirmed")

    if BAD.search(combined):
        raise ValueError("xTB failure marker found")

    if (stage / "NOT_CONVERGED").exists():
        raise ValueError("NOT_CONVERGED marker found")

    initial = stage / "input.xyz"
    final = stage / "xtbopt.xyz"

    expected_input = phase.get(
        "input_sha256", phase.get("source_sha256")
    )

    if sha(initial) != expected_input:
        raise ValueError("Input SHA256 mismatch")

    if sha(final) != phase.get("xtbopt_sha256"):
        raise ValueError("Final XYZ SHA256 mismatch")

    return final


def audit_unmodified(pid, meta):
    batch = "unmodified11_loose_fallback_v1"
    root = BASE / batch / pid

    report = json.loads(
        (root / "result.json").read_text()
    )

    if (
        report.get("peptide_id") != pid
        or report.get("status") != "XTB_CONVERGED_QC_PASS"
    ):
        raise ValueError("Unexpected pipeline status")

    selected = Path(report["selected_final"]).resolve()
    stage = selected.parent

    if (
        stage.parent != root.resolve()
        or not stage.name.startswith("direct_")
    ):
        raise ValueError("Unexpected selected geometry path")

    matches = [
        item for item in report["direct_loose"]
        if stage.name == "direct_" + item["source_candidate"]
    ]

    if len(matches) != 1:
        raise ValueError("Selected optimization record missing")

    phase = matches[0]

    if (
        phase["status"] != "CONVERGED"
        or phase["chemistry_qc"] != "PASS"
    ):
        raise ValueError("Original pipeline QC not PASS")

    final = check_xtb(stage, phase, int(meta["charge"]))

    if final.resolve() != selected:
        raise ValueError("Final path mismatch")

    pdb_path = ROOT / (
        f"data/qm/msa_free/prepared/{pid}/"
        f"{pid}_pH7.4.pdb"
    )

    original = ROOT / (
        f"data/qm/msa_free/xtb/gfn2_alpb_water/"
        f"{pid}/input.xyz"
    )

    pdb = PDBFile(str(pdb_path))
    top = pdb.topology

    if len(list(top.chains())) != 1:
        raise ValueError("Multiple peptide chains")

    sequence = "".join(
        AA3[r.name] for r in top.residues()
    )

    if sequence != meta["sequence"]:
        raise ValueError("Sequence mismatch")

    elements = [
        a.element.symbol for a in top.atoms()
    ]

    initial_elements, before = read_xyz(original)
    final_elements, after = read_xyz(final)

    if (
        initial_elements != elements
        or final_elements != elements
    ):
        raise ValueError("Atom composition/order mismatch")

    pdb_coords = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float
    )

    if np.linalg.norm(
        pdb_coords - before, axis=1
    ).max() > 0.025:
        raise ValueError("PDB/XYZ atom mapping mismatch")

    checker = make_geometry_checker(top)

    nc, on, heavy, co, geometry_ok = (
        checker(after / 10.0)
    )

    if not geometry_ok:
        raise ValueError(
            f"Invalid free termini or geometry: "
            f"N-C={nc:.3f}, O-N={on:.3f}, "
            f"heavy={heavy:.3f}, C-O={co}"
        )

    atom_min = all_atom_min(after)

    if atom_min < 0.55:
        raise ValueError(
            f"Severe atom overlap: {atom_min:.3f} A"
        )

    bond_metrics = validate_bonds(
        top, before, after
    )

    metrics = {
        "terminal_nc_angstrom": nc,
        "terminal_on_angstrom": on,
        "min_nonlocal_heavy_angstrom": heavy,
        "min_all_atom_angstrom": atom_min,
        "max_bond_change_angstrom":
            bond_metrics["max_bond_length_change_angstrom"],
    }

    return final, len(elements), metrics, batch, stage.name


def audit_amd(pid, meta):
    batch = "amd9_non_scc_recovery_v1"
    root = BASE / batch / pid

    report = json.loads(
        (root / "result.json").read_text()
    )

    if (
        report.get("peptide_id") != pid
        or report.get("pipeline_status")
            != "XTB_CONVERGED_QC_PASS"
        or report.get("selected_arm") != "gfnff"
    ):
        raise ValueError("Unexpected AMD recovery selection")

    phase = report["final"]

    if (
        phase["status"] != "RUN_OK"
        or phase["chemistry_qc"] != "PASS"
    ):
        raise ValueError("Original AMD final QC not PASS")

    stage = root / "gfn2_final"

    final = check_xtb(
        stage, phase, int(meta["charge"])
    )

    # Verify the GFN2 input is precisely the accepted
    # GFN-FF output from the preceding calculation.
    pre = report["preoptimizations"]["gfnff"]
    pre_xyz = root / "preopt_gfnff" / "xtbopt.xyz"

    if (
        pre["status"] != "RUN_OK"
        or pre["chemistry_qc"] != "PASS_INTERMEDIATE_ONLY"
        or sha(pre_xyz) != pre["xtbopt_sha256"]
        or sha(pre_xyz) != sha(stage / "input.xyz")
    ):
        raise ValueError("GFN-FF provenance mismatch")

    top, elements, original = build_topology(
        pid, meta["sequence"]
    )

    actual, after = read_xyz(final)

    if actual != elements:
        raise ValueError("Final AMD atom order mismatch")

    metrics = check_candidate(
        top, elements, original, after,
        len(meta["sequence"])
    )

    return final, len(elements), metrics, batch, stage.name


def main():
    if QC_OUT.exists() or ACCEPTED_OUT.exists():
        raise FileExistsError(
            "Audit v1 exists already. Use a new version."
        )

    manifest = metadata()

    targets = (
        [(pid, "unmodified") for pid in UNMOD]
        + [(pid, "amd_only") for pid in AMD]
    )

    if (
        len(targets) != 10
        or len({pid for pid, _ in targets}) != 10
    ):
        raise ValueError("Invalid audit cohort")

    if not PREVIOUS.is_file():
        raise FileNotFoundError(PREVIOUS)

    with PREVIOUS.open(newline="") as f:
        previous_ids = {
            r["peptide_id"] for r in csv.DictReader(f)
        }

    if previous_ids & {pid for pid, _ in targets}:
        raise ValueError(
            "New IDs overlap previously accepted 15"
        )

    rows = []

    for pid, group in targets:
        row = dict.fromkeys(FIELDS, "")
        row.update({
            "peptide_id": pid,
            "group": group,
            "status": "CHEMISTRY_QC_REVIEW",
        })

        try:
            meta = manifest[pid]

            if (
                meta["group"] != group
                or int(meta["multiplicity"]) != 1
            ):
                raise ValueError(
                    "Manifest chemistry/spin mismatch"
                )

            row["charge"] = meta["charge"]
            row["sequence"] = meta["sequence"]

            if group == "unmodified":
                final, atoms, metrics, batch, stage = (
                    audit_unmodified(pid, meta)
                )
            else:
                final, atoms, metrics, batch, stage = (
                    audit_amd(pid, meta)
                )

            row.update({
                "status": "INDEPENDENT_CHEMISTRY_QC_PASS",
                "atoms": atoms,
                "geometry_path": str(final),
                "geometry_sha256": sha(final),
                "source_batch": batch,
                "optimization_stage": stage,
                "qc_metrics_json": json.dumps(
                    metrics, sort_keys=True
                ),
            })

        except Exception as exc:
            row["reason"] = (
                f"{type(exc).__name__}: {exc}"
            )

        rows.append(row)

        print(
            f"{pid:23s} {row['status']}"
            + (f" | {row['reason']}" if row["reason"] else ""),
            flush=True
        )

    ART.mkdir(parents=True, exist_ok=True)

    with QC_OUT.open("x", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=FIELDS
        )
        writer.writeheader()
        writer.writerows(rows)

    counts = Counter(
        row["status"] for row in rows
    )

    print("\n=== INDEPENDENT QC ===")
    print("Results:", dict(counts))
    print("Report:", QC_OUT)

    if counts["INDEPENDENT_CHEMISTRY_QC_PASS"] != 10:
        print(
            "QC review required. "
            "No master-integration manifest created."
        )
        return 3

    with ACCEPTED_OUT.open("x", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=FIELDS
        )
        writer.writeheader()
        writer.writerows(rows)

    print("\n10/10 independently validated")
    print("Accepted manifest:", ACCEPTED_OUT)
    print("NOTE: Not yet integrated into global QM master")

    return 0


if __name__ == "__main__":
    sys.exit(main())
