#!/usr/bin/env python3
"""Independent read-only chemistry QC for completed unmodified xTB recoveries."""

import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile

from relax_exact_linear_recovery_conformers import (
    AA3, make_geometry_checker
)
from run_three_unmodified_xtb_v1 import (
    all_atom_min, validate_bonds, check_xtb_log
)
from run_unmodified_trajectory_scc_array_v1 import (
    load_xyz, check_log
)

ROOT = Path("/data/users/dwalker/Research-Project")
BASE = ROOT / "data/qm/msa_free/xtb_recovery"
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

UNMOD = BASE / "unmodified_trajectory_scc_array_v1"
THREE = BASE / "three_unmodified_selected_v1"
PREP = ROOT / "data/qm/msa_free/prepared"
THREE_PREP = ROOT / "data/qm/msa_free/three_unmodified_repair_v1"
ORIGINAL = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"
OUT = ART / "unmodified_completed_16_independent_qc_v1.csv"

THREE_IDS = (
    "dbaasps_12823",
    "dbaasps_17078",
    "dbaasps_17151",
)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def metadata():
    path = ART / "msa_free_remaining_recovery_v1.csv"
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    return {
        r["peptide_id"]: r
        for r in rows
        if r["group"] == "unmodified"
    }


def candidates():
    result = []

    for report_path in sorted(UNMOD.glob("*/selection.json")):
        report = json.loads(report_path.read_text())
        if report["status"] != "XTB_CONVERGED_CHEMISTRY_QC_PENDING":
            continue

        pid = report["peptide_id"]
        selected = report["selected_candidate"]

        if not selected:
            raise ValueError(f"{pid}: no selected candidate")

        folder = report_path.parent / selected / "optimization"
        result.append((pid, "trajectory", folder, selected, report))

    for pid in THREE_IDS:
        root = THREE / pid
        report = json.loads((root / "selection.json").read_text())

        if report["status"] != "PASS":
            raise ValueError(f"{pid}: no confirmed three-unmodified PASS")

        selected = report["selected_candidate"]

        if not selected:
            raise ValueError(f"{pid}: missing selected candidate")

        folder = root / selected
        result.append((pid, "three_repaired", folder, selected, report))

    ids = [x[0] for x in result]

    if len(result) != 16 or len(set(ids)) != 16:
        raise ValueError(
            f"Expected 16 unique successful recoveries, got {len(result)}"
        )

    return result


def audit(item, manifest):
    pid, source, folder, selected, report = item

    if pid not in manifest:
        raise ValueError("Peptide not in unmodified recovery manifest")

    meta = manifest[pid]

    if int(meta["multiplicity"]) != 1:
        raise ValueError("Unexpected multiplicity")

    if int(report["charge"]) != int(meta["charge"]):
        raise ValueError("Charge mismatch")

    if source == "trajectory":
        pdb_path = PREP / pid / f"{pid}_pH7.4.pdb"
        reference = ORIGINAL / pid / "input.xyz"
        log_folder = folder

        check_log(log_folder, optimization=True)

        matches = [
            phase
            for attempt in report["attempts"]
            if attempt["candidate"] == selected
            for phase in attempt["phases"]
            if phase["phase"] == "optimization"
        ]

        if len(matches) != 1 or matches[0]["status"] != "PASS":
            raise ValueError("Selected optimization phase not PASS")

        expected_sha = matches[0]["xtbopt_sha256"]

    else:
        pdb_path = (
            THREE_PREP / pid / "relaxed_v1"
            / selected / "linear_relaxed.pdb"
        )
        reference = folder / "input.xyz"

        if not (folder / "XTB_CONVERGED_GEOMETRY_QC_PASS").is_file():
            raise ValueError("Missing successful xTB marker")

        check_xtb_log(
            folder / "xtb_opt.out",
            folder / "xtb_opt.err"
        )

        matches = [
            attempt for attempt in report["attempts"]
            if attempt["candidate"] == selected
        ]

        if len(matches) != 1 or matches[0]["status"] != "PASS":
            raise ValueError("Selected candidate not PASS")

        expected_sha = matches[0]["xtbopt_sha256"]

    optimized = folder / "xtbopt.xyz"

    if sha(optimized) != expected_sha:
        raise ValueError("Optimized XYZ SHA256 mismatch")

    pdb = PDBFile(str(pdb_path))
    topology = pdb.topology

    residues = list(topology.residues())
    sequence = "".join(AA3[r.name] for r in residues)

    if (
        len(list(topology.chains())) != 1
        or sequence != meta["sequence"]
    ):
        raise ValueError("Sequence/topology mismatch")

    atoms = list(topology.atoms())
    expected_elements = [a.element.symbol for a in atoms]

    original_elements, original_coords = load_xyz(reference)
    final_elements, final_coords = load_xyz(optimized)

    if (
        original_elements != expected_elements
        or final_elements != expected_elements
    ):
        raise ValueError("Atom order/composition mismatch")

    pdb_coords = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float
    )

    if np.linalg.norm(
        pdb_coords - original_coords, axis=1
    ).max() > 0.025:
        raise ValueError("Reference PDB/XYZ coordinate mismatch")

    checker = make_geometry_checker(topology)

    nc, oxygen_n, minimum, co_lengths, geometry_ok = (
        checker(final_coords / 10)
    )

    if not geometry_ok:
        raise ValueError(
            f"Terminal/nonlocal geometry invalid: "
            f"N-C={nc:.3f} O-N={oxygen_n:.3f} "
            f"heavy={minimum:.3f} C-O={co_lengths}"
        )

    min_distance = all_atom_min(final_coords)

    if min_distance < 0.55:
        raise ValueError(
            f"Severe atomic overlap: {min_distance:.3f} Å"
        )

    metrics = validate_bonds(
        topology, original_coords, final_coords
    )

    return {
        "peptide_id": pid,
        "source": source,
        "selected_candidate": selected,
        "charge": meta["charge"],
        "atoms": len(atoms),
        "status": "INDEPENDENT_CHEMISTRY_QC_PASS",
        "geometry_sha256": sha(optimized),
        "geometry_path": str(optimized),
        "terminal_nc_angstrom": round(nc, 5),
        "min_nonlocal_heavy_angstrom": round(minimum, 5),
        "max_bond_change_angstrom": round(
            metrics["max_bond_length_change_angstrom"], 5
        ),
        "reason": "",
    }


def main():
    items = candidates()
    manifest = metadata()

    rows = []

    for item in items:
        pid, source, folder, selected, _ = item

        try:
            result = audit(item, manifest)
        except Exception as exc:
            result = {
                "peptide_id": pid,
                "source": source,
                "selected_candidate": selected,
                "charge": "",
                "atoms": "",
                "status": "CHEMISTRY_QC_REVIEW",
                "geometry_sha256": "",
                "geometry_path": str(folder / "xtbopt.xyz"),
                "terminal_nc_angstrom": "",
                "min_nonlocal_heavy_angstrom": "",
                "max_bond_change_angstrom": "",
                "reason": f"{type(exc).__name__}: {exc}",
            }

        rows.append(result)

        print(
            f"{pid:22s} {result['status']}"
            + (f" | {result['reason']}" if result["reason"] else ""),
            flush=True
        )

    ART.mkdir(parents=True, exist_ok=True)

    with OUT.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    counts = Counter(r["status"] for r in rows)

    print("\n=== FINAL INDEPENDENT QC ===")
    print("Examined:", len(rows))
    print("Results:", dict(counts))
    print("Report:", OUT)

    return 0 if counts["CHEMISTRY_QC_REVIEW"] == 0 else 3


if __name__ == "__main__":
    sys.exit(main())
