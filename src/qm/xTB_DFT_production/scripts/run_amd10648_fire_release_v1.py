#!/usr/bin/env python3
"""Unconstrained GFN2 FIRE from QC-passing constrained intermediate."""

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

from run_amd5_gfn2_restart_v1 import context
from run_amd5_gfn1_warmstart_v1 import run_xtb
from run_amd9_non_scc_recovery_v1 import BASE
from audit_amd28_restart_topology_v2 import (
    read_xyz, check_candidate, sha
)

PID = "dbaasps_10648"

PREV = (
    BASE / "amd10648_fire_nh_v1" /
    "job_20675788"
)

DEST = BASE / "amd10648_fire_release_v1" / PID


def save(path, data):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    tmp.replace(path)


def validate_source():
    meta, top, elems, original, gfnff, *_ = context(PID)

    report = json.loads(
        (PREV / "result.json").read_text()
    )
    stage = report["stages"]["constrained_fire"]

    if report["peptide_id"] != PID:
        raise ValueError("Wrong peptide ID")

    if report["status"] != "CONSTRAINED_STAGE_REVIEW":
        raise ValueError("Unexpected previous status")

    if (
        stage["return_code"] != 0
        or not stage["normal_termination"]
        or not stage["constraint_confirmed"]
        or stage["chemistry_qc"] != "PASS"
    ):
        raise ValueError("Previous constrained stage invalid")

    if sha(gfnff) != report["source_sha256"]:
        raise ValueError("Original source checksum changed")

    source = PREV / "constrained_fire" / "xtbopt.xyz"

    if sha(source) != stage["final_xyz_sha256"]:
        raise ValueError("Intermediate checksum mismatch")

    symbols, xyz = read_xyz(source)

    if symbols != elems:
        raise ValueError("Atom ordering changed")

    qc = check_candidate(
        top, elems, original, xyz,
        len(meta["sequence"])
    )

    atoms = list(top.atoms())

    if not (
        atoms[77].name == "N"
        and atoms[77].residue.name == "ARG"
        and atoms[77].residue.index == 4
        and atoms[78].name == "H"
        and atoms[156].name == "CD"
        and atoms[156].residue.name == "LYS"
        and atoms[156].residue.index == 7
    ):
        raise ValueError("Unexpected atom mapping")

    nh = float(np.linalg.norm(xyz[77] - xyz[78]))
    hc = float(np.linalg.norm(xyz[78] - xyz[156]))

    if not (0.90 <= nh <= 1.15 and hc > 1.50):
        raise ValueError("Suspicious starting proton geometry")

    print(f"SOURCE_PASS {PID}")
    print(f"ARG5_NH={nh:.4f} A")
    print(f"H_LYS8_CD={hc:.4f} A")
    print(f"SOURCE_SHA256={sha(source)}")

    return meta, top, elems, original, source, qc


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in (
        "--preflight", "--run"
    ):
        raise ValueError("Use --preflight or --run")

    meta, top, elems, original, source, qc = (
        validate_source()
    )

    if sys.argv[1] == "--preflight":
        print("AMD10648_FIRE_RELEASE_PREFLIGHT_PASS")
        return 0

    job = os.environ.get("SLURM_JOB_ID")

    if not job:
        raise ValueError("Submit with sbatch")

    DEST.mkdir(parents=True, exist_ok=True)
    out = DEST / f"job_{job}"
    out.mkdir(exist_ok=False)

    report = {
        "peptide_id": PID,
        "previous_job": "20675788",
        "source": str(source),
        "source_sha256": sha(source),
        "source_qc": qc,
        "method": "GFN2 ALPB(water) FIRE unconstrained",
        "constraints": [],
        "status": "STARTED",
        "independent_qc_required": True,
    }

    result_path = out / "result.json"
    save(result_path, report)

    step = out / "unconstrained_fire"

    result = run_xtb(
        step,
        source,
        int(meta["charge"]),
        2,
        temp=300,
        cycles=400,
        engine="inertial",
        restart=None,
        timeout=3 * 3600,
        deadline=time.monotonic() + 3.3 * 3600,
    )

    report["optimization"] = result
    report["chemistry_qc"] = "NOT_CHECKED"

    xyz_path = step / "xtbopt.xyz"

    if xyz_path.is_file():
        try:
            symbols, xyz = read_xyz(xyz_path)

            if symbols != elems:
                raise ValueError("Atom ordering changed")

            metrics = check_candidate(
                top, elems, original, xyz,
                len(meta["sequence"])
            )

            nh = float(np.linalg.norm(
                xyz[77] - xyz[78]
            ))
            hc = float(np.linalg.norm(
                xyz[78] - xyz[156]
            ))

            report["ARG5_NH_A"] = nh
            report["H_LYS8_CD_A"] = hc
            report["final_xyz_sha256"] = sha(xyz_path)
            report["chemistry_metrics"] = metrics

            if nh > 1.35 or hc < 1.50:
                raise ValueError(
                    f"Unexpected proton geometry: "
                    f"N-H={nh:.3f}, H-CD={hc:.3f}"
                )

            report["chemistry_qc"] = "PASS"

        except Exception as exc:
            report["chemistry_qc"] = "REVIEW"
            report["chemistry_reason"] = str(exc)

    success = (
        result["status"] == "CONVERGED"
        and report["chemistry_qc"] == "PASS"
    )

    report["status"] = (
        "FREE_GFN2_QC_PASS_PENDING_INDEPENDENT_AUDIT"
        if success
        else "NOT_FINAL_QM_RESULT"
    )

    save(result_path, report)

    print("FINAL_STATUS:", report["status"], flush=True)
    print("CHEMISTRY_QC:", report["chemistry_qc"], flush=True)

    return 0 if success else 3


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(
            f"FATAL {type(exc).__name__}: {exc}",
            file=sys.stderr,
            flush=True
        )
        sys.exit(2)
