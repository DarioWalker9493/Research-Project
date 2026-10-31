#!/usr/bin/env python3
"""Isolated GFN2 FIRE pilot from a QC-validated AMD trajectory frame."""

import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from run_amd5_gfn2_restart_v1 import XTB, context
from audit_amd28_restart_topology_v2 import (
    read_xyz, check_candidate, sha
)

PID = "dbaasps_10648"
FRAME = 308

ROOT = Path("/data/users/dwalker/Research-Project")
PARENT = ROOT / "data/qm/msa_free/xtb_recovery"

OLD = (
    PARENT / "amd4_lbfgs_recovery_v1" /
    PID / "job_20595424"
)
TRAJ = OLD / "gfn2_lbfgs_300K_restart/xtbopt.log"
DEST = PARENT / "amd4_inertial_pilot_v1" / PID


def checkpoint():
    meta, top, elems, original, source, *_ = context(PID)

    history = json.loads(
        (OLD / "result.json").read_text()
    )

    if history.get("status") != "NOT_FINAL_QM_RESULT":
        raise ValueError("Historical status changed")

    if sha(source) != history["source_sha256"]:
        raise ValueError("Source checksum mismatch")

    with TRAJ.open(errors="replace") as fh:
        index = 0

        while True:
            header = fh.readline()
            if not header:
                break
            if not header.strip():
                continue

            try:
                n = int(header.strip())
            except ValueError:
                raise ValueError("Malformed trajectory header")

            comment = fh.readline()
            lines = [fh.readline() for _ in range(n)]

            if not comment or any(not x for x in lines):
                raise ValueError("Truncated trajectory")

            index += 1
            if index != FRAME:
                continue

            if n != len(elems):
                raise ValueError("Atom count mismatch")

            parts = [line.split() for line in lines]

            if any(len(x) < 4 for x in parts):
                raise ValueError("Invalid XYZ coordinates")

            if [x[0].capitalize() for x in parts] != elems:
                raise ValueError("Atom order mismatch")

            coords = np.asarray([
                [float(y) for y in x[1:4]]
                for x in parts
            ])

            if not np.isfinite(coords).all():
                raise ValueError("Non-finite coordinates")

            metrics = check_candidate(
                top, elems, original,
                coords, len(meta["sequence"])
            )

            xyz = header + comment + "".join(lines)
            return meta, top, elems, original, xyz, metrics

    raise ValueError("Checkpoint frame missing")


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in (
        "--preflight", "--run"
    ):
        raise ValueError("Usage: --preflight | --run")

    meta, top, elems, original, xyz, qc = checkpoint()

    digest = hashlib.sha256(
        xyz.encode()
    ).hexdigest()

    print(
        f"CHECKPOINT_PASS peptide={PID} "
        f"frame={FRAME} atoms={len(elems)} "
        f"charge={int(meta['charge']):+d} "
        f"sha256={digest}",
        flush=True
    )
    print("QC:", json.dumps(qc, sort_keys=True))

    if sys.argv[1] == "--preflight":
        print("AMD_INERTIAL_PILOT_PREFLIGHT_PASS")
        return 0

    job_id = os.environ.get("SLURM_JOB_ID")
    if not job_id:
        raise RuntimeError("Run using SLURM")

    DEST.mkdir(parents=True, exist_ok=True)

    work = DEST / f"job_{job_id}"
    work.mkdir(exist_ok=False)

    (work / "input.xyz").write_text(xyz)

    (work / "xcontrol").write_text(
        "$scc\n"
        " maxiterations=2000\n"
        " broydamp=0.2\n"
        "$end\n"
        "$opt\n"
        " engine=inertial\n"
        "$end\n"
    )

    cmd = [
        str(XTB), "input.xyz",
        "--gfn", "2",
        "--chrg", str(int(meta["charge"])),
        "--uhf", "0",
        "--alpb", "water",
        "--parallel",
        os.environ.get("SLURM_CPUS_PER_TASK", "4"),
        "--etemp", "300",
        "--iterations", "2000",
        "--input", "xcontrol",
        "--norestart",
        "--opt", "loose",
        "--cycles", "100",
    ]

    report = {
        "peptide_id": PID,
        "source_job": "20595424",
        "trajectory_frame": FRAME,
        "source_xyz_sha256": digest,
        "initial_chemistry_qc": qc,
        "command": cmd,
        "status": "STARTED",
        "final_accepted": False,
    }

    result_path = work / "result.json"
    result_path.write_text(
        json.dumps(report, indent=2) + "\n"
    )

    began = time.monotonic()
    rc = None
    expired = False

    with (
        (work / "xtb.out").open("x") as so,
        (work / "xtb.err").open("x") as se
    ):
        try:
            rc = subprocess.run(
                cmd,
                cwd=work,
                stdout=so,
                stderr=se,
                timeout=7 * 3600,
                check=False,
            ).returncode
        except subprocess.TimeoutExpired:
            expired = True

    output = (
        (work / "xtb.out").read_text(errors="replace")
        + "\n"
        + (work / "xtb.err").read_text(errors="replace")
    )

    normal = bool(re.search(
        r"^\s*normal termination of xtb\s*$",
        output, re.I | re.M
    ))

    converged = bool(re.search(
        r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
        output, re.I
    ))

    report.update({
        "return_code": rc,
        "timed_out": expired,
        "elapsed_seconds": round(
            time.monotonic() - began, 1
        ),
        "normal_termination": normal,
        "geometry_converged": converged,
    })

    for filename in ("xtblast.xyz", "xtbopt.xyz"):
        path = work / filename
        if not path.is_file():
            continue

        try:
            actual, coords = read_xyz(path)

            if actual != elems:
                raise ValueError("Atom order mismatch")

            metrics = check_candidate(
                top, elems, original,
                coords, len(meta["sequence"])
            )

            report[filename] = {
                "chemistry_qc": "PASS",
                "sha256": sha(path),
                "metrics": metrics,
            }

        except Exception as exc:
            report[filename] = {
                "chemistry_qc": "REVIEW",
                "reason": str(exc),
            }

    success = (
        rc == 0
        and normal
        and converged
        and not (work / "NOT_CONVERGED").exists()
        and report.get(
            "xtbopt.xyz", {}
        ).get("chemistry_qc") == "PASS"
    )

    report["status"] = (
        "PILOT_CONVERGED_QC_PASS_PENDING_INDEPENDENT_REVIEW"
        if success
        else "PILOT_NOT_FINAL_QM_RESULT"
    )

    result_path.write_text(
        json.dumps(report, indent=2) + "\n"
    )

    print("PILOT_RESULT:", report["status"], flush=True)
    print("REPORT:", result_path, flush=True)

    return 0 if success else 3


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(
            f"FATAL {type(exc).__name__}: {exc}",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(2)
