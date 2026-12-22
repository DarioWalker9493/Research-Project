#!/usr/bin/env python3
"""Continue two QC-valid AMD GFN2-FIRE optimizations.

Geometry restart only; no constraints or electronic restart.
Historical results remain read-only.
"""

import json
import os
import re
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

CASES = (
    (
        "dbaasps_10646", "20680360",
        "c459470455adbd02a499a3486375ad1d6d713a4685b8039cde0d14ba9182a355",
        272, 273, 207,
    ),
    (
        "dbaasps_10647", "20680361",
        "5889f3bff0ae1d0b999f57b12f27445040d6da92c36c6091abc9269165b33db0",
        354, 355, 296,
    ),
)

OLD = BASE / "amd3_fire_nh_release_v1"
DEST = BASE / "amd2_fire_continuation_v1"


def save(path, report):
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(report, indent=2) + "\n")
    temp.replace(path)


def validate_case(case):
    pid, previous_job, expected_sha, ni, hi, oi = case

    meta, top, elements, original, gfnff, *_ = context(pid)

    previous = OLD / pid / f"job_{previous_job}"
    report = json.loads((previous / "result.json").read_text())
    previous_stage = report["stages"]["unconstrained_fire"]

    if (
        report["peptide_id"] != pid
        or report["status"] != "NOT_FINAL_QM_RESULT"
        or previous_stage["return_code"] != 0
        or previous_stage["normal_termination"] is not True
        or previous_stage["geometry_converged"] is not False
        or previous_stage["fatal_error"] is not False
        or previous_stage["chemistry_qc"] != "PASS"
    ):
        raise ValueError(f"Unexpected previous result: {pid}")

    source = previous / "unconstrained_fire/xtbopt.xyz"

    if (
        sha(source) != expected_sha
        or previous_stage["xyz_sha256"] != expected_sha
    ):
        raise ValueError(f"Previous geometry checksum mismatch: {pid}")

    control = (
        previous / "unconstrained_fire/xcontrol"
    ).read_text()

    if (
        re.search(r"\$constrain\b", control, re.I)
        or not re.search(r"engine\s*=\s*inertial", control, re.I)
    ):
        raise ValueError("Previous stage was not free FIRE")

    symbols, xyz = read_xyz(source)

    if symbols != elements:
        raise ValueError("Atom order changed")

    qc = check_candidate(
        top, elements, original,
        xyz, len(meta["sequence"])
    )

    atoms = list(top.atoms())

    if not (
        atoms[ni].name == "N"
        and atoms[hi].name == "H"
        and atoms[oi].name == "O"
    ):
        raise ValueError("Unexpected atom mapping")

    nh = float(np.linalg.norm(xyz[ni] - xyz[hi]))
    oh = float(np.linalg.norm(xyz[oi] - xyz[hi]))

    if not (0.90 <= nh <= 1.15 and oh >= 1.40):
        raise ValueError("Suspicious starting proton geometry")

    print(
        f"READY {pid} "
        f"atoms={len(elements)} "
        f"q={int(meta['charge']):+d} "
        f"N-H={nh:.3f} A "
        f"H-O={oh:.3f} A "
        f"sha={sha(source)[:12]}",
        flush=True
    )

    return meta, top, elements, original, source, qc


def main():
    if len(sys.argv) != 2:
        raise ValueError("Usage: --preflight | 0 | 1")

    if sys.argv[1] == "--preflight":
        for case in CASES:
            validate_case(case)
        print("AMD2_FIRE_CONTINUATION_PREFLIGHT_PASS")
        return 0

    index = int(sys.argv[1])

    if index not in (0, 1):
        raise ValueError("Array index must be 0 or 1")

    job = os.environ.get("SLURM_JOB_ID")

    if not job:
        raise ValueError("Submit using sbatch")

    case = CASES[index]
    pid = case[0]

    meta, top, elements, original, source, qc = (
        validate_case(case)
    )

    out = DEST / pid / f"job_{job}"
    out.mkdir(parents=True, exist_ok=False)

    report = {
        "peptide_id": pid,
        "source": str(source),
        "source_sha256": sha(source),
        "source_qc": qc,
        "previous_job": case[1],
        "constraints": [],
        "method": "GFN2 FIRE ALPB(water) 300K",
        "status": "STARTED",
        "independent_qc_required": True,
    }

    report_path = out / "result.json"
    save(report_path, report)

    stage = out / "unconstrained_fire_continuation"

    result = run_xtb(
        stage,
        source,
        int(meta["charge"]),
        2,
        temp=300,
        cycles=1200,
        engine="inertial",
        restart=None,
        timeout=5 * 3600,
        deadline=time.monotonic() + 5.2 * 3600,
    )

    report["optimization"] = result
    report["chemistry_qc"] = "NOT_CHECKED"

    final = stage / "xtbopt.xyz"

    if final.is_file():
        report["final_xyz_sha256"] = sha(final)

        try:
            symbols, xyz = read_xyz(final)

            if symbols != elements:
                raise ValueError("Atom order changed")

            metrics = check_candidate(
                top, elements, original,
                xyz, len(meta["sequence"])
            )

            ni, hi, oi = case[3:6]

            nh = float(np.linalg.norm(xyz[ni] - xyz[hi]))
            oh = float(np.linalg.norm(xyz[oi] - xyz[hi]))

            report["N_H_A"] = nh
            report["H_O_A"] = oh
            report["chemistry_metrics"] = metrics

            if not (0.90 <= nh <= 1.15 and oh >= 1.40):
                raise ValueError(
                    f"Proton geometry review: "
                    f"N-H={nh:.3f}, H-O={oh:.3f} A"
                )

            report["chemistry_qc"] = "PASS"

        except Exception as exc:
            report["chemistry_qc"] = "REVIEW"
            report["chemistry_reason"] = str(exc)

    success = (
        result["status"] == "CONVERGED"
        and report["chemistry_qc"] == "PASS"
        and not re.search(
            r"\$constrain\b",
            (stage / "xcontrol").read_text(),
            re.I
        )
    )

    if success:
        report["status"] = (
            "FREE_GFN2_QC_PASS_PENDING_INDEPENDENT_AUDIT"
        )
    elif (
        report["chemistry_qc"] == "PASS"
        and result.get("geometry_converged") is False
    ):
        report["status"] = "QC_PASS_NOT_CONVERGED"
    else:
        report["status"] = "REVIEW"

    save(report_path, report)

    print("FINAL_STATUS:", report["status"], flush=True)
    print("CHEMISTRY_QC:", report["chemistry_qc"], flush=True)
    print("RESULT:", report_path, flush=True)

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
