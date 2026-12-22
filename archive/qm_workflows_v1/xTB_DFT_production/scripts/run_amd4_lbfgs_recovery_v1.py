#!/usr/bin/env python3
"""Targeted GFN2/L-BFGS recovery of four AMD peptides.

Reuse verified 300 K electronic restarts on original GFN-FF
geometries. If direct GFN2 fails, try GFN1 preconditioning
followed by fresh GFN2.

Historical outputs and frozen manifests remain read-only.
"""
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

from audit_amd28_restart_topology_v2 import (
    read_xyz, check_candidate, sha
)
from run_amd5_gfn2_restart_v1 import (
    PLAN, DEST as OLD, MANIFEST, XTB, context, snapshot
)
from run_amd5_gfn1_warmstart_v1 import run_xtb
from run_amd9_non_scc_recovery_v1 import BASE

IDS = (
    "dbaasps_10646",
    "dbaasps_10647",
    "dbaasps_10648",
    "dbaasps_5970",
)

DEST = BASE / "amd4_lbfgs_recovery_v1"


def save(path, value):
    temp = path.with_suffix(".json.tmp")
    temp.write_text(json.dumps(value, indent=2) + "\n")
    temp.replace(path)


def get_case(pid):
    plan = json.loads(PLAN.read_text())

    if (
        plan.get("version") != 1
        or sha(MANIFEST) != plan["manifest_sha256"]
    ):
        raise ValueError("Frozen manifest/provenance mismatch")

    matches = [
        r for r in plan["tasks"]
        if r["peptide_id"] == pid
    ]

    if len(matches) != 1 or matches[0] != snapshot(pid):
        raise ValueError(
            f"Frozen source/provenance mismatch: {pid}"
        )

    meta, top, elements, original, source, qc, _, _ = (
        context(pid)
    )

    old_folder = OLD / pid
    previous = json.loads(
        (old_folder / "result.json").read_text()
    )

    stages = previous["stages"]

    if (
        previous["status"] != "NOT_FINAL_QM_RESULT"
        or stages["gfn2_sp_1000K"]["status"] != "PASS"
        or stages["gfn2_sp_300K_restart"]["status"] != "PASS"
        or stages["gfn2_opt_300K_restart"]["status"] != "FAILED"
    ):
        raise ValueError(
            f"Unexpected previous recovery state: {pid}"
        )

    cool = old_folder / "gfn2_sp_300K_restart"
    restart = cool / "xtbrestart"

    if (
        sha(cool / "input.xyz") != sha(source)
        or sha(restart) != stages[
            "gfn2_sp_300K_restart"
        ]["output_restart_sha256"]
    ):
        raise ValueError(
            f"Electronic restart/geometry mismatch: {pid}"
        )

    return (
        meta, top, elements, original,
        source, qc, restart
    )


def stage_qc(folder, record, top, elements,
             original, seq, require_restart=False):

    record["chemistry_qc"] = "NOT_CHECKED"

    if record["status"] != "CONVERGED":
        return record

    xyz = folder / "xtbopt.xyz"

    if not xyz.is_file() or not xyz.stat().st_size:
        record["status"] = "MISSING_FINAL_XYZ"
        return record

    if require_restart:
        out = (folder / "xtb.out").read_text(
            errors="replace"
        )
        if not re.search(
            r"restarted\?\s*true", out, re.I
        ):
            record["status"] = "RESTART_NOT_CONFIRMED"
            return record

    try:
        actual, coords = read_xyz(xyz)

        if actual != elements:
            raise ValueError(
                "Atom composition/order changed"
            )

        record["chemistry_metrics"] = check_candidate(
            top, elements, original,
            coords, len(seq)
        )
        record["chemistry_qc"] = "PASS"

    except Exception as exc:
        record["chemistry_qc"] = "REVIEW"
        record["chemistry_reason"] = str(exc)

    return record


def run(index):
    if index not in range(len(IDS)):
        raise ValueError("Array index must be 0..3")

    if not os.environ.get("SLURM_JOB_ID"):
        raise ValueError("Submit using sbatch")

    pid = IDS[index]

    meta, top, elements, original, source, source_qc, restart = (
        get_case(pid)
    )

    out = (
        DEST / pid /
        f"job_{os.environ['SLURM_JOB_ID']}"
    )
    out.mkdir(parents=True, exist_ok=False)

    report = {
        "peptide_id": pid,
        "charge": int(meta["charge"]),
        "source": str(source),
        "source_sha256": sha(source),
        "electronic_restart": str(restart),
        "restart_sha256": sha(restart),
        "source_chemistry_qc": source_qc,
        "status": "STARTED",
        "stages": {},
        "independent_qc_required": True,
        "method": "GFN2 ALPB(water) 300K L-BFGS",
    }

    result_path = out / "result.json"
    save(result_path, report)

    deadline = time.monotonic() + 22 * 3600

    def attempt(name, xyz, method, *,
                restart_file=None, hours, cycles):

        folder = out / name

        record = run_xtb(
            folder,
            xyz,
            int(meta["charge"]),
            method,
            temp=300,
            cycles=cycles,
            engine="lbfgs",
            restart=restart_file,
            timeout=hours * 3600,
            deadline=deadline,
        )

        record = stage_qc(
            folder, record,
            top, elements, original,
            meta["sequence"],
            require_restart=restart_file is not None,
        )

        report["stages"][name] = record
        save(result_path, report)

        print(
            f"STAGE {pid} {name}: "
            f"{record['status']} "
            f"QC={record['chemistry_qc']}",
            flush=True,
        )

        return record

    def accepted(name, record):
        if (
            record["status"] == "CONVERGED"
            and record["chemistry_qc"] == "PASS"
        ):
            final = out / name / "xtbopt.xyz"

            report.update({
                "status": "XTB_CONVERGED_QC_PASS",
                "selected_arm": name,
                "selected_final": str(final),
                "selected_final_sha256": sha(final),
            })

            save(result_path, report)

            print(
                f"FINAL_RESULT {pid}: "
                "XTB_CONVERGED_QC_PASS",
                flush=True,
            )
            return True

        return False

    # ARM 1: GFN2 with saved 300 K electronic restart
    direct_name = "gfn2_lbfgs_300K_restart"

    direct = attempt(
        direct_name, source, 2,
        restart_file=restart,
        hours=7,
        cycles=2400,
    )

    if accepted(direct_name, direct):
        return 0

    # Chemically divergent structures require manual review.
    if (
        direct["chemistry_qc"] == "REVIEW"
        or direct["status"] == "RESTART_NOT_CONFIRMED"
    ):
        report["status"] = "CHEMISTRY_OR_RESTART_REVIEW"
        save(result_path, report)
        return 3

    # ARM 2: GFN1 preoptimization
    prep_name = "gfn1_lbfgs_preopt"

    prep = attempt(
        prep_name, source, 1,
        hours=4,
        cycles=1600,
    )

    if (
        prep["status"] != "CONVERGED"
        or prep["chemistry_qc"] != "PASS"
    ):
        report["status"] = "NOT_FINAL_QM_RESULT"
        save(result_path, report)
        return 3

    # ARM 3: GFN2 on new geometry, fresh wavefunction.
    final_name = "gfn2_lbfgs_after_gfn1"

    final = attempt(
        final_name,
        out / prep_name / "xtbopt.xyz",
        2,
        hours=10,
        cycles=3200,
    )

    if accepted(final_name, final):
        return 0

    report["status"] = "NOT_FINAL_QM_RESULT"
    save(result_path, report)
    return 3


def preflight():
    version = subprocess.run(
        [str(XTB), "--version"],
        capture_output=True,
        text=True,
        check=False,
    )

    msg = version.stdout + "\n" + version.stderr

    match = re.search(
        r"xtb version\s+(\d+)\.(\d+)\.(\d+)",
        msg, re.I
    )

    if (
        not match
        or tuple(map(int, match.groups())) < (6, 1, 4)
    ):
        raise ValueError(
            "L-BFGS support (xTB >=6.1.4) "
            f"not verified: {msg[:300]}"
        )

    print("XTB_VERSION:", match.group(0))

    for index, pid in enumerate(IDS):
        meta, top, elements, original, source, qc, restart = (
            get_case(pid)
        )

        print(
            f"READY index={index} "
            f"peptide={pid} "
            f"q={int(meta['charge']):+d} "
            f"atoms={len(elements)} "
            f"source={sha(source)[:12]} "
            f"restart={sha(restart)[:12]}",
            flush=True,
        )

    print("AMD4_LBFGS_PREFLIGHT_PASS")


if __name__ == "__main__":
    try:
        if len(sys.argv) != 2:
            raise ValueError("Usage: --preflight | INDEX")

        if sys.argv[1] == "--preflight":
            preflight()
        else:
            sys.exit(run(int(sys.argv[1])))

    except Exception as exc:
        print(
            f"FATAL {type(exc).__name__}: {exc}",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(2)
