#!/usr/bin/env python3
"""Targeted GFN2 FIRE recoveries for AMD18704 and AMD5852.

18704: validated GFN-FF -> constrained FIRE -> free FIRE.
5852: validated constrained GFN2 intermediate -> free FIRE.

Previous data and reports are read-only. Only converged,
unconstrained, chemistry-QC-valid outputs can be final candidates.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

from audit_amd28_restart_topology_v2 import read_xyz, sha
from run_amd_proton_retention_v1 import (
    CASES, DEST as OLD, get_context, chemistry_qc
)
from run_amd9_non_scc_recovery_v1 import BASE, XTB

DEST = BASE / "amd2_final_fire_recovery_v1"
EXPECTED_5852 = (
    "8ac83a2f184bc160c15bed6fbdc9dd97ca6677cc83cf75bb96a85de33d4e4ef5"
)

NORMAL = re.compile(r"normal termination of xtb", re.I)
CONVERGED = re.compile(
    r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED", re.I
)
GEOM_FAILED = re.compile(
    r"FAILED TO CONVERGE GEOMETRY OPTIMIZATION", re.I
)
FATAL = re.compile(
    r"abnormal termination of xtb|"
    r"self consistent charge iterator did not converge|"
    r"scf (?:is )?not converged|"
    r"scf: Setup of Coulomb evaluator failed|"
    r"internal rational function error|"
    r"Could not generate lattice points",
    re.I
)
CONSTRAINT = re.compile(
    r"constraining bond\s+(\d+)\s+(\d+)\s+to", re.I
)


def save(path, data):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, default=str) + "\n")
    tmp.replace(path)


def source_context(index):
    case = CASES[index]
    pid = case["pid"]
    meta, top, elements, original, gfnff, source_qc = get_context(case)

    history = OLD / pid
    previous_path = history / (
        "job_20595419/result.json" if index == 0
        else "job_20572646/result.json"
    )
    previous = json.loads(previous_path.read_text())

    if (
        previous.get("peptide_id") != pid
        or previous.get("status") != "NOT_FINAL_QM_RESULT"
    ):
        raise ValueError(f"Unexpected historical report: {pid}")

    if index == 0:
        source = gfnff
        stage = previous["stages"]["constrained_gfn2_300K"]

        if not (
            stage["status"] == "REVIEW"
            and stage["return_code"] == 1
            and stage["geometry_converged"] is False
        ):
            raise ValueError("18704 historical failure differs")

        provenance = "validated_GFNFF_original"

    else:
        stage = previous["stages"]["constrained_gfn2_300K"]
        failed_free = previous["stages"]["unconstrained_gfn2_300K"]

        if not (
            stage["status"] == "PASS"
            and stage["geometry_converged"] is True
            and stage["constraints_confirmed"] is True
            and stage["chemistry_qc"] == "PASS"
            and failed_free["chemistry_qc"] == "REVIEW"
        ):
            raise ValueError("5852 historical QC differs")

        source = (
            previous_path.parent /
            "constrained_gfn2_300K/xtbopt.xyz"
        )
        if (
            sha(source) != EXPECTED_5852
            or stage["optimized_sha256"] != EXPECTED_5852
        ):
            raise ValueError("5852 source checksum mismatch")

        provenance = "constrained_GFN2_converged_QC_PASS"

    symbols, coords = read_xyz(source)
    if symbols != elements or len(symbols) != case["natoms"]:
        raise ValueError("Input composition/atom order mismatch")

    qc = chemistry_qc(
        pid, source, top, elements,
        original, meta["sequence"]
    )

    print(
        f"READY index={index} pid={pid} "
        f"q={int(meta['charge']):+d} atoms={len(elements)} "
        f"source={provenance} sha256={sha(source)}",
        flush=True
    )
    for a, b in case["bonds"]:
        import numpy as np
        d = float(np.linalg.norm(coords[a-1] - coords[b-1]))
        print(f"  BONDED_NH {a}-{b}: {d:.4f} A", flush=True)

    return (
        case, meta, top, elements, original,
        source, qc, previous_path, provenance
    )


def stage_run(folder, source, case, meta, top,
              elements, original, constrained, cycles):
    folder.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(source, folder / "input.xyz")
    if sha(folder / "input.xyz") != sha(source):
        raise ValueError("Input copy checksum mismatch")

    control = (
        "$scc\n"
        " maxiterations=2000\n"
        " broydamp=0.2\n"
        "$end\n"
        "$opt\n"
        " engine=inertial\n"
        "$end\n"
    )

    if constrained:
        control += (
            "$constrain\n"
            " force constant=0.20\n"
        )
        for a, b in case["bonds"]:
            control += f" distance: {a}, {b}, 1.03\n"
        control += "$end\n"

    (folder / "xcontrol").write_text(control)

    cmd = [
        str(XTB), "input.xyz",
        "--gfn", "2",
        "--chrg", str(int(meta["charge"])),
        "--uhf", "0",
        "--alpb", "water",
        "--parallel", str(
            int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
        ),
        "--etemp", "300",
        "--iterations", "2000",
        "--input", "xcontrol",
        "--norestart",
        "--opt", "loose",
        "--cycles", str(cycles),
    ]
    (folder / "command.json").write_text(
        json.dumps(cmd, indent=2) + "\n"
    )

    began = time.monotonic()
    timeout = False
    rc = None

    print(
        f"RUN {case['pid']} {folder.name} "
        f"constrained={constrained} cycles={cycles}",
        flush=True
    )

    with (
        (folder / "xtb.out").open("x") as stdout,
        (folder / "xtb.err").open("x") as stderr
    ):
        try:
            rc = subprocess.run(
                cmd, cwd=folder, stdout=stdout, stderr=stderr,
                timeout=9000 if constrained else 14400,
                check=False
            ).returncode
        except subprocess.TimeoutExpired:
            timeout = True

    log = (
        (folder / "xtb.out").read_text(errors="replace")
        + "\n"
        + (folder / "xtb.err").read_text(errors="replace")
    )

    observed = {
        frozenset((int(a), int(b)))
        for a, b in CONSTRAINT.findall(log)
    }
    expected = {
        frozenset(pair) for pair in case["bonds"]
    }

    confirmed = (
        expected.issubset(observed) if constrained else None
    )

    converged = bool(CONVERGED.search(log))
    normal = bool(NORMAL.search(log))
    fatal = bool(FATAL.search(log))
    geom_failed = bool(GEOM_FAILED.search(log))
    if (folder / "NOT_CONVERGED").exists():
        geom_failed = True

    result = {
        "return_code": rc,
        "timed_out": timeout,
        "normal_termination": normal,
        "geometry_converged": converged,
        "geometry_failure_marker": geom_failed,
        "fatal_error": fatal,
        "constrained": constrained,
        "constraints_confirmed": confirmed,
        "cycles_requested": cycles,
        "elapsed_sec": round(time.monotonic()-began, 2),
        "input_sha256": sha(folder / "input.xyz"),
        "chemistry_qc": "NOT_CHECKED",
    }

    xyz = folder / "xtbopt.xyz"

    if xyz.is_file():
        result["xyz_sha256"] = sha(xyz)
        try:
            symbols, _ = read_xyz(xyz)
            if symbols != elements:
                raise ValueError("Atom order mismatch")

            metrics = chemistry_qc(
                case["pid"], xyz, top, elements,
                original, meta["sequence"]
            )

            result["chemistry_qc"] = "PASS"
            result["chemistry_metrics"] = metrics

        except Exception as exc:
            result["chemistry_qc"] = "REVIEW"
            result["chemistry_reason"] = str(exc)

    basic = (
        rc == 0
        and not timeout
        and normal
        and not fatal
        and xyz.is_file()
        and result["chemistry_qc"] == "PASS"
        and (not constrained or confirmed)
    )

    # A nonconverged constrained geometry may serve only
    # as a QC-valid intermediate for a free optimization.
    if constrained:
        accepted = basic
        result["status"] = (
            "QC_PASS_INTERMEDIATE"
            if accepted else "REVIEW"
        )
    else:
        accepted = basic and converged and not geom_failed
        result["status"] = (
            "FREE_GFN2_QC_PASS_PENDING_AUDIT"
            if accepted else
            "FREE_QC_PASS_NOT_CONVERGED"
            if basic and not converged else "REVIEW"
        )

    print(
        f"STAGE {folder.name}: {result['status']} "
        f"rc={rc} converged={converged} "
        f"QC={result['chemistry_qc']}",
        flush=True
    )

    return result, accepted


def main():
    if len(sys.argv) != 2:
        raise ValueError("Usage: --preflight | 0 | 1")

    if sys.argv[1] == "--preflight":
        for i in range(2):
            source_context(i)
        print("AMD2_FINAL_FIRE_PREFLIGHT_PASS")
        return 0

    index = int(sys.argv[1])
    if index not in (0, 1):
        raise ValueError("Index must be 0 or 1")

    job = os.environ.get("SLURM_JOB_ID")
    if not job:
        raise ValueError("Run via sbatch")

    (
        case, meta, top, elems, original,
        source, qc, previous, provenance
    ) = source_context(index)

    pid = case["pid"]
    out = DEST / pid / f"job_{job}"
    out.mkdir(parents=True, exist_ok=False)

    report = {
        "peptide_id": pid,
        "job_id": job,
        "charge": int(meta["charge"]),
        "atom_count": len(elems),
        "method": "GFN2-xTB ALPB(water) 300K FIRE",
        "source": str(source),
        "source_sha256": sha(source),
        "source_kind": provenance,
        "source_chemistry_qc": qc,
        "previous_result": str(previous),
        "previous_result_sha256": sha(previous),
        "status": "STARTED",
        "independent_final_audit_required": True,
        "stages": {},
    }
    result_path = out / "result.json"
    save(result_path, report)

    if index == 0:
        intermediate, accepted = stage_run(
            out / "constrained_fire",
            source, case, meta, top, elems, original,
            constrained=True, cycles=250
        )
        report["stages"]["constrained_fire"] = intermediate
        save(result_path, report)

        if not accepted:
            report["status"] = "NOT_FINAL_QM_RESULT"
            save(result_path, report)
            return 3

        source = out / "constrained_fire/xtbopt.xyz"

    final, accepted = stage_run(
        out / "unconstrained_fire",
        source, case, meta, top, elems, original,
        constrained=False, cycles=1000
    )
    report["stages"]["unconstrained_fire"] = final

    if accepted:
        report["status"] = (
            "FREE_GFN2_QC_PASS_PENDING_INDEPENDENT_AUDIT"
        )
        report["selected_xyz"] = str(
            out / "unconstrained_fire/xtbopt.xyz"
        )
        report["selected_xyz_sha256"] = final["xyz_sha256"]
    else:
        report["status"] = "NOT_FINAL_QM_RESULT"

    save(result_path, report)
    print("FINAL:", pid, report["status"], flush=True)
    return 0 if accepted else 3


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(
            f"FATAL {type(exc).__name__}: {exc}",
            file=sys.stderr, flush=True
        )
        sys.exit(2)
