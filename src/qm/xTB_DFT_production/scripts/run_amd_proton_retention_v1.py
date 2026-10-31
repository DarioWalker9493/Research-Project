#!/usr/bin/env python3
"""Targeted proton-retention recovery for AMD18704 and AMD5852.

Stage 1: Constrained GFN2-xTB geometry optimization.
Stage 2: Fully unconstrained GFN2-xTB optimization.

Only an unconstrained, converged, chemistry-QC-valid geometry
may be reported as a preliminary QM success.

Historical data and frozen manifests remain read-only.
"""

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from audit_amd28_restart_topology_v2 import (
    read_xyz, check_candidate, sha
)
from run_amd9_non_scc_recovery_v1 import (
    BASE, SOURCES, XTB, load_context
)
from run_amd18704_gfnff_sh_restart_v1 import (
    chemistry_qc as qc_18704
)

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"
DEST = BASE / "amd_proton_retention_v1"

CASES = (
    {
        "pid": "dbaasps_18704",
        "charge": 10,
        "natoms": 415,
        "bonds": ((84, 85), (320, 321), (362, 363)),
    },
    {
        "pid": "dbaasps_5852",
        "charge": 13,
        "natoms": 437,
        "bonds": ((175, 177), (179, 180), (358, 359)),
    },
)

NORMAL = re.compile(r"normal termination of xtb", re.I)
CONVERGED = re.compile(
    r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED", re.I
)
BAD = re.compile(
    r"abnormal termination of xtb|"
    r"geometry optimization did not converge|"
    r"self consistent charge iterator did not converge|"
    r"scf (?:is )?not converged|"
    r"internal rational function error",
    re.I,
)
CONSTRAINT = re.compile(
    r"constraining bond\s+(\d+)\s+(\d+)\s+to", re.I
)


def save(path, data):
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(
        json.dumps(data, indent=2, default=str) + "\n"
    )
    tmp.replace(path)


def chemistry_qc(pid, xyz_path, top, elements, original, seq):
    actual, coords = read_xyz(xyz_path)
    if actual != elements:
        raise ValueError("Atom identity/order changed")

    if pid == "dbaasps_18704":
        return qc_18704(
            xyz_path, top, elements, original, seq
        )

    return check_candidate(
        top, elements, original, coords, len(seq)
    )


def get_context(case):
    pid = case["pid"]

    indices = [
        i for i, entry in enumerate(SOURCES)
        if entry[0] == pid
    ]
    if len(indices) != 1:
        raise ValueError(f"Missing or duplicate source: {pid}")

    actual_pid, meta, top, elements, original, _ = (
        load_context(indices[0])
    )

    if actual_pid != pid:
        raise ValueError("Context mismatch")

    if int(meta["charge"]) != case["charge"]:
        raise ValueError("Charge mismatch")

    if len(elements) != case["natoms"]:
        raise ValueError("Atom count mismatch")

    source = (
        BASE / "amd9_non_scc_recovery_v1"
        / pid / "preopt_gfnff/xtbopt.xyz"
    )

    if pid == "dbaasps_18704":
        plan = json.loads(
            (
                ART / "amd18704_proton_recovery_plan_v1.json"
            ).read_text()
        )
        expected_hash = plan["task"]["source_sha256"]
    else:
        plan = json.loads(
            (
                ART / "amd5_gfn2_electronic_restart_plan_v1.json"
            ).read_text()
        )
        matches = [
            x for x in plan["tasks"]
            if x["peptide_id"] == pid
        ]
        if len(matches) != 1:
            raise ValueError("Frozen task mismatch")
        expected_hash = matches[0]["source_sha256"]

    if sha(source) != expected_hash:
        raise ValueError("Source SHA256 mismatch")

    source_elements, coords = read_xyz(source)
    if source_elements != elements:
        raise ValueError("Source atom order mismatch")

    atoms = list(top.atoms())
    edges = {
        frozenset((a.index + 1, b.index + 1))
        for a, b in top.bonds()
    }

    for a, b in case["bonds"]:
        if frozenset((a, b)) not in edges:
            raise ValueError(f"Not a bonded pair: {a}-{b}")

        symbols = {
            atoms[a-1].element.symbol,
            atoms[b-1].element.symbol,
        }
        if symbols != {"N", "H"}:
            raise ValueError(f"Not an N-H bond: {a}-{b}")

        d = float(
            np.linalg.norm(coords[a-1] - coords[b-1])
        )
        if not 0.85 <= d <= 1.35:
            raise ValueError(
                f"Source N-H distance invalid: "
                f"{a}-{b} = {d:.4f} A"
            )

    source_metrics = chemistry_qc(
        pid, source, top, elements,
        original, meta["sequence"]
    )

    return meta, top, elements, original, source, source_metrics


def run_step(folder, source, case, constrained):
    folder.mkdir(parents=True, exist_ok=False)
    shutil.copy2(source, folder / "input.xyz")

    control = (
        "$scc\n"
        " maxiterations=2000\n"
        " broydamp=0.2\n"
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

    restart_source = None
    if constrained and case["pid"] == "dbaasps_5852":
        old = (
            BASE / "amd5_gfn2_electronic_restart_v1"
            / case["pid"]
        )
        report = json.loads((old / "result.json").read_text())
        previous = report["stages"]["gfn2_sp_300K_restart"]
        restart_source = old / "gfn2_sp_300K_restart/xtbrestart"

        if (
            previous["status"] != "PASS"
            or sha(old / "gfn2_sp_300K_restart/input.xyz") != sha(source)
            or sha(restart_source) != previous["output_restart_sha256"]
        ):
            raise ValueError("Old electronic restart failed validation")

        shutil.copy2(restart_source, folder / "xtbrestart")

    cmd = [
        str(XTB), "input.xyz",
        "--gfn", "2",
        "--chrg", str(case["charge"]),
        "--uhf", "0",
        "--alpb", "water",
        "--parallel", str(
            int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
        ),
        "--etemp", "300",
        "--iterations", "2000",
        "--input", "xcontrol",
        "--opt", "loose",
        "--cycles", "3000",
        "--verbose",
        "--restart" if restart_source else "--norestart",
    ]

    (folder / "command.json").write_text(
        json.dumps(cmd, indent=2) + "\n"
    )

    timeout = 5 * 3600 if constrained else 17 * 3600
    rc = None
    timed_out = False
    start = time.monotonic()

    print(
        "RUN", case["pid"],
        folder.name,
        "constrained=", constrained,
        flush=True,
    )

    with (
        (folder / "xtb.out").open("x") as stdout,
        (folder / "xtb.err").open("x") as stderr,
    ):
        try:
            rc = subprocess.run(
                cmd,
                cwd=folder,
                stdout=stdout,
                stderr=stderr,
                timeout=timeout,
                check=False,
            ).returncode
        except subprocess.TimeoutExpired:
            timed_out = True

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
        frozenset(pair)
        for pair in case["bonds"]
    }

    constraints_confirmed = (
        expected.issubset(observed)
        if constrained else None
    )

    geometry = folder / "xtbopt.xyz"
    normal = bool(NORMAL.search(log))
    converged = bool(CONVERGED.search(log))
    negative = bool(BAD.search(log))

    ok = (
        rc == 0
        and not timed_out
        and normal
        and converged
        and not negative
        and geometry.is_file()
        and (not constrained or constraints_confirmed)
    )

    record = {
        "status": (
            "PASS" if ok
            else "TIMEOUT" if timed_out
            else "REVIEW"
        ),
        "return_code": rc,
        "timed_out": timed_out,
        "normal_termination": normal,
        "geometry_converged": converged,
        "negative_markers": negative,
        "constrained": constrained,
        "constraints_confirmed": constraints_confirmed,
        "elapsed_sec": round(time.monotonic() - start, 2),
        "input_sha256": sha(folder / "input.xyz"),
        "chemistry_qc": "NOT_CHECKED",
    }

    if geometry.is_file():
        record["optimized_sha256"] = sha(geometry)

    return record


def run(index):
    if index not in (0, 1):
        raise ValueError("Only indices 0 and 1 are valid")

    if not os.environ.get("SLURM_JOB_ID"):
        raise ValueError("Run using sbatch")

    case = CASES[index]
    pid = case["pid"]

    meta, top, elements, original, source, source_qc = (
        get_context(case)
    )

    folder = (
        DEST / pid
        / f"job_{os.environ['SLURM_JOB_ID']}"
    )
    folder.mkdir(parents=True, exist_ok=False)

    report = {
        "peptide_id": pid,
        "charge": case["charge"],
        "natoms": case["natoms"],
        "source": str(source),
        "source_sha256": sha(source),
        "source_chemistry_qc": source_qc,
        "status": "STARTED",
        "stages": {},
        "independent_qc_required": True,
        "final_must_be_unconstrained": True,
    }

    report_path = folder / "result.json"
    save(report_path, report)

    stages = (
        ("constrained_gfn2_300K", source, True),
        (
            "unconstrained_gfn2_300K",
            folder / "constrained_gfn2_300K/xtbopt.xyz",
            False,
        ),
    )

    for name, input_xyz, constrained in stages:
        stage_folder = folder / name

        record = run_step(
            stage_folder, input_xyz, case, constrained
        )

        xyz = stage_folder / "xtbopt.xyz"

        if record["status"] == "PASS":
            try:
                metrics = chemistry_qc(
                    pid, xyz, top, elements,
                    original, meta["sequence"]
                )
                record["chemistry_qc"] = "PASS"
                record["chemistry_metrics"] = metrics
            except Exception as exc:
                record["chemistry_qc"] = "REVIEW"
                record["chemistry_reason"] = str(exc)

        report["stages"][name] = record
        save(report_path, report)

        print(
            "STAGE", pid, name,
            record["status"],
            "QC=", record["chemistry_qc"],
            flush=True,
        )

        if (
            record["status"] != "PASS"
            or record["chemistry_qc"] != "PASS"
        ):
            report["status"] = "NOT_FINAL_QM_RESULT"
            save(report_path, report)
            print("FINAL_RESULT", pid, report["status"])
            return 3

    final = (
        folder / "unconstrained_gfn2_300K/xtbopt.xyz"
    )

    report.update({
        "status": "XTB_CONVERGED_QC_PASS",
        "selected_arm": "unconstrained_gfn2_300K",
        "selected_final": str(final),
        "selected_final_sha256": sha(final),
        "constraints_removed_for_final": True,
    })

    save(report_path, report)
    print(
        "FINAL_RESULT", pid,
        "XTB_CONVERGED_QC_PASS",
        flush=True,
    )

    return 0


if __name__ == "__main__":
    try:
        if len(sys.argv) != 2:
            raise ValueError("Usage: --preflight | INDEX")

        if sys.argv[1] == "--preflight":
            if not XTB.is_file():
                raise FileNotFoundError(XTB)

            for i, case in enumerate(CASES):
                data = get_context(case)
                print(
                    f"READY index={i} "
                    f"peptide={case['pid']} "
                    f"charge={case['charge']:+d} "
                    f"atoms={case['natoms']} "
                    f"N-H constraints={case['bonds']}",
                    flush=True,
                )
            print("PROTON_RETENTION_PREFLIGHT_PASS")

        else:
            sys.exit(run(int(sys.argv[1])))

    except Exception as exc:
        print(
            f"FATAL {type(exc).__name__}: {exc}",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(2)
