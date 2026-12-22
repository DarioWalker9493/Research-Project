#!/usr/bin/env python3
"""GFN2 FIRE recovery with temporary ARG5 N-H restraint."""

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

from run_amd5_gfn2_restart_v1 import context, XTB
from audit_amd28_restart_topology_v2 import (
    read_xyz, check_candidate, sha
)

PID = "dbaasps_10648"
ROOT = Path("/data/users/dwalker/Research-Project")
DEST = ROOT / (
    "data/qm/msa_free/xtb_recovery/"
    "amd10648_fire_nh_v1"
)

N, H, CD = 77, 78, 156  # Zero-based indices


def source_context():
    meta, top, elements, original, source, qc, *_ = (
        context(PID)
    )

    atoms = list(top.atoms())

    assert len(atoms) == 481
    assert int(meta["charge"]) == 14

    assert atoms[N].name == "N"
    assert atoms[N].residue.name == "ARG"
    assert atoms[N].residue.index == 4

    assert atoms[H].name == "H"
    assert atoms[H].residue.index == 4

    assert atoms[CD].name == "CD"
    assert atoms[CD].residue.name == "LYS"
    assert atoms[CD].residue.index == 7

    neighbors = [
        b if a.index == CD else a
        for a, b in top.bonds()
        if CD in (a.index, b.index)
    ]

    assert len(neighbors) == 4
    assert sum(
        a.element.symbol == "H" for a in neighbors
    ) == 2

    symbols, coords = read_xyz(source)
    assert symbols == elements

    metrics = check_candidate(
        top, elements, original,
        coords, len(meta["sequence"])
    )

    nh = float(np.linalg.norm(coords[N] - coords[H]))
    hc = float(np.linalg.norm(coords[H] - coords[CD]))

    print(
        f"SOURCE_PASS {PID} "
        f"atoms={len(elements)} charge=+14"
    )
    print(f"SOURCE_NH={nh:.4f} A")
    print(f"SOURCE_H_CD={hc:.4f} A")
    print("SOURCE_SHA256:", sha(source))
    print("LYS8_CD_BONDED_NEIGHBORS:",
          [(a.name, a.element.symbol) for a in neighbors])

    if nh > 1.20 or hc < 1.50:
        raise ValueError(
            "Source geometry already suspicious: "
            "select a different starting conformer"
        )

    return meta, top, elements, original, source, metrics


def save(path, report):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(report, indent=2) + "\n")
    tmp.replace(path)


def stage(out, name, source, charge, constrained,
          top, elements, original, sequence):

    folder = out / name
    folder.mkdir(exist_ok=False)
    shutil.copy2(source, folder / "input.xyz")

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
            " distance: 78, 79, 1.03\n"
            "$end\n"
        )

    (folder / "xcontrol").write_text(control)

    cmd = [
        str(XTB), "input.xyz",
        "--gfn", "2",
        "--chrg", str(charge),
        "--uhf", "0",
        "--alpb", "water",
        "--parallel",
        os.environ.get("SLURM_CPUS_PER_TASK", "4"),
        "--etemp", "300",
        "--iterations", "2000",
        "--input", "xcontrol",
        "--norestart",
        "--opt", "loose",
        "--cycles", "200",
    ]

    (folder / "command.json").write_text(
        json.dumps(cmd, indent=2) + "\n"
    )

    print("RUNNING:", name, flush=True)

    timed_out = False
    rc = None

    with (
        (folder / "xtb.out").open("x") as stdout,
        (folder / "xtb.err").open("x") as stderr
    ):
        try:
            rc = subprocess.run(
                cmd,
                cwd=folder,
                stdout=stdout,
                stderr=stderr,
                timeout=2 * 3600,
                check=False
            ).returncode
        except subprocess.TimeoutExpired:
            timed_out = True

    log = (
        (folder / "xtb.out").read_text(errors="replace")
        + "\n"
        + (folder / "xtb.err").read_text(errors="replace")
    )

    normal = bool(re.search(
        r"^\s*normal termination of xtb\s*$",
        log, re.I | re.M
    ))

    converged = bool(re.search(
        r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
        log, re.I
    ))

    constraint_confirmed = (
        bool(re.search(
            r"constraining bond\s+78\s+79\b",
            log, re.I
        ))
        if constrained else None
    )

    record = {
        "return_code": rc,
        "timed_out": timed_out,
        "normal_termination": normal,
        "geometry_converged": converged,
        "constrained": constrained,
        "constraint_confirmed": constraint_confirmed,
        "chemistry_qc": "NOT_CHECKED",
        "input_sha256": sha(folder / "input.xyz"),
    }

    final = folder / "xtbopt.xyz"

    if final.is_file():
        try:
            symbols, coords = read_xyz(final)
            if symbols != elements:
                raise ValueError("Atom order changed")

            metrics = check_candidate(
                top, elements, original,
                coords, len(sequence)
            )

            nh = float(np.linalg.norm(
                coords[N] - coords[H]
            ))
            hc = float(np.linalg.norm(
                coords[H] - coords[CD]
            ))

            record["N_H_angstrom"] = nh
            record["H_CD_angstrom"] = hc
            record["chemistry_metrics"] = metrics
            record["final_xyz_sha256"] = sha(final)

            if nh > 1.35 or hc < 1.50:
                raise ValueError(
                    f"Suspicious ARG5-H geometry: "
                    f"N-H={nh:.3f}, H-CD={hc:.3f} A"
                )

            record["chemistry_qc"] = "PASS"

        except Exception as exc:
            record["chemistry_qc"] = "REVIEW"
            record["chemistry_reason"] = str(exc)

    negative = (
        (folder / "NOT_CONVERGED").exists()
        or bool(re.search(
            r"abnormal termination of xtb|"
            r"self consistent charge iterator did not converge",
            log, re.I
        ))
    )

    accepted = (
        rc == 0
        and not timed_out
        and normal
        and converged
        and not negative
        and record["chemistry_qc"] == "PASS"
        and (
            not constrained or constraint_confirmed
        )
    )

    record["status"] = (
        "STAGE_PASS" if accepted else "REVIEW"
    )

    print(
        name,
        "status=", record["status"],
        "qc=", record["chemistry_qc"],
        flush=True
    )

    return record


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in (
        "--preflight", "--run"
    ):
        raise ValueError("Use --preflight or --run")

    meta, top, elements, original, source, qc = (
        source_context()
    )

    if sys.argv[1] == "--preflight":
        print("AMD10648_FIRE_NH_PREFLIGHT_PASS")
        return 0

    job = os.environ.get("SLURM_JOB_ID")
    if not job:
        raise ValueError("Use sbatch")

    DEST.mkdir(parents=True, exist_ok=True)
    out = DEST / f"job_{job}"
    out.mkdir(exist_ok=False)

    report = {
        "peptide_id": PID,
        "source": str(source),
        "source_sha256": sha(source),
        "source_qc": qc,
        "status": "STARTED",
        "stages": {},
        "independent_qc_required": True,
    }
    result_path = out / "result.json"
    save(result_path, report)

    constrained_name = "constrained_fire"

    first = stage(
        out, constrained_name,
        source, int(meta["charge"]), True,
        top, elements, original, meta["sequence"]
    )

    report["stages"][constrained_name] = first
    save(result_path, report)

    if first["status"] != "STAGE_PASS":
        report["status"] = "CONSTRAINED_STAGE_REVIEW"
        save(result_path, report)
        return 3

    free_name = "unconstrained_fire"

    second = stage(
        out, free_name,
        out / constrained_name / "xtbopt.xyz",
        int(meta["charge"]), False,
        top, elements, original, meta["sequence"]
    )

    report["stages"][free_name] = second

    if second["status"] == "STAGE_PASS":
        report["status"] = (
            "UNCONSTRAINED_GFN2_QC_PASS_"
            "PENDING_INDEPENDENT_AUDIT"
        )
        report["selected_xyz"] = str(
            out / free_name / "xtbopt.xyz"
        )
    else:
        report["status"] = "NOT_FINAL_QM_RESULT"

    save(result_path, report)
    print("FINAL:", report["status"], flush=True)
    return 0 if second["status"] == "STAGE_PASS" else 3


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
