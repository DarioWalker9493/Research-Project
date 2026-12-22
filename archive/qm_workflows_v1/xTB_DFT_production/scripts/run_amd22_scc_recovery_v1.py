#!/usr/bin/env python3
"""SCC restart of the 22 AMD-only peptides passing topology audit v2.

Only validated best_gnorm candidates are used.
Existing outputs are never overwritten.
Results require subsequent independent chemical QC.
"""

import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

from audit_amd28_restart_topology_v2 import (
    build_topology,
    check_candidate,
    read_xyz,
)

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

QC = ART / "amd28_restart_topology_qc_v2.csv"
CANDIDATES = ART / "amd28_xtb_trajectory_candidates_v1.csv"
REMAINING = ART / "msa_free_remaining_recovery_v1.csv"

DEST = ROOT / (
    "data/qm/msa_free/xtb_recovery/"
    "amd22_scc_trajectory_v1"
)

XTB = Path(
    "/data/users/dwalker/conda-envs/research-project/bin/xtb"
)

QC_SHA = (
    "a0948b2f5ff193827357451576a81a3349df7d929fa97f41a3da0980c8d86c10"
)
CAND_SHA = (
    "48ad539dab050ce4808b21ebb695fc1e5f38a86b899e5cbb70052d7ec022d8f7"
)

SIX = {
    "dbaasps_11277",
    "dbaasps_12018",
    "dbaasps_12116",
    "dbaasps_12282",
    "dbaasps_16422",
    "dbaasps_370",
}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(
            lambda: f.read(1024 * 1024), b""
        ):
            h.update(chunk)
    return h.hexdigest()


def rows(path):
    with path.open(
        newline="", encoding="utf-8"
    ) as f:
        return list(csv.DictReader(f))


def cohort():
    if (
        sha(QC) != QC_SHA
        or sha(CANDIDATES) != CAND_SHA
    ):
        raise ValueError(
            "Audited source manifest checksum changed"
        )

    qcs = rows(QC)
    candidates = rows(CANDIDATES)
    remaining = rows(REMAINING)

    if (
        len(qcs) != 56
        or len(candidates) != 56
        or len(remaining) != 141
    ):
        raise ValueError(
            "Unexpected manifest row counts"
        )

    all_amd = {
        r["peptide_id"]: r
        for r in remaining
        if r["group"] == "amd_only"
    }

    if len(all_amd) != 28:
        raise ValueError(
            "Unexpected AMD-only cohort"
        )

    distribution = Counter(
        r["peptide_id"] for r in qcs
    )

    if distribution != Counter({
        pid: 2 for pid in all_amd
    }):
        raise ValueError(
            "Unexpected QC candidate distribution"
        )

    passes = [
        r for r in qcs
        if r["status"] == "PASS"
    ]

    passing_ids = {
        r["peptide_id"] for r in passes
    }

    if (
        len(passes) != 22
        or len(passing_ids) != 22
        or any(
            r["candidate"] != "best_gnorm"
            for r in passes
        )
        or set(all_amd) - passing_ids != SIX
    ):
        raise ValueError(
            "QC PASS cohort changed"
        )

    by_key = {
        (r["peptide_id"], r["candidate"]): r
        for r in candidates
    }

    if len(by_key) != 56:
        raise ValueError(
            "Duplicate candidate record"
        )

    selected = sorted(
        passes,
        key=lambda r: r["peptide_id"],
    )

    return [
        (
            qc,
            by_key[(qc["peptide_id"], "best_gnorm")],
            all_amd[qc["peptide_id"]],
        )
        for qc in selected
    ]


def save(path, data):
    temporary = path.with_name(
        path.name + ".tmp"
    )

    temporary.write_text(
        json.dumps(data, indent=2) + "\n",
        encoding="utf-8",
    )

    temporary.replace(path)


def run_xtb(stage, source, charge, threads, optimize):
    stage.mkdir(exist_ok=False)

    input_xyz = stage / "input.xyz"
    shutil.copyfile(source, input_xyz)

    control = stage / "xcontrol"

    control.write_text(
        "$scc\n"
        " maxiterations=1000\n"
        " broydamp=0.2\n"
        "$end\n",
        encoding="utf-8",
    )

    command = [
        str(XTB),
        "input.xyz",
        "--gfn", "2",
        "--chrg", str(charge),
        "--uhf", "0",
        "--alpb", "water",
        "--etemp", "300",
        "--input", "xcontrol",
        "--parallel", str(threads),
    ]

    if optimize:
        command.extend([
            "--opt", "tight",
            "--cycles", "3000",
        ])
    else:
        command.append("--scc")

    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = str(threads)
    environment["OPENBLAS_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"

    stdout = stage / "xtb.out"
    stderr = stage / "xtb.err"

    (stage / "command.json").write_text(
        json.dumps(command, indent=2) + "\n"
    )

    with stdout.open("x") as so, stderr.open("x") as se:
        process = subprocess.run(
            command,
            cwd=stage,
            env=environment,
            stdout=so,
            stderr=se,
            timeout=(
                20 * 3600 if optimize
                else 2 * 3600
            ),
            check=False,
        )

    output = stdout.read_text(errors="replace")

    if (
        process.returncode != 0
        or not re.search(
            r"normal termination of xtb",
            output,
            re.I,
        )
    ):
        raise RuntimeError(
            f"xTB {'OPT' if optimize else 'SP'} failed: "
            f"exit={process.returncode}"
        )

    if optimize and not re.search(
        r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
        output,
        re.I,
    ):
        raise RuntimeError(
            "xTB did not confirm geometry convergence"
        )

    return {
        "return_code": process.returncode,
        "input_sha256": sha(input_xyz),
        "stdout_sha256": sha(stdout),
        "stderr_sha256": sha(stderr),
        "command": command,
    }


def run(index):
    selected = cohort()

    if not 0 <= index < len(selected):
        raise ValueError(
            f"Array index must be 0..{len(selected)-1}"
        )

    qc, source, metadata = selected[index]

    pid = qc["peptide_id"]
    sequence = metadata["sequence"]
    charge = int(metadata["charge"])

    if (
        int(metadata["multiplicity"]) != 1
        or int(source["multiplicity"]) != 1
        or int(source["charge"]) != charge
        or qc["candidate_sha256"]
           != source["candidate_sha256"]
    ):
        raise ValueError(
            "Charge, spin or candidate mismatch"
        )

    original_path = Path(source["source_xyz"])
    trajectory_path = Path(source["trajectory"])
    candidate_path = Path(source["candidate_xyz"])

    raw_path = ROOT / (
        "data/raw/dbaasp/peptides/"
        f"{pid.upper()}.json"
    )

    provenance = (
        (original_path, source["source_sha256"]),
        (trajectory_path, source["trajectory_sha256"]),
        (candidate_path, source["candidate_sha256"]),
        (raw_path, source["source_dbaasp_sha256"]),
    )

    for path, checksum in provenance:
        if sha(path) != checksum:
            raise ValueError(
                f"Source checksum mismatch: {path}"
            )

    topology, elements, original = build_topology(
        pid, sequence
    )

    candidate_elements, coordinates = read_xyz(
        candidate_path
    )

    if (
        candidate_elements != elements
        or len(coordinates) != int(source["natoms"])
    ):
        raise ValueError(
            "Restart atom mapping mismatch"
        )

    # Recheck actual chemical topology before calculations.
    check_candidate(
        topology,
        elements,
        original,
        coordinates,
        len(sequence),
    )

    if not XTB.is_file():
        raise FileNotFoundError(XTB)

    output = DEST / pid
    output.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    output.mkdir(exist_ok=False)

    report = {
        "peptide_id": pid,
        "sequence": sequence,
        "charge": charge,
        "multiplicity": 1,
        "candidate": "best_gnorm",
        "source_sha256": sha(candidate_path),
        "status": "STARTED",
        "attempts": [],
        "independent_qc_complete": False,
    }

    save(output / "selection.json", report)

    print(
        f"INDEX {index}: {pid} "
        f"charge={charge:+d} "
        f"atoms={len(coordinates)}",
        flush=True,
    )

    threads = int(
        os.environ.get("SLURM_CPUS_PER_TASK", "4")
    )

    try:
        for name, optimize in (
            ("singlepoint", False),
            ("optimization", True),
        ):
            stage = output / name

            try:
                result = run_xtb(
                    stage,
                    candidate_path,
                    charge,
                    threads,
                    optimize,
                )

                report["attempts"].append({
                    "stage": name,
                    "status": "PASS",
                    **result,
                })

                save(output / "selection.json", report)

                print(
                    f"{pid} {name}: PASS",
                    flush=True,
                )

            except Exception as exc:
                report["attempts"].append({
                    "stage": name,
                    "status": "FAIL",
                    "reason": str(exc),
                })
                raise

        optimized = output / "optimization/xtbopt.xyz"

        result_elements, final_coords = read_xyz(
            optimized
        )

        if (
            result_elements != elements
            or final_coords.shape != coordinates.shape
        ):
            raise ValueError(
                "Optimized atom mapping mismatch"
            )

        report["optimized_xyz_sha256"] = sha(
            optimized
        )

        try:
            metrics = check_candidate(
                topology,
                elements,
                original,
                final_coords,
                len(sequence),
            )

        except Exception as exc:
            report["status"] = (
                "XTB_CONVERGED_CHEMISTRY_QC_REVIEW"
            )
            report["qc_reason"] = str(exc)

            save(output / "selection.json", report)

            print(
                f"{pid}: xTB CONVERGED; "
                f"CHEMISTRY QC REVIEW: {exc}",
                flush=True,
            )

            return 3

        report["preliminary_geometry_metrics"] = metrics
        report["status"] = (
            "XTB_CONVERGED_PRELIM_GEOMETRY_QC_PASS"
        )

        save(output / "selection.json", report)

        (
            output / "XTB_CONVERGED_PRELIM_QC_PASS"
        ).touch()

        print(
            f"{pid}: XTB CONVERGED + "
            "PRELIMINARY CHEMISTRY QC PASS",
            flush=True,
        )

        return 0

    except Exception as exc:
        report["status"] = "FAILED"
        report["error"] = str(exc)

        save(output / "selection.json", report)

        print(
            f"{pid}: FAILED: {exc}",
            file=sys.stderr,
            flush=True,
        )

        return 2


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(
            "Usage: run_amd22_scc_recovery_v1.py ARRAY_INDEX"
        )

    sys.exit(run(int(sys.argv[1])))
