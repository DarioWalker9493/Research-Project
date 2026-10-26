#!/usr/bin/env python3
"""Resume AMD22 after successful v1 singlepoints.

Preserves v1, validates previous SP results, runs optimization
from the identical audited geometry in a new output directory.
"""

import csv
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import run_amd22_scc_recovery_v1 as old

ROOT = old.ROOT
DEST = ROOT / (
    "data/qm/msa_free/xtb_recovery/"
    "amd22_scc_opt_resume_v2"
)

GNN = ROOT / "artifacts/alphafold3/af3_final_qc_manifest.csv"


def validate(index):
    qc, source, meta = old.cohort()[index]
    pid = qc["peptide_id"]
    candidate = Path(source["candidate_xyz"])

    # Confirm original GNN eligibility.
    with GNN.open(newline="") as f:
        matches = [
            r for r in csv.DictReader(f)
            if r["dbaasp_id"].lower() == pid
        ]

    if len(matches) != 1:
        raise ValueError(f"GNN ID mismatch: {pid}")

    if matches[0]["gnn_screen_status"] != "SCREEN_PASS":
        raise ValueError(f"Not GNN SCREEN_PASS: {pid}")

    # Verify historical singlepoint.
    sp = old.DEST / pid / "singlepoint"
    stdout = (sp / "xtb.out").read_text(errors="replace")
    stderr = (sp / "xtb.err").read_text(errors="replace")

    if (
        old.sha(candidate) != source["candidate_sha256"]
        or old.sha(sp / "input.xyz") != source["candidate_sha256"]
    ):
        raise ValueError(f"SP input provenance mismatch: {pid}")

    if not (
        re.search(r"normal termination of xtb", stderr, re.I)
        and re.search(r"finished run on", stdout, re.I)
        and re.search(r"TOTAL ENERGY\s+[+-]?\d", stdout, re.I)
    ):
        raise ValueError(f"SP success not confirmed: {pid}")

    charge_match = re.search(
        r"program call[^\n]*--chrg\s+([+-]?\d+)",
        stdout,
        re.I,
    )

    if not charge_match or int(charge_match.group(1)) != int(meta["charge"]):
        raise ValueError(f"SP charge mismatch: {pid}")

    if int(meta["multiplicity"]) != 1:
        raise ValueError(f"Unexpected multiplicity: {pid}")

    topology, elements, original = old.build_topology(
        pid, meta["sequence"]
    )

    actual_elements, coords = old.read_xyz(candidate)

    if actual_elements != elements:
        raise ValueError(f"Atom mapping mismatch: {pid}")

    old.check_candidate(
        topology, elements, original, coords, len(meta["sequence"])
    )

    return pid, candidate, meta, topology, elements, original


def write_json(path, data):
    temp = path.with_suffix(".json.tmp")
    temp.write_text(json.dumps(data, indent=2) + "\n")
    temp.replace(path)


def run(index):
    pid, candidate, meta, topology, elements, original = validate(index)

    outdir = DEST / pid
    outdir.parent.mkdir(parents=True, exist_ok=True)
    outdir.mkdir(exist_ok=False)

    stage = outdir / "optimization"
    stage.mkdir()

    opt_level = os.environ.get(
        "AMD_RECOVERY_OPT_LEVEL", "tight"
    )
    if opt_level not in ("tight", "loose"):
        raise ValueError("Invalid optimization level")

    scc_iterations = (
        2000 if opt_level == "loose" else 1000
    )
    geom_cycles = (
        5000 if opt_level == "loose" else 3000
    )

    input_xyz = stage / "input.xyz"
    shutil.copyfile(candidate, input_xyz)

    (stage / "xcontrol").write_text(
        "$scc\n"
        f" maxiterations={scc_iterations}\n"
        " broydamp=0.2\n"
        "$end\n"
    )

    threads = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))

    command = [
        str(old.XTB),
        "input.xyz",
        "--gfn", "2",
        "--chrg", str(meta["charge"]),
        "--uhf", "0",
        "--alpb", "water",
        "--etemp", "300",
        "--input", "xcontrol",
        "--parallel", str(threads),
        "--opt", opt_level,
        "--iterations", str(scc_iterations),
        "--cycles", str(geom_cycles),
    ]

    env = os.environ.copy()
    env.update({
        "OMP_NUM_THREADS": str(threads),
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
    })

    report = {
        "peptide_id": pid,
        "charge": int(meta["charge"]),
        "multiplicity": 1,
        "source_candidate_sha256": old.sha(candidate),
        "prior_singlepoint": str(old.DEST / pid / "singlepoint"),
        "prior_singlepoint_stdout_sha256":
            old.sha(old.DEST / pid / "singlepoint/xtb.out"),
        "prior_singlepoint_stderr_sha256":
            old.sha(old.DEST / pid / "singlepoint/xtb.err"),
        "command": command,
        "status": "STARTED",
        "independent_qc_complete": False,
    }

    write_json(outdir / "selection.json", report)

    print(f"OPTIMIZING {pid} charge={meta['charge']}", flush=True)

    try:
        with (
            (stage / "xtb.out").open("x") as so,
            (stage / "xtb.err").open("x") as se,
        ):
            process = subprocess.run(
                command,
                cwd=stage,
                env=env,
                stdout=so,
                stderr=se,
                timeout=(23 * 3600 + 30 * 60) if opt_level == "loose" else 20 * 3600,
                check=False,
            )

        stdout = (stage / "xtb.out").read_text(errors="replace")
        stderr = (stage / "xtb.err").read_text(errors="replace")
        combined = stdout + "\n" + stderr

        report["return_code"] = process.returncode
        report["xtb_stdout_sha256"] = old.sha(stage / "xtb.out")
        report["xtb_stderr_sha256"] = old.sha(stage / "xtb.err")

        if process.returncode != 0:
            raise RuntimeError(f"xTB exit={process.returncode}")

        if not re.search(
            r"normal termination of xtb", combined, re.I
        ):
            raise RuntimeError("xTB normal termination not confirmed")

        optimized = stage / "xtbopt.xyz"

        if not optimized.is_file():
            raise RuntimeError("Missing xtbopt.xyz")

        result_elements, coords = old.read_xyz(optimized)

        if result_elements != elements:
            raise RuntimeError("Final atom order mismatch")

        report["optimized_xyz_sha256"] = old.sha(optimized)

        if not re.search(
            r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
            combined,
            re.I,
        ):
            report["status"] = "CONVERGENCE_NOT_CONFIRMED"
            write_json(outdir / "selection.json", report)
            return 3

        try:
            metrics = old.check_candidate(
                topology,
                elements,
                original,
                coords,
                len(meta["sequence"]),
            )
        except Exception as exc:
            report["status"] = "CONVERGED_CHEMISTRY_REVIEW"
            report["qc_reason"] = str(exc)
            write_json(outdir / "selection.json", report)
            print(f"{pid}: CHEMISTRY REVIEW: {exc}", flush=True)
            return 3

        report["preliminary_geometry_metrics"] = metrics
        report["status"] = "CONVERGED_PRELIM_QC_PASS"
        write_json(outdir / "selection.json", report)

        (outdir / "XTB_CONVERGED_PRELIM_QC_PASS").touch()

        print(f"{pid}: CONVERGED + PRELIM QC PASS", flush=True)
        return 0

    except Exception as exc:
        report["status"] = "FAILED"
        report["error"] = str(exc)
        write_json(outdir / "selection.json", report)
        print(f"{pid}: FAILED: {exc}", file=sys.stderr, flush=True)
        return 2


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: run_amd22_opt_resume_v2.py ARRAY_INDEX")
    sys.exit(run(int(sys.argv[1])))
