#!/usr/bin/env python3

"""Run one manifest-defined DFT single point in local scratch."""

import csv
import hashlib
import json
import math
import os
import re
import shutil
import signal
import subprocess
import tempfile
import time

from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]

MANIFEST = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "dft_production_manifest.csv"
)

ORCA = Path(
    "/data/users/dwalker/software/orca/"
    "orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg/orca"
)

OUTPUT = ROOT / "dataset/dft/outputs"


def need(condition, message):

    if not condition:
        raise RuntimeError(message)


def sha(path):

    h = hashlib.sha256()

    with path.open("rb") as f:

        for block in iter(
            lambda: f.read(1024 * 1024), b""
        ):
            h.update(block)

    return h.hexdigest()


def load_task():

    checksum = MANIFEST.with_suffix(".sha256")

    need(
        checksum.read_text().split()
        == [sha(MANIFEST), MANIFEST.name],
        "DFT manifest checksum mismatch",
    )

    with MANIFEST.open(newline="") as f:
        rows = list(csv.DictReader(f))

    task = int(os.environ["SLURM_ARRAY_TASK_ID"])

    need(len(rows) == 8982, "Population mismatch")

    row = rows[task]

    need(
        int(row["task_id"]) == task,
        "Array task mismatch",
    )

    need(
        sha(ROOT / "dataset/xtb/manifest.csv")
        == row["xtb_manifest_sha256"],
        "Parent xTB manifest changed",
    )

    return row



def apply_ml_recovery(row):

    manifest = MANIFEST.parent / "dft_ml_recovery_v1.csv"

    need(
        manifest.with_suffix(".sha256").read_text().split()
        == [sha(manifest), manifest.name],
        "ML recovery manifest checksum mismatch",
    )

    with manifest.open(newline="") as f:
        records = list(csv.DictReader(f))

    need(
        len(records) == 53
        and len({r["task_id"] for r in records}) == 53,
        "ML recovery population mismatch",
    )

    matches = [
        r for r in records
        if r["task_id"] == row["task_id"]
    ]

    need(len(matches) == 1, "Invalid ML recovery task")

    retry = matches[0]

    need(
        row["tier"] in {"M", "L"}
        and retry["tier"] == row["tier"]
        and retry["peptide_id"] == row["peptide_id"]
        and retry["input_sha256"] == row["input_sha256"]
        and retry["production_manifest_sha256"] == sha(MANIFEST),
        "ML recovery provenance mismatch",
    )

    attempt = ROOT / retry["previous_attempt"]
    evidence = ROOT / retry["previous_evidence"]

    need(
        attempt.parent == OUTPUT / row["peptide_id"],
        "Unexpected previous attempt path",
    )

    need(
        sha(evidence) == retry["previous_evidence_sha256"],
        "Previous evidence changed",
    )

    need(
        sha(attempt / "input.xyz") == row["input_sha256"],
        "Previous geometry mismatch",
    )

    restart_mode = retry["restart_mode"]

    if restart_mode == "GBW_MOREAD":

        need(
            evidence == attempt / "result.json",
            "Unexpected previous result path",
        )

        previous = json.loads(evidence.read_text())

        need(
            previous["status"] == "DFT_SP_REVIEW"
            and previous["error"] == "INTERNAL_TIMEOUT"
            and (attempt / "_DFT_REVIEW").is_file(),
            "Previous attempt not eligible",
        )

        need(
            retry["restart_gbw_sha256"]
            == previous["output_sha256"]["orca.gbw"],
            "Restart checksum provenance mismatch",
        )

    else:

        need(
            restart_mode == "ORIGINAL_XTB_GEOMETRY"
            and row["task_id"] == "6817"
            and retry["previous_error"] == "GBW_COPY_MISMATCH"
            and not retry["restart_gbw_sha256"],
            "Unexpected fresh-start recovery",
        )

    resources = {
        "mpi_ranks": "16",
        "memory_gib": "96",
        "maxcore_mb": "4608",
        "walltime": "16:00:00",
    }

    need(
        all(retry[k] == v for k, v in resources.items()),
        "Unexpected ML recovery resources",
    )

    effective = dict(row)

    effective["original_production_resources"] = {
        k: row[k] for k in resources
    }

    effective.update(resources)

    effective.update({
        "recovery_mode": "ML_RECOVERY_V1",
        "recovery_manifest_sha256": sha(manifest),
        "previous_attempt": retry["previous_attempt"],
        "previous_evidence": retry["previous_evidence"],
        "previous_evidence_sha256": retry["previous_evidence_sha256"],
        "previous_error": retry["previous_error"],
        "restart_mode": restart_mode,
        "restart_gbw_sha256": retry["restart_gbw_sha256"],
    })

    return effective


def apply_recovery(row):

    mode = os.environ.get("DFT_RECOVERY_MODE", "NONE")

    if mode == "NONE":
        return row

    if mode == "ML_RECOVERY_V1":
        return apply_ml_recovery(row)

    if mode == "XL_TIMEOUT_RECOVERY_V2":

        from prepare_dft_xl_recovery_v2 import (
            apply_xl_recovery_v2,
        )

        return apply_xl_recovery_v2(
            row, ROOT, MANIFEST, OUTPUT, sha, need
        )

    if mode == "XXL_MAXCORE_RECOVERY_V2":

        from prepare_dft_xxl_recovery_v2 import (
            apply_xxl_recovery_v2,
        )

        return apply_xxl_recovery_v2(
            row, ROOT, MANIFEST, OUTPUT, sha, need
        )

    if mode == "XL_XXL_RECOVERY_V1":

        from prepare_dft_xl_xxl_recovery import (
            apply_xl_xxl_recovery,
        )

        return apply_xl_xxl_recovery(
            row, ROOT, MANIFEST, OUTPUT, sha, need
        )

    need(
        mode == "S_TIMEOUT_V1",
        f"Unknown recovery mode: {mode}",
    )

    manifest = MANIFEST.parent / "dft_s_recovery_v1.csv"

    checksum = manifest.with_suffix(".sha256")

    need(
        checksum.read_text().split()
        == [sha(manifest), manifest.name],
        "Recovery manifest checksum mismatch",
    )

    with manifest.open(newline="") as f:

        records = list(csv.DictReader(f))

    need(
        len(records) == 59,
        "Recovery population mismatch",
    )

    matches = [
        r for r in records
        if r["task_id"] == row["task_id"]
    ]

    need(
        len(matches) == 1,
        "Task is not uniquely present in recovery manifest",
    )

    retry = matches[0]

    need(
        row["tier"] == "S",
        "Recovery task outside S tier",
    )

    need(
        retry["peptide_id"] == row["peptide_id"]
        and retry["input_sha256"] == row["input_sha256"]
        and retry["production_manifest_sha256"] == sha(MANIFEST),
        "Recovery input provenance mismatch",
    )

    previous = ROOT / retry["previous_result"]

    need(
        sha(previous) == retry["previous_result_sha256"],
        "Previous calculation result changed",
    )

    result = json.loads(previous.read_text())

    need(
        result["status"] == "DFT_SP_REVIEW"
        and result["error"] == "INTERNAL_TIMEOUT"
        and result["peptide_id"] == row["peptide_id"],
        "Previous calculation not eligible for timeout recovery",
    )

    need(
        (previous.parent / "_DFT_REVIEW").is_file(),
        "Previous REVIEW marker missing",
    )

    need(
        retry["restart_mode"] == "ORIGINAL_XTB_GEOMETRY",
        "Unsupported recovery geometry source",
    )

    need(
        retry["mpi_ranks"] == "16"
        and retry["memory_gib"] == "64"
        and retry["maxcore_mb"] == "3072"
        and retry["walltime"] == "04:00:00",
        "Unexpected S recovery resources",
    )

    effective = dict(row)

    resource_keys = (
        "mpi_ranks",
        "memory_gib",
        "maxcore_mb",
        "walltime",
    )

    effective["original_production_resources"] = {
        key: row[key] for key in resource_keys
    }

    for key in resource_keys:
        effective[key] = retry[key]

    effective.update({
        "recovery_mode": mode,
        "recovery_manifest_sha256": sha(manifest),
        "previous_result": retry["previous_result"],
        "previous_result_sha256": retry["previous_result_sha256"],
        "restart_mode": retry["restart_mode"],
    })

    return effective


def main():

    row = apply_recovery(load_task())

    pid = row["peptide_id"]

    need(
        re.fullmatch(r"DBAASP[NRS]_\d+", pid),
        "Invalid peptide ID",
    )

    ranks = int(row["mpi_ranks"])
    charge = int(row["charge"])
    mult = int(row["multiplicity"])
    atoms = int(row["atom_count"])
    maxcore = int(row["maxcore_mb"])

    need(
        int(os.environ["SLURM_NTASKS"]) == ranks,
        "MPI allocation mismatch",
    )

    need(
        int(os.environ["SLURM_MEM_PER_NODE"])
        >= int(row["memory_gib"]) * 1024,
        "Memory allocation mismatch",
    )

    need(
        row["method"] == "r2SCAN-3c"
        and row["solvent"] == "CPCM(Water)"
        and row["scf"] == "TightSCF"
        and row["calculation"] == "SINGLE_POINT",
        "Unexpected calculation protocol",
    )

    source = ROOT / row["input_xyz"]

    need(
        sha(source) == row["input_sha256"],
        "Input geometry checksum mismatch",
    )

    with source.open() as f:

        need(
            int(f.readline().strip()) == atoms,
            "Atom count mismatch",
        )

    scratch = Path(os.environ["SCRATCH"]).resolve()

    need(
        scratch.is_dir()
        and Path("/scratch") in scratch.parents,
        "Local job scratch unavailable",
    )

    need(
        shutil.disk_usage(scratch).free >= 20 * 1024**3,
        "Insufficient local scratch",
    )

    need(ORCA.is_file(), "ORCA unavailable")

    parent = OUTPUT / pid

    parent.mkdir(parents=True, exist_ok=True)

    need(
        not any(parent.glob("*/_DFT_COMPLETE")),
        "Successful calculation already exists",
    )

    attempt = parent / (
        "attempt_" + os.environ["SLURM_JOB_ID"]
    )

    attempt.mkdir(exist_ok=False)

    work = Path(tempfile.mkdtemp(
        prefix=f"dft_{pid}_",
        dir=scratch,
    ))

    started = time.time()

    result = {
        **row,
        "job_id": os.environ["SLURM_JOB_ID"],
        "manifest_sha256": sha(MANIFEST),
        "runner_sha256": sha(Path(__file__)),
        "orca_version": "6.1.1",
        "status": "STARTED",
    }

    success = False

    try:

        shutil.copy2(source, work / "input.xyz")

        need(
            sha(work / "input.xyz") == row["input_sha256"],
            "Scratch input checksum mismatch",
        )

        keywords = "! r2SCAN-3c TightSCF CPCM(Water) SP"

        restart_directive = ""

        if row.get("restart_mode") == "GBW_MOREAD":

            restart_source = (
                ROOT / row["previous_attempt"] / "orca.gbw"
            )

            restart_destination = work / "restart.gbw"

            shutil.copy2(restart_source, restart_destination)

            need(
                sha(restart_destination) == row["restart_gbw_sha256"],
                "Restart GBW checksum mismatch",
            )

            keywords += " MORead"
            restart_directive = '%moinp "restart.gbw"\n'

            print("GBW_MOREAD_INPUT_PREPARED", flush=True)

        (work / "orca.inp").write_text(
            keywords + "\n\n"
            + restart_directive
            +
            f"%pal nprocs {ranks} end\n"
            f"%maxcore {maxcore}\n\n"
            f"* xyzfile {charge} {mult} input.xyz\n"
        )

        hours, minutes, seconds = map(
            int, row["walltime"].split(":")
        )

        # Leave 15 minutes for output preservation.
        timeout = (
            hours * 3600 + minutes * 60 + seconds - 900
        )

        print(
            f"START {pid} atoms={atoms} "
            f"q={charge:+d} ranks={ranks}",
            flush=True,
        )

        with (work / "orca.out").open("w") as stdout, \
             (work / "orca.err").open("w") as stderr:

            process = subprocess.Popen(
                [str(ORCA), "orca.inp"],
                cwd=work,
                stdout=stdout,
                stderr=stderr,
                start_new_session=True,
            )

            try:

                rc = process.wait(timeout=timeout)

            except subprocess.TimeoutExpired:

                os.killpg(process.pid, signal.SIGKILL)
                process.wait()

                raise RuntimeError("INTERNAL_TIMEOUT")

        result["exit_code"] = rc

        need(rc == 0, f"ORCA exit code {rc}")

        text = (work / "orca.out").read_text(
            errors="replace"
        )

        need(
            "ORCA TERMINATED NORMALLY" in text,
            "Abnormal ORCA termination",
        )

        need(
            re.search(
                r"SCF\s+CONVERGED\s+AFTER",
                text, re.I,
            ),
            "SCF convergence not established",
        )

        need(
            not re.search(
                r"SCF\s+NOT\s+CONVERGED"
                r"|Wavefunction not fully converged",
                text, re.I,
            ),
            "Conflicting SCF convergence evidence",
        )

        energies = re.findall(
            r"FINAL SINGLE POINT ENERGY\s+"
            r"(-?\d+(?:\.\d+)?(?:[Ee][+-]?\d+)?)",
            text,
        )

        need(energies, "Final energy missing")

        energy = float(energies[-1])

        need(math.isfinite(energy), "Nonfinite energy")

        gbw = work / "orca.gbw"

        need(
            gbw.is_file() and gbw.stat().st_size > 0,
            "Wavefunction missing",
        )

        need(
            sha(work / "input.xyz")
            == row["input_sha256"],
            "Input geometry changed",
        )

        result["final_energy_Eh"] = energy

        success = True

    except Exception as exc:

        result["error"] = str(exc)

    finally:

        files = [
            "input.xyz",
            "orca.inp",
            "orca.out",
            "orca.err",
        ]

        if success:
            files.append("orca.gbw")

        elif result.get("error") == "INTERNAL_TIMEOUT":

            restart_gbw = work / "orca.gbw"

            if (
                restart_gbw.is_file()
                and restart_gbw.stat().st_size > 0
            ):
                files.append("orca.gbw")

                result["restart_gbw_status"] = (
                    "UNVALIDATED_RESTART_CANDIDATE"
                )

            else:
                result["restart_gbw_status"] = "NOT_AVAILABLE"

        hashes = {}

        for name in files:

            src = work / name

            if src.is_file():

                dst = attempt / name

                shutil.copy2(src, dst)

                need(
                    sha(src) == sha(dst),
                    f"Output copy mismatch: {name}",
                )

                hashes[name] = sha(dst)

        result["output_sha256"] = hashes

        result["elapsed_seconds"] = round(
            time.time() - started, 3
        )

        result["status"] = (
            "DFT_SP_PASS"
            if success
            else "DFT_SP_REVIEW"
        )

        (attempt / "result.json").write_text(
            json.dumps(result, indent=2) + "\n"
        )

        marker = (
            "_DFT_COMPLETE"
            if success
            else "_DFT_REVIEW"
        )

        (attempt / marker).touch()

        shutil.rmtree(work)

    print(
        result["status"],
        pid,
        result["elapsed_seconds"],
        flush=True,
    )

    if not success:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
