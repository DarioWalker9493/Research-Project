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


def main():

    row = load_task()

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

        (work / "orca.inp").write_text(
            "! r2SCAN-3c TightSCF CPCM(Water) SP\n\n"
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
