#!/usr/bin/env python3

import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
import time

from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]

MANIFEST = (
    ROOT / "src/qm/xtb_singlepoint/manifests/"
    "xtb_singlepoint_manifest.csv"
)

BASE = ROOT / "dataset/xtb/singlepoint"

ORCA = Path(os.environ["ORCA_DIR"]) / "orca"

MODE = os.environ.get("XTB_SP_MODE", "pilot")

TASK = int(os.environ["SLURM_ARRAY_TASK_ID"])
JOB = os.environ["SLURM_JOB_ID"]

RANKS = int(os.environ["SLURM_NTASKS"])

MAXCORE = int(
    os.environ.get("XTB_SP_MAXCORE_MB", "3072")
)

if MAXCORE not in (3072, 6144, 8192, 12288):
    raise RuntimeError("Unsupported MaxCore configuration")


def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):

    h = hashlib.sha256()

    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)

    return h.hexdigest()


def load_task():

    digest = sha(MANIFEST)

    need(
        MANIFEST.with_suffix(".sha256").read_text().split()
        == [digest, MANIFEST.name],
        "Manifest checksum mismatch",
    )

    with MANIFEST.open(newline="") as f:
        rows = list(csv.DictReader(f))

    need(len(rows) == 8982, "Population mismatch")

    if MODE == "pilot":

        selected = [
            r for r in rows
            if r["pilot_id"] == str(TASK)
        ]

    elif MODE == "production":

        selected = [
            r for r in rows
            if r["task_id"] == str(TASK)
        ]

    else:
        raise RuntimeError("Invalid mode")

    need(len(selected) == 1, "Invalid task selection")

    return selected[0], digest


def main():

    started = time.monotonic()

    row, manifest_hash = load_task()

    pid = row["peptide_id"]

    need(RANKS == 4, "Unexpected MPI rank count")

    need(
        ORCA.is_file() and os.access(ORCA, os.X_OK),
        "ORCA executable unavailable",
    )

    source = ROOT / row["input_xyz"]

    need(
        source == ROOT / "dataset/xtb/structures" / f"{pid}.xyz",
        "Unexpected geometry path",
    )

    need(
        sha(source) == row["input_sha256"],
        "Geometry checksum mismatch",
    )

    need(
        int(source.read_text().splitlines()[0])
        == int(row["atom_count"]),
        "Atom count mismatch",
    )

    need(
        row["multiplicity"] == "1",
        "Unsupported multiplicity",
    )

    parent = (
        BASE / "pilot/outputs" / pid
        if MODE == "pilot"
        else BASE / "outputs" / pid
    )

    need(
        not any(parent.glob("attempt_*/_XTB_SP_COMPLETE")),
        "Successful calculation already exists",
    )

    out = parent / f"attempt_{JOB}"

    out.mkdir(parents=True, exist_ok=False)

    result = {
        "peptide_id": pid,
        "task_id": row["task_id"],
        "pilot_id": row["pilot_id"],
        "mode": MODE,
        "job_id": JOB,
        "tier": row["tier"],
        "atom_count": int(row["atom_count"]),
        "charge": int(row["charge"]),
        "multiplicity": int(row["multiplicity"]),
        "method": row["method"],
        "solvent": row["solvent"],
        "calculation": row["calculation"],
        "input_sha256": row["input_sha256"],
        "manifest_sha256": manifest_hash,
        "runner_sha256": sha(Path(__file__)),
        "mpi_ranks": RANKS,
        "maxcore_mb": MAXCORE,
        "slurm_mem_per_node_mb": os.environ.get(
            "SLURM_MEM_PER_NODE", ""
        ),
        "slurm_array_job_id": os.environ.get(
            "SLURM_ARRAY_JOB_ID", ""
        ),
        "slurm_array_task_id": TASK,
        "node": os.environ.get("SLURMD_NODENAME", ""),
        "status": "FAILED",
        "exit_code": None,
        "error": "",
    }

    scratch = Path(os.environ["SCRATCH"])

    need(scratch.is_dir(), "Scratch unavailable")

    print("Peptide:", pid, flush=True)

    try:

        with tempfile.TemporaryDirectory(
            prefix=f"xtb_sp_{pid}_",
            dir=scratch,
        ) as tmp:

            work = Path(tmp)

            shutil.copyfile(source, work / "input.xyz")

            need(
                sha(work / "input.xyz") == row["input_sha256"],
                "Scratch copy mismatch",
            )

            inp = (
                "! Native-GFN2-xTB ALPB(Water) SP\n\n"
                "%pal\n"
                f"  nprocs {RANKS}\n"
                "end\n\n"
                f"%maxcore {MAXCORE}\n\n"
                f"* xyzfile {row['charge']} "
                f"{row['multiplicity']} input.xyz\n"
            )

            (work / "orca.inp").write_text(inp)

            (out / "orca.inp").write_text(inp)

            print(inp, flush=True)

            try:

                with (
                    (work / "orca.out").open("w") as stdout,
                    (work / "orca.err").open("w") as stderr
                ):

                    process = subprocess.run(
                        [str(ORCA), "orca.inp"],
                        cwd=work,
                        stdout=stdout,
                        stderr=stderr,
                        check=False,
                    )

                    result["exit_code"] = process.returncode

            finally:

                inventory = {
                    p.name: p.stat().st_size
                    for p in work.iterdir()
                    if p.is_file()
                }

                result["scratch_final_bytes"] = sum(
                    inventory.values()
                )

                (out / "file_inventory.json").write_text(
                    json.dumps(inventory, indent=2) + "\n"
                )

                for name in (
                    "orca.out",
                    "orca.err",
                    "orca.gbw",
                    "orca.property.txt",
                    "orca.property.json",
                    "orca.engrad",
                    "orca.densities",
                    "orca.densitiesinfo",
                    "orca.xtbw",
                    "orca.bibtex",
                ):

                    path = work / name

                    if path.is_file():

                        destination = out / name

                        shutil.copyfile(path, destination)

                        need(
                            sha(path) == sha(destination),
                            f"Output copy mismatch: {name}",
                        )

            need(
                result["exit_code"] == 0,
                "ORCA returned nonzero exit code",
            )

            text = (out / "orca.out").read_text(
                errors="replace"
            )

            need(
                "ORCA TERMINATED NORMALLY" in text,
                "Normal termination missing",
            )

            need(
                re.search(r"Program Version\s+6\.1\.1\b", text),
                "Unexpected ORCA version",
            )

            energies = re.findall(
                r"FINAL SINGLE POINT ENERGY\s+"
                r"([-+]?\d+\.\d+(?:[Ee][-+]?\d+)?)",
                text,
            )

            need(
                len(energies) == 1,
                "Missing or ambiguous final energy",
            )

            need(
                "ORBITAL ENERGIES" in text,
                "Orbital energies unavailable",
            )

            need(
                not re.search(
                    r"SCF NOT CONVERGED|SCF DID NOT CONVERGE",
                    text,
                    re.I,
                ),
                "SCF convergence warning",
            )

            result["final_energy_Eh"] = float(energies[0])

            cycles = re.search(
                r"SCF CONVERGED AFTER\s+(\d+)\s+CYCLES?",
                text,
                re.I,
            )

            need(
                cycles is not None,
                "Explicit SCF convergence evidence missing",
            )

            result["scf_cycles"] = int(cycles.group(1))
            result["scf_convergence"] = "PASS"

            property_path = out / "orca.property.txt"

            need(
                property_path.is_file()
                and property_path.stat().st_size > 0,
                "Missing ORCA property file",
            )

            properties = property_path.read_text(
                errors="replace"
            )

            need(
                re.search(
                    r"Choice of electric origin\s*"
                    r"\.\.\.\s*Center of mass",
                    text,
                    re.I,
                ),
                "Unexpected electric origin",
            )

            result["dipole_origin"] = "CENTER_OF_MASS"

            result["orbital_table"] = True

            result["dipole_available"] = (
                "DIPOLE MOMENT" in text
            )

            result["mulliken_available"] = (
                "$SCF_Mulliken_Population_Analysis"
                in properties
                and "&AtomicCharges" in properties.split(
                    "$SCF_Mulliken_Population_Analysis", 1
                )[1].split("$", 1)[0]
            )

            result["loewdin_available"] = (
                "LOEWDIN ATOMIC CHARGES" in text
            )

            result["mayer_available"] = (
                "Mayer bond orders" in text
            )

            result["gbw_available"] = (
                (out / "orca.gbw").is_file()
                and (out / "orca.gbw").stat().st_size > 0
            )

            need(
                all(
                    result[key]
                    for key in (
                        "mulliken_available",
                        "loewdin_available",
                        "mayer_available",
                        "dipole_available",
                        "gbw_available",
                    )
                ),
                "Required electronic properties missing",
            )

            need(
                (out / "orca.densities").is_file()
                and (out / "orca.densities").stat().st_size > 0,
                "Density file missing",
            )

            result["status"] = "XTB_SP_RUN_PASS"
            result["electronic_feature_qc"] = "PENDING"

    except Exception as exc:

        result["error"] = f"{type(exc).__name__}: {exc}"

    finally:

        result["elapsed_seconds"] = round(
            time.monotonic() - started, 3
        )

        result["output_bytes"] = sum(
            p.stat().st_size
            for p in out.iterdir()
            if p.is_file()
        )

        (out / "result.json").write_text(
            json.dumps(result, indent=2) + "\n"
        )

        files = sorted(
            p for p in out.iterdir()
            if p.is_file()
        )

        (out / "SHA256SUMS").write_text(
            "".join(
                f"{sha(p)}  {p.name}\n"
                for p in files
            )
        )

        print(json.dumps(result, indent=2), flush=True)

    if result["status"] != "XTB_SP_RUN_PASS":
        raise SystemExit(1)

    (out / "_XTB_SP_COMPLETE").touch()

    print("XTB_SINGLEPOINT_RUN: PASS", flush=True)


if __name__ == "__main__":
    main()
