#!/usr/bin/env python3
"""GFN2-xTB SCC recovery for 24 standard unmodified peptides.

One peptide per SLURM task.
Priority: best_gnorm -> last.
All outputs are isolated from original calculations.
Success is preliminary until full chemical topology QC.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

MANIFEST = ART / "unmodified_xtb_trajectory_candidates_v1.csv"
REMAINING = ART / "msa_free_remaining_recovery_v1.csv"
RECOVERED = ART / "exact_terminal_overlap_batch_v1_manifest.csv"

ORIGINAL = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"
SOURCES = ROOT / "data/qm/msa_free/conformer_recovery"

DEST = ROOT / (
    "data/qm/msa_free/xtb_recovery/"
    "unmodified_trajectory_scc_array_v1"
)

XTB = Path(
    "/data/users/dwalker/conda-envs/research-project/bin/xtb"
)

EXPECTED_MANIFEST_SHA = (
    "45708e50151505762d646ca0750e2a717f213bb61f2db0a07cf3e2ae9b748488"
)

EXCLUDED = {
    "dbaasps_12823",
    "dbaasps_17078",
    "dbaasps_17151",
    "dbaaspr_11074",
}

SP_TIMEOUT = 30 * 60
OPT_TIMEOUT = 10 * 60 * 60


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def sha(path):
    h = hashlib.sha256()

    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)

    return h.hexdigest()


def load_xyz(path):
    lines = path.read_text(encoding="utf-8").splitlines()

    if len(lines) < 3:
        raise ValueError(f"Incomplete XYZ: {path}")

    n = int(lines[0].strip())

    if n <= 0 or len(lines) != n + 2:
        raise ValueError(f"Invalid XYZ atom count: {path}")

    elements = []
    positions = []

    for line in lines[2:]:
        fields = line.split()

        if len(fields) < 4:
            raise ValueError(f"Malformed XYZ atom: {path}")

        coords = [float(x) for x in fields[1:4]]

        if not all(math.isfinite(x) for x in coords):
            raise ValueError(f"Non-finite coordinates: {path}")

        elements.append(fields[0].capitalize())
        positions.append(coords)

    return elements, np.asarray(positions, dtype=float)


def preliminary_geometry(elements, coords):
    delta = coords[:, None, :] - coords[None, :, :]
    distances = np.linalg.norm(delta, axis=2)

    np.fill_diagonal(distances, np.inf)

    min_pair = float(distances.min())

    heavy = [
        i for i, element in enumerate(elements)
        if element != "H"
    ]

    if len(heavy) < 2:
        raise ValueError("Not enough heavy atoms")

    min_heavy = float(
        distances[np.ix_(heavy, heavy)].min()
    )

    if min_pair < 0.55 or min_heavy < 1.10:
        raise ValueError(
            f"Severe atom overlap: "
            f"all={min_pair:.3f} Å, "
            f"heavy={min_heavy:.3f} Å"
        )

    return {
        "min_pair_angstrom": min_pair,
        "min_heavy_pair_angstrom": min_heavy,
    }


def check_log(folder, optimization):
    stdout = (folder / "xtb.out").read_text(
        errors="replace"
    )
    stderr = (folder / "xtb.err").read_text(
        errors="replace"
    )

    combined = stdout + "\n" + stderr

    terminated = re.search(
        r"^\s*normal termination of xtb\s*$",
        combined,
        re.I | re.M,
    ) is not None

    failed = re.search(
        r"abnormal termination of xtb"
        r"|self consistent charge iterator did not converge"
        r"|scf is not converged"
        r"|geometry optimization did not converge",
        combined,
        re.I,
    ) is not None

    if not terminated or failed:
        raise RuntimeError(
            "Normal xTB termination/SCC convergence not confirmed"
        )

    if optimization:
        converged = re.search(
            r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
            stdout,
            re.I,
        ) is not None

        if not converged:
            raise RuntimeError(
                "Geometry optimization convergence not confirmed"
            )

        if (folder / "NOT_CONVERGED").exists():
            raise RuntimeError("xTB NOT_CONVERGED marker found")


def verify_original_charge(pid, charge, multiplicity):
    log = (ORIGINAL / pid / "xtb_opt.out").read_text(
        errors="replace"
    )

    found = set()

    for line in log.splitlines():
        if "program call" not in line or "--chrg" not in line:
            continue

        q = re.search(r"--chrg\s+([+-]?\d+)", line)
        u = re.search(r"--uhf\s+(\d+)", line)

        if not q or not u:
            raise ValueError(
                f"Malformed original xTB invocation: {pid}"
            )

        found.add((int(q.group(1)), int(u.group(1))))

    if found != {(charge, multiplicity - 1)}:
        raise ValueError(
            f"Original xTB charge/spin mismatch: {pid}: {found}"
        )


def validate_inventory(index):
    if sha(MANIFEST) != EXPECTED_MANIFEST_SHA:
        raise ValueError("Restart manifest SHA256 mismatch")

    rows = read_csv(MANIFEST)
    remaining = read_csv(REMAINING)

    done = {
        r["peptide_id"]
        for r in read_csv(RECOVERED)
    }

    targets = {
        r["peptide_id"]: r
        for r in remaining
        if r["group"] == "unmodified"
        and r["peptide_id"] not in done
        and r["peptide_id"] not in EXCLUDED
    }

    if len(targets) != 24:
        raise ValueError("Expected 24 pending unmodified peptides")

    ids = sorted(targets)

    if not 0 <= index < 24:
        raise ValueError(f"Invalid array index: {index}")

    if (
        len(rows) != 48
        or len({
            (r["peptide_id"], r["candidate"])
            for r in rows
        }) != 48
        or {r["peptide_id"] for r in rows} != set(ids)
    ):
        raise ValueError("Invalid 48-candidate restart inventory")

    for peptide in ids:
        candidates = {
            r["candidate"]
            for r in rows
            if r["peptide_id"] == peptide
        }

        if candidates != {"best_gnorm", "last"}:
            raise ValueError(
                f"Invalid candidate coverage: {peptide}"
            )

    pid = ids[index]
    metadata = targets[pid]

    charge = int(metadata["charge"])
    mult = int(metadata["multiplicity"])

    if mult != 1:
        raise ValueError(
            f"Unexpected multiplicity: {pid}"
        )

    verify_original_charge(pid, charge, mult)

    selected = {
        r["candidate"]: r
        for r in rows
        if r["peptide_id"] == pid
    }

    original = ORIGINAL / pid / "input.xyz"
    trajectory = ORIGINAL / pid / "xtbopt.log"

    original_elements, _ = load_xyz(original)

    candidates = []

    for name in ("best_gnorm", "last"):
        row = selected[name]

        source = SOURCES / pid / "xtb_trajectory_v1" / f"{name}.xyz"

        if (
            Path(row["candidate_xyz"]).resolve() != source.resolve()
            or Path(row["source_xyz"]).resolve() != original.resolve()
            or Path(row["trajectory"]).resolve() != trajectory.resolve()
            or int(row["charge"]) != charge
            or int(row["multiplicity"]) != mult
            or row["status"] != "PRELIMINARY_GEOMETRY_PASS"
        ):
            raise ValueError(
                f"Manifest metadata mismatch: {pid}/{name}"
            )

        for path, expected in (
            (source, row["candidate_sha256"]),
            (original, row["source_sha256"]),
            (trajectory, row["trajectory_sha256"]),
        ):
            if sha(path) != expected:
                raise ValueError(
                    f"SHA256 mismatch: {pid}/{name}: {path}"
                )

        elements, coords = load_xyz(source)

        if (
            elements != original_elements
            or len(elements) != int(row["natoms"])
        ):
            raise ValueError(
                f"Atom count/order mismatch: {pid}/{name}"
            )

        geometry = preliminary_geometry(elements, coords)

        candidates.append({
            "name": name,
            "source": source,
            "source_sha256": row["candidate_sha256"],
            "elements": elements,
            "starting_geometry": geometry,
        })

    return pid, metadata, candidates


def run_phase(folder, source, expected_sha, charge, mult,
              optimization, elements, env):

    folder.mkdir(exist_ok=False)

    copied = folder / "input.xyz"
    shutil.copyfile(source, copied)

    if sha(copied) != expected_sha:
        raise ValueError("Input checksum mismatch after copying")

    control = folder / "xcontrol.inp"
    control.write_text(
        "$scc\n"
        "  maxiterations=1000\n"
        "  broydamp=0.2\n"
        "$end\n",
        encoding="utf-8",
    )

    cmd = [
        str(XTB),
        "input.xyz",
        "--gfn", "2",
        "--chrg", str(charge),
        "--uhf", str(mult - 1),
        "--alpb", "water",
        "--etemp", "300",
        "--input", "xcontrol.inp",
        "--parallel", env["OMP_NUM_THREADS"],
    ]

    if optimization:
        cmd += [
            "--opt", "tight",
            "--cycles", "3000",
        ]

    record = {
        "phase": "optimization" if optimization else "singlepoint",
        "command": cmd,
        "input_sha256": sha(copied),
        "control_sha256": sha(control),
        "status": "FAIL",
    }

    stdout = folder / "xtb.out"
    stderr = folder / "xtb.err"

    try:
        with stdout.open("x") as so, stderr.open("x") as se:
            result = subprocess.run(
                cmd,
                cwd=folder,
                env=env,
                stdout=so,
                stderr=se,
                timeout=OPT_TIMEOUT if optimization else SP_TIMEOUT,
                check=False,
            )

        record["exit_code"] = result.returncode
        record["stdout_sha256"] = sha(stdout)
        record["stderr_sha256"] = sha(stderr)

        if result.returncode != 0:
            raise RuntimeError(
                f"xTB exit code {result.returncode}"
            )

        check_log(folder, optimization)

        if optimization:
            opt = folder / "xtbopt.xyz"

            new_elements, coords = load_xyz(opt)

            if new_elements != elements:
                raise ValueError(
                    "xTB optimized structure changed atom order"
                )

            record["preliminary_geometry"] = (
                preliminary_geometry(new_elements, coords)
            )

            record["xtbopt_sha256"] = sha(opt)

        record["status"] = "PASS"

    except (
        OSError,
        ValueError,
        RuntimeError,
        subprocess.TimeoutExpired,
    ) as exc:
        record["failure_reason"] = str(exc)

        (folder / "FAILED_REASON.txt").write_text(
            str(exc) + "\n",
            encoding="utf-8",
        )

    return record


def main():
    if len(sys.argv) != 2:
        raise ValueError(
            "Usage: run_unmodified_trajectory_scc_array_v1.py "
            "ARRAY_INDEX"
        )

    index = int(sys.argv[1])

    pid, metadata, candidates = validate_inventory(index)

    if not XTB.is_file():
        raise FileNotFoundError(XTB)

    out = DEST / pid
    out.mkdir(parents=True, exist_ok=False)

    charge = int(metadata["charge"])
    mult = int(metadata["multiplicity"])

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(
        int(env.get("SLURM_CPUS_PER_TASK", "4"))
    )
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    summary = {
        "peptide_id": pid,
        "array_index": index,
        "charge": charge,
        "multiplicity": mult,
        "gfn": 2,
        "solvent": "ALPB(water)",
        "scc_maxiterations": 1000,
        "scc_broydamp": 0.2,
        "electronic_temperature_K": 300,
        "optimization_level": "tight",
        "candidate_order": ["best_gnorm", "last"],
        "selected_candidate": None,
        "attempts": [],
        "status": "INCOMPLETE",
    }

    print(
        f"PEPTIDE {pid} charge={charge:+d} "
        f"multiplicity={mult}",
        flush=True,
    )

    try:
        for item in candidates:
            name = item["name"]

            print(
                f"\nCANDIDATE {pid}/{name}",
                flush=True,
            )

            attempt = {
                "candidate": name,
                "source_sha256": item["source_sha256"],
                "starting_geometry": item["starting_geometry"],
                "phases": [],
            }

            summary["attempts"].append(attempt)

            candidate_dir = out / name
            candidate_dir.mkdir(exist_ok=False)

            for phase, optimize in (
                ("singlepoint", False),
                ("optimization", True),
            ):
                print(
                    f"START {pid}/{name}/{phase}",
                    flush=True,
                )

                phase_record = run_phase(
                    candidate_dir / phase,
                    item["source"],
                    item["source_sha256"],
                    charge,
                    mult,
                    optimize,
                    item["elements"],
                    env,
                )

                attempt["phases"].append(phase_record)

                print(
                    f"{phase_record['status']} "
                    f"{pid}/{name}/{phase}",
                    flush=True,
                )

                if phase_record["status"] != "PASS":
                    break

            if (
                len(attempt["phases"]) == 2
                and all(
                    p["status"] == "PASS"
                    for p in attempt["phases"]
                )
            ):
                attempt["status"] = "XTB_PASS"

                summary["selected_candidate"] = name
                summary["status"] = (
                    "XTB_CONVERGED_CHEMISTRY_QC_PENDING"
                )

                (
                    out / "XTB_CONVERGED_CHEMISTRY_QC_PENDING"
                ).touch()

                print(
                    f"SELECTED {pid}/{name}: "
                    "xTB PASS; chemical QC pending",
                    flush=True,
                )

                return 0

            attempt["status"] = "FAIL"

            print(
                f"FALLBACK after {pid}/{name}",
                flush=True,
            )

        summary["status"] = "FAIL"

        print(
            f"NO CONVERGED xTB RESULT: {pid}",
            file=sys.stderr,
            flush=True,
        )

        return 2

    finally:
        with (out / "selection.json").open(
            "x", encoding="utf-8"
        ) as f:
            json.dump(summary, f, indent=2)
            f.write("\n")


if __name__ == "__main__":
    sys.exit(main())
