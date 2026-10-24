#!/usr/bin/env python3
"""One accepted GFN2-xTB recovery structure per AMD peptide, with fallback."""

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
from openmm import unit
from openmm.app import PDBFile

from prepare_one_terminal_amd import amidate_c_terminus
from prepare_amd_linear_recovery_inputs import validate


ROOT = Path("/data/users/dwalker/Research-Project")

COHORT = (
    ROOT
    / "artifacts/qm_xtb_recovery_20261009"
    / "amd_linear_overlap_batch_v1_manifest.csv"
)

META = (
    ROOT
    / "src/qm/xTB_DFT_production/manifests"
    / "terminal_amd_only_manifest.csv"
)

RECOVERY = ROOT / "data/qm/msa_free/conformer_recovery"

ORIGINAL = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"

DEST = (
    ROOT
    / "data/qm/msa_free/xtb_recovery"
    / "amd_linear_selected_v1"
)

XTB = Path(
    "/data/users/dwalker/conda-envs/research-project/bin/xtb"
)

MAX_SECONDS_PER_CANDIDATE = 90 * 60


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def xyz(path):
    lines = path.read_text().splitlines()

    if len(lines) < 2:
        raise ValueError(f"Incomplete XYZ: {path}")

    n = int(lines[0].strip())
    atoms = lines[2:2 + n]

    if len(atoms) != n or any(x.strip() for x in lines[2 + n:]):
        raise ValueError(f"Wrong XYZ record count: {path}")

    elements = []
    coords = []

    for line in atoms:
        fields = line.split()

        if len(fields) < 4:
            raise ValueError(f"Malformed XYZ atom: {path}")

        values = [float(x) for x in fields[1:4]]

        if not all(math.isfinite(v) for v in values):
            raise ValueError(f"Non-finite XYZ coordinates: {path}")

        elements.append(fields[0].capitalize())
        coords.append(values)

    return elements, np.asarray(coords, dtype=float)


def fail(attempt, reason):
    (attempt / "FAILED_REASON.txt").write_text(str(reason) + "\n")
    print(f"FAILED {attempt.name}: {reason}", flush=True)


def main():

    if len(sys.argv) != 2:
        raise ValueError(
            "Usage: run_amd_linear_selected_xtb_v1.py ARRAY_INDEX"
        )

    index = int(sys.argv[1])
    cohort = table(COHORT)

    if (
        len(cohort) != 47
        or {int(r["array_index"]) for r in cohort} != set(range(47))
        or len({r["peptide_id"] for r in cohort}) != 47
    ):
        raise ValueError("Invalid immutable 47-peptide cohort")

    cohort.sort(key=lambda r: int(r["array_index"]))

    ids = ["dbaasps_11379"] + [
        r["peptide_id"] for r in cohort
    ]

    if not 0 <= index < len(ids) or len(set(ids)) != 48:
        raise ValueError("Invalid index or duplicate peptide ID")

    pid = ids[index]

    info = [
        r for r in table(META)
        if r["peptide_id"] == pid
    ]

    if len(info) != 1:
        raise ValueError(f"Missing/duplicate metadata: {pid}")

    info = info[0]

    sequence = info["sequence"].strip().upper()
    charge = int(info["charge"])
    mult = int(info["multiplicity"])

    expected_charge = (
        1
        + sequence.count("K")
        + sequence.count("R")
        - sequence.count("D")
        - sequence.count("E")
    )

    if (
        info["c_terminus"] != "AMD"
        or info["n_terminus"].strip()
        or mult != 1
        or charge != expected_charge
    ):
        raise ValueError(
            f"Unexpected chemistry, charge or spin: {pid}"
        )

    base = RECOVERY / pid

    am = {
        r["candidate"]: r
        for r in table(base / "amidated_v1/manifest.csv")
    }

    relax = {
        r["candidate"]: r
        for r in table(
            base / "linear_relaxed_v1/relaxation_manifest.csv"
        )
    }

    candidates = [
        f"candidate_{i:02d}" for i in range(1, 6)
    ]

    if set(am) != set(candidates) or set(relax) != set(candidates):
        raise ValueError(
            f"Invalid candidate manifest coverage: {pid}"
        )

    original = ORIGINAL / pid
    original_sha = sha(original / "input.xyz")

    log = (
        original / "xtb_opt.out"
    ).read_text(errors="replace")

    call_pairs = set()

    for line in log.splitlines():
        if "program call" in line and "--chrg" in line:

            q = re.search(
                r"--chrg\s+([+-]?\d+)(?:\s|$)",
                line
            )

            u = re.search(
                r"--uhf\s+(\d+)(?:\s|$)",
                line
            )

            if not q or not u:
                raise ValueError(
                    f"Malformed original xTB invocation: {pid}"
                )

            call_pairs.add(
                (int(q.group(1)), int(u.group(1)))
            )

    if call_pairs != {(charge, mult - 1)}:
        raise ValueError(
            f"Original xTB charge/spin mismatch: {pid}"
        )

    # Verify all five candidate inputs before any QM run.
    priority = []

    for candidate in candidates:

        a = am[candidate]
        r = relax[candidate]

        source = (
            base / "amidated_v1"
            / candidate / "input.xyz"
        )

        pdb = (
            base / "linear_relaxed_v1"
            / candidate / "linear_relaxed.pdb"
        )

        if (
            a["peptide_id"] != pid
            or a["sequence"].upper() != sequence
            or a["accepted"].lower() != "true"
            or r["accepted"].lower() != "true"
            or a["original_xtb_input_sha256"] != original_sha
            or a["source_relaxed_pdb_sha256"]
               != r["relaxed_pdb_sha256"]
            or sha(source) != a["amidated_input_sha256"]
            or sha(pdb) != r["relaxed_pdb_sha256"]
        ):
            raise ValueError(
                f"Provenance mismatch: {pid}/{candidate}"
            )

        energy = float(r["final_energy_kjmol"])

        if not math.isfinite(energy):
            raise ValueError(
                f"Invalid OpenMM energy: {pid}/{candidate}"
            )

        priority.append((energy, candidate))

    priority.sort()

    if not XTB.is_file():
        raise FileNotFoundError(XTB)

    # Use a completely new result directory.
    out = DEST / pid
    out.parent.mkdir(parents=True, exist_ok=True)
    out.mkdir(exist_ok=False)

    print(
        f"PEPTIDE {pid} charge={charge:+d} "
        f"multiplicity={mult}",
        flush=True
    )

    print("OpenMM ranking:", priority, flush=True)

    attempts = []

    env = os.environ.copy()

    env["OMP_NUM_THREADS"] = str(
        int(env.get("SLURM_CPUS_PER_TASK", "4"))
    )

    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    for energy, candidate in priority:

        attempt = out / candidate
        attempt.mkdir(exist_ok=False)

        source = (
            base / "amidated_v1"
            / candidate / "input.xyz"
        )

        copied = attempt / "input.xyz"
        shutil.copyfile(source, copied)

        if sha(copied) != am[candidate]["amidated_input_sha256"]:
            raise ValueError("SHA mismatch after input copy")

        pdb = PDBFile(
            str(
                base / "linear_relaxed_v1"
                / candidate / "linear_relaxed.pdb"
            )
        )

        topology, _ = amidate_c_terminus(
            pdb.topology,
            pdb.positions
        )

        elements, coords = xyz(copied)

        # Validate starting topology and geometry.
        validate(
            topology,
            unit.Quantity(coords, unit.angstrom),
            elements,
            len(sequence)
        )

        cmd = [
            str(XTB),
            "input.xyz",
            "--gfn", "2",
            "--chrg", str(charge),
            "--uhf", str(mult - 1),
            "--alpb", "water",
            "--opt", "tight",
            "--parallel", env["OMP_NUM_THREADS"],
        ]

        record = {
            "candidate": candidate,
            "openmm_linear_energy_kjmol": energy,
            "input_sha256": sha(copied),
        }

        print(
            f"RUN {candidate} "
            f"OpenMM={energy:.4f} kJ/mol",
            flush=True
        )

        try:

            with (
                (attempt / "xtb_opt.out").open("w") as so,
                (attempt / "xtb_opt.err").open("w") as se
            ):
                result = subprocess.run(
                    cmd,
                    cwd=attempt,
                    env=env,
                    stdout=so,
                    stderr=se,
                    timeout=MAX_SECONDS_PER_CANDIDATE,
                    check=False
                )

            record["exit_code"] = result.returncode

            if result.returncode != 0:
                raise RuntimeError(
                    f"xTB exit code {result.returncode}"
                )

            stdout_text = (
                attempt / "xtb_opt.out"
            ).read_text(errors="replace")

            stderr_text = (
                attempt / "xtb_opt.err"
            ).read_text(errors="replace")

            combined_text = stdout_text + "\n" + stderr_text

            converged = re.search(
                r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
                stdout_text,
                re.IGNORECASE,
            ) is not None

            terminated = re.search(
                r"^ *normal termination of xtb *$",
                combined_text,
                re.IGNORECASE | re.MULTILINE,
            ) is not None

            failed = re.search(
                r"geometry optimization did not converge"
                r"|abnormal termination of xtb",
                combined_text,
                re.IGNORECASE,
            ) is not None

            if not converged or not terminated or failed:
                raise RuntimeError(
                    "xTB convergence/termination not confirmed"
                )

            optimized = attempt / "xtbopt.xyz"

            elements_out, coords_out = xyz(optimized)

            if elements_out != elements:
                raise RuntimeError(
                    "Element count/order changed after xTB"
                )

            # Reuse our actual AMD topology and geometry validator.
            metrics = validate(
                topology,
                unit.Quantity(coords_out, unit.angstrom),
                elements,
                len(sequence)
            )

            record.update({
                "status": "PASS",
                "xtbopt_sha256": sha(optimized),
                "geometry_qc": metrics,
            })

            attempts.append(record)

            (
                attempt / "XTB_CONVERGED_GEOMETRY_QC_PASS"
            ).touch()

            selection = {
                "peptide_id": pid,
                "sequence": sequence,
                "charge": charge,
                "multiplicity": mult,
                "selection_policy":
                    "lowest pre-amidation OpenMM energy; "
                    "fallback on failure",
                "selected_candidate": candidate,
                "attempts": attempts,
            }

            (out / "selection.json").write_text(
                json.dumps(selection, indent=2) + "\n"
            )

            (out / "SELECTED_XTB_COMPLETE").touch()

            print(
                f"SELECTED {pid} {candidate}; "
                "xTB and geometry QC PASS",
                flush=True
            )

            return 0

        except (
            OSError,
            ValueError,
            RuntimeError,
            subprocess.TimeoutExpired
        ) as exc:

            record.update({
                "status": "FAIL",
                "reason": str(exc),
            })

            attempts.append(record)
            fail(attempt, exc)

    (out / "selection.json").write_text(
        json.dumps({
            "peptide_id": pid,
            "selected_candidate": None,
            "attempts": attempts,
        }, indent=2) + "\n"
    )

    print(
        f"NO VALID xTB RESULT: {pid}",
        file=sys.stderr,
        flush=True
    )

    return 2


if __name__ == "__main__":
    sys.exit(main())
