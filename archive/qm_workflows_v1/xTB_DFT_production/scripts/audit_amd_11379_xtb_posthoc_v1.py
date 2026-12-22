#!/usr/bin/env python3
"""Posthoc xTB validation and selection for dbaasps_11379."""

import csv
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile

from prepare_one_terminal_amd import amidate_c_terminus
from prepare_amd_linear_recovery_inputs import validate


ROOT = Path("/data/users/dwalker/Research-Project")
PID = "dbaasps_11379"
SEQ = "KLKLLLLL"

BASE = ROOT / "data/qm/msa_free/conformer_recovery" / PID

RESULT = (
    ROOT / "data/qm/msa_free/xtb_recovery"
    / "amd_linear_selected_v1" / PID
)

OUTPUT = RESULT / "posthoc_selection_v1.json"


def read_csv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_xyz(path):
    lines = path.read_text().splitlines()
    n = int(lines[0])

    if len(lines) != n + 2:
        raise ValueError(f"Invalid XYZ record count: {path}")

    elements = []
    coords = []

    for line in lines[2:]:
        parts = line.split()

        if len(parts) < 4:
            raise ValueError("Malformed XYZ atom")

        elements.append(parts[0].capitalize())
        coords.append([float(v) for v in parts[1:4]])

    x = np.asarray(coords, dtype=float)

    if not np.isfinite(x).all():
        raise ValueError("Non-finite coordinates")

    return elements, x, lines[1]


def main():

    if OUTPUT.exists():
        raise FileExistsError(
            f"Refusing to overwrite: {OUTPUT}"
        )

    manifest = {
        row["candidate"]: row
        for row in read_csv(BASE / "amidated_v1/manifest.csv")
    }

    relaxed = {
        row["candidate"]: row
        for row in read_csv(
            BASE / "linear_relaxed_v1/relaxation_manifest.csv"
        )
    }

    expected = {
        f"candidate_{i:02d}" for i in range(1, 6)
    }

    if set(manifest) != expected or set(relaxed) != expected:
        raise RuntimeError("Incomplete candidate manifests")

    old_selection = json.loads(
        (RESULT / "selection.json").read_text()
    )

    original_attempts = {
        r["candidate"]: r
        for r in old_selection["attempts"]
    }

    results = []

    for i in range(1, 6):

        candidate = f"candidate_{i:02d}"
        directory = RESULT / candidate

        record = {
            "candidate": candidate,
            "status": "FAIL",
        }

        try:

            m = manifest[candidate]
            r = relaxed[candidate]

            if (
                m["peptide_id"] != PID
                or m["sequence"] != SEQ
                or m["accepted"].lower() != "true"
                or r["accepted"].lower() != "true"
            ):
                raise ValueError("Invalid source manifest")

            if original_attempts[candidate]["exit_code"] != 0:
                raise ValueError("Original xTB process exit != 0")

            input_xyz = directory / "input.xyz"
            opt_xyz = directory / "xtbopt.xyz"

            if sha256(input_xyz) != m["amidated_input_sha256"]:
                raise ValueError("Input SHA mismatch")

            source_pdb = (
                BASE / "linear_relaxed_v1"
                / candidate / "linear_relaxed.pdb"
            )

            if (
                sha256(source_pdb)
                != r["relaxed_pdb_sha256"]
                or m["source_relaxed_pdb_sha256"]
                != r["relaxed_pdb_sha256"]
            ):
                raise ValueError("PDB provenance mismatch")

            stdout = (
                directory / "xtb_opt.out"
            ).read_text(errors="replace")

            stderr = (
                directory / "xtb_opt.err"
            ).read_text(errors="replace")

            if not re.search(
                r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
                stdout,
                re.IGNORECASE,
            ):
                raise ValueError("xTB did not report convergence")

            if not any(
                line.strip().lower() == "normal termination of xtb"
                for line in (stdout + "\n" + stderr).splitlines()
            ):
                raise ValueError("Normal termination not found")

            if re.search(
                r"abnormal termination of xtb"
                r"|geometry optimization did not converge",
                stdout + "\n" + stderr,
                re.IGNORECASE,
            ):
                raise ValueError("xTB failure marker found")

            initial_elements, _, _ = read_xyz(input_xyz)
            elements, coordinates, comment = read_xyz(opt_xyz)

            if elements != initial_elements:
                raise ValueError("Element order changed")

            if len(elements) != int(m["atoms"]):
                raise ValueError("Atom count mismatch")

            energy_match = re.search(
                r"\benergy:\s*"
                r"([+-]?\d+(?:\.\d+)?(?:[Ee][+-]?\d+)?)",
                comment,
            )

            if not energy_match:
                raise ValueError("Missing xTB XYZ energy")

            energy = float(energy_match.group(1))

            if not math.isfinite(energy):
                raise ValueError("Invalid xTB energy")

            pdb = PDBFile(str(source_pdb))

            topology, _ = amidate_c_terminus(
                pdb.topology,
                pdb.positions,
            )

            geometry = validate(
                topology,
                unit.Quantity(
                    coordinates,
                    unit.angstrom,
                ),
                elements,
                len(SEQ),
            )

            record.update({
                "status": "PASS",
                "xtb_energy_hartree": energy,
                "xtbopt_sha256": sha256(opt_xyz),
                "geometry": geometry,
            })

            print(
                f"{candidate}: PASS "
                f"E={energy:.12f} Eh",
                flush=True,
            )

        except Exception as exc:

            record["reason"] = str(exc)

            print(
                f"{candidate}: FAIL - {exc}",
                flush=True,
            )

        results.append(record)

    valid = [
        row for row in results
        if row["status"] == "PASS"
    ]

    selected = (
        min(valid, key=lambda r: r["xtb_energy_hartree"])
        if valid else None
    )

    report = {
        "peptide_id": PID,
        "source_job_id": "20386264",
        "original_runner_false_negative": True,
        "selection_policy":
            "Lowest GFN2-xTB energy among geometry-QC-passing "
            "conformers",
        "selected_candidate":
            selected["candidate"] if selected else None,
        "selected_energy_hartree":
            selected["xtb_energy_hartree"] if selected else None,
        "validated_count": len(valid),
        "results": results,
    }

    with OUTPUT.open("x") as f:
        json.dump(report, f, indent=2)
        f.write("\n")

    print()
    print("===== POSTHOC XTB AUDIT =====")
    print(f"Validated: {len(valid)}/5")

    if selected:
        print(f"SELECTED: {selected['candidate']}")
        print(f"Energy: {selected['xtb_energy_hartree']:.12f} Eh")
        print("POSTHOC XTB QC PASS")
        return 0

    print("POSTHOC XTB QC FAILED")
    return 2


if __name__ == "__main__":
    sys.exit(main())
