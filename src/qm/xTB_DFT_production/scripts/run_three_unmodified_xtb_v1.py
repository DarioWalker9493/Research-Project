#!/usr/bin/env python3
"""GFN2-xTB recovery of three repaired, unmodified linear peptides.

Uses accepted OpenMM conformers ranked by energy.
Preserves free N/C termini; no amidation.
Never overwrites prior recovery results.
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
from openmm import NonbondedForce, unit
from openmm.app import ForceField, NoCutoff, PDBFile

from relax_exact_linear_recovery_conformers import (
    AA3,
    make_geometry_checker,
    topology_signature,
)
from run_exact_linear_selected_xtb_v1 import (
    xyz,
    check_bond_lengths,
)

ROOT = Path("/data/users/dwalker/Research-Project")
BASE = ROOT / "data/qm/msa_free/three_unmodified_repair_v1"
DEST = ROOT / (
    "data/qm/msa_free/xtb_recovery/"
    "three_unmodified_selected_v1"
)

ORIGINAL = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"

XTB = Path(
    "/data/users/dwalker/conda-envs/research-project/bin/xtb"
)

IDS = (
    "dbaasps_12823",
    "dbaasps_17078",
    "dbaasps_17151",
)

EXPECTED = {
    "dbaasps_12823": ("RWRRFWRR", 5, 5),
    "dbaasps_17078": ("FKRISQRIKDFLR", 4, 1),
    "dbaasps_17151": ("AGKETIFQRLKKKIQEKGKRAWIAW", 6, 1),
}

TIMEOUT_SECONDS = 110 * 60


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def all_atom_min(coords):
    distances = np.linalg.norm(
        coords[:, None, :] - coords[None, :, :],
        axis=2,
    )
    np.fill_diagonal(distances, np.inf)
    return float(distances.min())


def validate_bonds(topology, before, after):
    metrics = check_bond_lengths(
        topology, before, after
    )

    for a, b in topology.bonds():
        distance = float(
            np.linalg.norm(
                after[a.index] - after[b.index]
            )
        )

        if "H" in (a.element.symbol, b.element.symbol):
            lower, upper = 0.68, 1.35
        else:
            lower, upper = 0.92, 1.95

        if not lower <= distance <= upper:
            raise RuntimeError(
                f"Invalid covalent bond after xTB: "
                f"{a.residue.index}:{a.name}-"
                f"{b.residue.index}:{b.name} "
                f"{distance:.3f} Å"
            )

    return metrics


def validate_inputs(pid):
    sequence, charge, expected_count = EXPECTED[pid]

    prepared_base = BASE / pid / "prepared_v1"
    relaxed_base = BASE / pid / "relaxed_v1"

    if not (relaxed_base / "OPENMM_ACCEPTED").is_file():
        raise ValueError(
            f"OpenMM acceptance marker missing: {pid}"
        )

    prepared = read_rows(
        prepared_base / "manifest.csv"
    )

    relaxed = read_rows(
        relaxed_base / "relaxation_manifest.csv"
    )

    names = [
        f"candidate_{i:02d}"
        for i in range(1, expected_count + 1)
    ]

    if (
        len(prepared) != expected_count
        or len(relaxed) != expected_count
        or [r["candidate"] for r in prepared] != names
        or [r["candidate"] for r in relaxed] != names
    ):
        raise ValueError(
            f"Candidate manifest mismatch: {pid}"
        )

    prepared_by_name = {
        r["candidate"]: r for r in prepared
    }

    signature = None
    validated = []

    for row in relaxed:
        candidate = row["candidate"]
        original = prepared_by_name[candidate]

        prepared_pdb = (
            prepared_base / candidate / "linear.pdb"
        )
        prepared_xyz = (
            prepared_base / candidate / "linear.xyz"
        )

        source_dir = relaxed_base / candidate

        pdb_path = (
            source_dir / "linear_relaxed.pdb"
        )
        xyz_path = (
            source_dir / "linear_relaxed.xyz"
        )

        if (
            original["peptide_id"] != pid
            or row["peptide_id"] != pid
            or original["sequence"] != sequence
            or int(original["charge"]) != charge
            or int(original["multiplicity"]) != 1
            or row["accepted"] != "True"
            or row["geometry_pass"] != "True"
            or row["force_pass"] != "True"
            or row["bond_pass"] != "True"
            or abs(
                float(row["ff_total_charge"]) - charge
            ) > 0.01
            or sha(prepared_pdb)
               != original["linear_pdb_sha256"]
            or sha(prepared_xyz)
               != original["linear_xyz_sha256"]
            or sha(prepared_pdb)
               != row["source_pdb_sha256"]
            or sha(pdb_path)
               != row["relaxed_pdb_sha256"]
            or sha(xyz_path)
               != row["relaxed_xyz_sha256"]
            or sha(ORIGINAL / pid / "input.xyz")
               != original["original_xtb_input_sha256"]
            or sha(Path(original["af3_cif"]))
               != original["af3_sha256"]
            or sha(
                ROOT / "data/raw/dbaasp/peptides"
                / f"{pid.upper()}.json"
            ) != original["dbaasp_json_sha256"]
        ):
            raise ValueError(
                f"Chemistry or provenance mismatch: "
                f"{pid}/{candidate}"
            )

        pdb = PDBFile(str(pdb_path))
        topology = pdb.topology

        current_signature = topology_signature(topology)

        if signature is None:
            signature = current_signature
        elif signature != current_signature:
            raise ValueError(
                f"Topology mismatch: {pid}/{candidate}"
            )

        residues = list(topology.residues())

        actual_sequence = "".join(
            AA3[r.name] for r in residues
        )

        if (
            len(list(topology.chains())) != 1
            or actual_sequence != sequence
            or len(residues) != len(sequence)
        ):
            raise ValueError(
                f"Sequence mismatch: {pid}/{candidate}"
            )

        elements, coords = xyz(xyz_path)

        if elements != [
            a.element.symbol
            for a in topology.atoms()
        ]:
            raise ValueError(
                f"Atom order mismatch: {pid}/{candidate}"
            )

        pdb_coords = np.asarray(
            pdb.positions.value_in_unit(
                unit.angstrom
            ),
            dtype=float,
        )

        if float(
            np.linalg.norm(
                pdb_coords - coords, axis=1
            ).max()
        ) > 0.015:
            raise ValueError(
                f"PDB/XYZ coordinates mismatch: "
                f"{pid}/{candidate}"
            )

        checker = make_geometry_checker(topology)

        if not checker(coords / 10)[-1]:
            raise ValueError(
                f"Starting geometry failed: {pid}/{candidate}"
            )

        if all_atom_min(coords) < 0.55:
            raise ValueError(
                f"Starting atomic overlap: {pid}/{candidate}"
            )

        energy = float(row["final_energy_kjmol"])

        if not math.isfinite(energy):
            raise ValueError(
                f"Invalid OpenMM energy: {pid}/{candidate}"
            )

        validated.append({
            "candidate": candidate,
            "energy": energy,
            "source_xyz": xyz_path,
            "source_sha256": sha(xyz_path),
            "elements": elements,
            "coords": coords,
            "topology": topology,
            "checker": checker,
        })

    # Independently verify actual force-field charge.
    topology = validated[0]["topology"]

    ff = ForceField(
        "amber14-all.xml",
        "implicit/gbn2.xml",
    )

    system = ff.createSystem(
        topology,
        nonbondedMethod=NoCutoff,
        constraints=None,
    )

    forces = [
        f for f in system.getForces()
        if isinstance(f, NonbondedForce)
    ]

    if len(forces) != 1:
        raise ValueError("Unexpected NonbondedForce")

    nb = forces[0]

    if nb.getNumParticles() != len(
        list(topology.atoms())
    ):
        raise ValueError("Force-field atom count mismatch")

    ff_charge = sum(
        nb.getParticleParameters(i)[0].value_in_unit(
            unit.elementary_charge
        )
        for i in range(nb.getNumParticles())
    )

    if abs(ff_charge - charge) > 0.01:
        raise ValueError(
            f"Force-field charge mismatch: "
            f"{ff_charge} versus {charge}"
        )

    validated.sort(
        key=lambda r: (r["energy"], r["candidate"])
    )

    return sequence, charge, validated


def check_xtb_log(stdout, stderr):
    out_text = stdout.read_text(errors="replace")
    err_text = stderr.read_text(errors="replace")

    combined = out_text + "\n" + err_text

    converged = re.search(
        r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
        out_text,
        re.I,
    ) is not None

    terminated = re.search(
        r"^\s*normal termination of xtb\s*$",
        combined,
        re.I | re.M,
    ) is not None

    failed = re.search(
        r"geometry optimization did not converge"
        r"|abnormal termination of xtb"
        r"|self consistent charge iterator did not converge"
        r"|scf is not converged",
        combined,
        re.I,
    ) is not None

    if not converged or not terminated or failed:
        raise RuntimeError(
            "xTB convergence/termination not confirmed"
        )


def save_summary(path, data):
    # Atomic replacement of this run's own status file.
    temporary = path.with_name(
        path.name + ".tmp"
    )

    with temporary.open(
        "w", encoding="utf-8"
    ) as f:
        json.dump(data, f, indent=2)
        f.write("\n")

    temporary.replace(path)


def run(pid):
    sequence, charge, candidates = (
        validate_inputs(pid)
    )

    if not XTB.is_file():
        raise FileNotFoundError(XTB)

    out = DEST / pid
    out.parent.mkdir(parents=True, exist_ok=True)
    out.mkdir(exist_ok=False)

    env = os.environ.copy()

    env["OMP_NUM_THREADS"] = str(
        int(env.get("SLURM_CPUS_PER_TASK", "4"))
    )

    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    summary = {
        "peptide_id": pid,
        "sequence": sequence,
        "charge": charge,
        "multiplicity": 1,
        "method": "GFN2-xTB",
        "solvent": "ALPB(water)",
        "optimization": "tight",
        "selection_policy":
            "lowest OpenMM energy first; "
            "fallback after xTB or geometry failure",
        "selected_candidate": None,
        "attempts": [],
        "status": "INCOMPLETE",
    }

    print(
        f"PEPTIDE {pid} charge={charge:+d}",
        flush=True,
    )

    print(
        "Candidate ranking:",
        [
            (r["candidate"], round(r["energy"], 3))
            for r in candidates
        ],
        flush=True,
    )

    save_summary(out / "selection.json", summary)

    for item in candidates:
        candidate = item["candidate"]

        folder = out / candidate
        folder.mkdir(exist_ok=False)

        copied = folder / "input.xyz"

        shutil.copyfile(
            item["source_xyz"], copied
        )

        if sha(copied) != item["source_sha256"]:
            raise RuntimeError(
                "Input checksum changed after copy"
            )

        cmd = [
            str(XTB),
            "input.xyz",
            "--gfn", "2",
            "--chrg", str(charge),
            "--uhf", "0",
            "--alpb", "water",
            "--opt", "tight",
            "--parallel", env["OMP_NUM_THREADS"],
        ]

        attempt = {
            "candidate": candidate,
            "openmm_energy_kjmol": item["energy"],
            "input_sha256": sha(copied),
            "command": cmd,
            "status": "RUNNING",
        }

        summary["attempts"].append(attempt)
        save_summary(out / "selection.json", summary)

        print(
            f"RUN {pid}/{candidate}: "
            f"OpenMM energy={item['energy']:.3f} kJ/mol",
            flush=True,
        )

        try:
            stdout = folder / "xtb_opt.out"
            stderr = folder / "xtb_opt.err"

            with (
                stdout.open("x") as so,
                stderr.open("x") as se,
            ):
                result = subprocess.run(
                    cmd,
                    cwd=folder,
                    env=env,
                    stdout=so,
                    stderr=se,
                    timeout=TIMEOUT_SECONDS,
                    check=False,
                )

            attempt["exit_code"] = result.returncode
            attempt["stdout_sha256"] = sha(stdout)
            attempt["stderr_sha256"] = sha(stderr)

            if result.returncode != 0:
                raise RuntimeError(
                    f"xTB exit code {result.returncode}"
                )

            check_xtb_log(stdout, stderr)

            optimized = folder / "xtbopt.xyz"

            elements_out, coords_out = xyz(optimized)

            if elements_out != item["elements"]:
                raise RuntimeError(
                    "xTB changed atom order/composition"
                )

            nc, oxygen_n, minimum, co, geometry_ok = (
                item["checker"](coords_out / 10)
            )

            if not geometry_ok:
                raise RuntimeError(
                    "Post-xTB geometry QC failed: "
                    f"N-C={nc:.3f}, "
                    f"N-O={oxygen_n:.3f}, "
                    f"nonlocal-heavy={minimum:.3f}, "
                    f"C-O={co}"
                )

            minimum_all = all_atom_min(coords_out)

            if minimum_all < 0.55:
                raise RuntimeError(
                    "Severe all-atom overlap after xTB: "
                    f"{minimum_all:.3f} Å"
                )

            bond_metrics = validate_bonds(
                item["topology"],
                item["coords"],
                coords_out,
            )

            attempt.update({
                "status": "PASS",
                "xtbopt_sha256": sha(optimized),
                "geometry_qc": {
                    "terminal_nc_angstrom": nc,
                    "terminal_n_o_min_angstrom": oxygen_n,
                    "minimum_nonlocal_heavy_angstrom":
                        minimum,
                    "minimum_all_atom_angstrom":
                        minimum_all,
                    "terminal_co_angstrom": co,
                    **bond_metrics,
                },
            })

            (
                folder / "XTB_CONVERGED_GEOMETRY_QC_PASS"
            ).touch()

            summary["selected_candidate"] = candidate
            summary["status"] = "PASS"

            save_summary(
                out / "selection.json",
                summary,
            )

            (out / "SELECTED_XTB_COMPLETE").touch()

            print(
                f"SELECTED {pid}/{candidate}: "
                "xTB convergence + geometry QC PASS",
                flush=True,
            )

            return 0

        except (
            OSError,
            ValueError,
            RuntimeError,
            subprocess.TimeoutExpired,
        ) as exc:
            attempt["status"] = "FAIL"
            attempt["reason"] = str(exc)

            (folder / "FAILED_REASON.txt").write_text(
                str(exc) + "\n",
                encoding="utf-8",
            )

            save_summary(
                out / "selection.json",
                summary,
            )

            print(
                f"FAILED {pid}/{candidate}: {exc}",
                flush=True,
            )

    summary["status"] = "FAIL"

    save_summary(
        out / "selection.json",
        summary,
    )

    print(
        f"NO VALID xTB RESULT: {pid}",
        file=sys.stderr,
        flush=True,
    )

    return 2


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise ValueError(
            "Usage: run_three_unmodified_xtb_v1.py ARRAY_INDEX"
        )

    index = int(sys.argv[1])

    if not 0 <= index < len(IDS):
        raise ValueError("Array index must be 0, 1 or 2")

    sys.exit(run(IDS[index]))
