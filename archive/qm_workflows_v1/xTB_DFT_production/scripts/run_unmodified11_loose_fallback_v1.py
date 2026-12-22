#!/usr/bin/env python3
"""Batch recovery for failed standard unmodified MSA-free peptides."""

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile

from run_unmodified_trajectory_scc_array_v1 import (
    ROOT, DEST as OLD, XTB, ORIGINAL, MANIFEST, read_csv,
    validate_inventory, load_xyz, sha,
)
from relax_exact_linear_recovery_conformers import (
    AA3, make_geometry_checker,
)
from run_three_unmodified_xtb_v1 import (
    validate_bonds, all_atom_min,
)

DEST = ROOT / (
    "data/qm/msa_free/xtb_recovery/"
    "unmodified11_loose_fallback_v1"
)

NORMAL = re.compile(
    r"^\s*normal termination of xtb\s*$",
    re.I | re.M,
)
CONVERGED = re.compile(
    r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED", re.I
)
SCC_FAILED = re.compile(
    r"self consistent charge iterator did not converge"
    r"|scf (?:is )?not converged"
    r"|scc.*not converged", re.I
)
GEOM_FAILED = re.compile(
    r"FAILED TO CONVERGE GEOMETRY OPTIMIZATION"
    r"|geometry optimization did not converge", re.I
)
ENERGY = re.compile(
    r"\bTOTAL ENERGY\s+([+-]?\d+(?:\.\d+)?)\s+Eh",
    re.I,
)

THREADS = str(
    int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
)


def save(path, data):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    tmp.replace(path)


def cohort():
    reports = sorted(OLD.glob("*/selection.json"))

    if len(reports) != 24:
        raise ValueError(
            f"Expected 24 historical reports, found {len(reports)}"
        )

    failed = []

    for path in reports:
        record = json.loads(path.read_text())

        if record.get("peptide_id") != path.parent.name:
            raise ValueError(f"ID mismatch: {path}")

        status = record.get("status")

        if status == "FAIL":
            failed.append(path.parent.name)
        elif status != "XTB_CONVERGED_CHEMISTRY_QC_PENDING":
            raise ValueError(
                f"Unexpected historical status: {path}: {status}"
            )

    if len(failed) != 11 or len(set(failed)) != 11:
        raise ValueError(
            f"Expected 11 distinct failed peptides: {failed}"
        )

    return sorted(failed)


def context(pid):
    ids = sorted({
        row["peptide_id"] for row in read_csv(MANIFEST)
    })

    if len(ids) != 24 or pid not in ids:
        raise ValueError(f"Invalid original cohort: {pid}")

    old_pid, meta, candidates = validate_inventory(
        ids.index(pid)
    )

    if old_pid != pid:
        raise ValueError("Inventory index mismatch")

    pdb_path = ROOT / (
        f"data/qm/msa_free/prepared/{pid}/"
        f"{pid}_pH7.4.pdb"
    )

    pdb = PDBFile(str(pdb_path))
    top = pdb.topology

    atoms = list(top.atoms())
    elements = [a.element.symbol for a in atoms]

    sequence = "".join(
        AA3[r.name] for r in top.residues()
    )

    if (
        sequence != meta["sequence"]
        or len(list(top.chains())) != 1
        or int(meta["multiplicity"]) != 1
    ):
        raise ValueError("Sequence, chain or spin mismatch")

    original_xyz = ORIGINAL / pid / "input.xyz"
    original_elements, before = load_xyz(original_xyz)

    if original_elements != elements:
        raise ValueError("Original atom mapping differs from PDB")

    pdb_coords = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    if np.linalg.norm(
        pdb_coords - before, axis=1
    ).max() > 0.025:
        raise ValueError("Original PDB/XYZ coordinate mismatch")

    checker = make_geometry_checker(top)

    return meta, candidates, top, elements, before, checker


def chemistry_qc(path, top, elements, before, checker):
    actual, after = load_xyz(path)

    if actual != elements:
        raise ValueError("Atom composition/order changed")

    nc, on, heavy, co, valid = checker(after / 10.0)

    if not valid:
        raise ValueError(
            f"Invalid free termini or nonlocal geometry: "
            f"N-C={nc:.3f}, O-N={on:.3f}, "
            f"heavy={heavy:.3f}, C-O={co}"
        )

    minimum = all_atom_min(after)

    if minimum < 0.55:
        raise ValueError(
            f"Atomic overlap: {minimum:.3f} Angstrom"
        )

    bond_metrics = validate_bonds(top, before, after)

    return {
        "terminal_nc_angstrom": round(nc, 5),
        "terminal_on_angstrom": round(on, 5),
        "min_nonlocal_heavy_angstrom": round(heavy, 5),
        "min_all_atom_angstrom": round(minimum, 5),
        "bond_metrics": bond_metrics,
    }


def valid_sources(candidates, top, elements, before, checker):
    accepted = []
    rejected = []

    for item in candidates:
        try:
            metrics = chemistry_qc(
                item["source"],
                top, elements, before, checker,
            )
            accepted.append({
                **item,
                "source_chemistry_qc": metrics,
            })
        except Exception as exc:
            rejected.append({
                "candidate": item["name"],
                "reason": str(exc),
            })

    return accepted, rejected


def run_xtb(folder, xyz, charge, method,
            cycles, max_seconds, deadline):

    folder.mkdir(exist_ok=False)
    shutil.copyfile(xyz, folder / "input.xyz")

    (folder / "xcontrol").write_text(
        "$scc\n"
        " maxiterations=2000\n"
        " broydamp=0.2\n"
        "$end\n"
    )

    command = [
        str(XTB),
        "input.xyz",
        "--chrg", str(charge),
        "--uhf", "0",
        "--parallel", THREADS,
        "--norestart",
    ]

    if method == "gfn2":
        command += [
            "--gfn", "2",
            "--alpb", "water",
            "--etemp", "300",
            "--input", "xcontrol",
            "--iterations", "2000",
        ]
    elif method == "gfn0":
        command += ["--gfn", "0"]
    elif method == "gfnff":
        command += ["--gfnff", "--alpb", "water"]
    else:
        raise ValueError(f"Unknown method: {method}")

    if cycles:
        command += [
            "--opt", "loose",
            "--cycles", str(cycles),
        ]
    else:
        command += ["--sp"]

    (folder / "command.json").write_text(
        json.dumps(command, indent=2) + "\n"
    )

    remaining = int(deadline - time.monotonic())

    if remaining < 120:
        return {
            "status": "NO_TIME_LEFT",
            "command": command,
        }

    allowed = min(max_seconds, remaining)

    print(
        f"RUN {folder.name}: {method}, "
        f"cycles={cycles}, timeout={allowed}s",
        flush=True,
    )

    start = time.monotonic()
    timed_out = False
    rc = None

    with (
        (folder / "xtb.out").open("x") as stdout,
        (folder / "xtb.err").open("x") as stderr,
    ):
        try:
            process = subprocess.run(
                command,
                cwd=folder,
                stdout=stdout,
                stderr=stderr,
                timeout=allowed,
                check=False,
            )
            rc = process.returncode
        except subprocess.TimeoutExpired:
            timed_out = True

    text = (
        (folder / "xtb.out").read_text(errors="replace")
        + "\n"
        + (folder / "xtb.err").read_text(errors="replace")
    )

    normal = bool(NORMAL.search(text))
    converged = bool(CONVERGED.search(text)) if cycles else None
    scc_failed = bool(SCC_FAILED.search(text))

    geometry_failed = (
        bool(GEOM_FAILED.search(text))
        or (folder / "NOT_CONVERGED").exists()
    )

    if timed_out:
        status = "TIMEOUT"
    elif scc_failed:
        status = "SCC_FAILED"
    elif rc != 0 or not normal:
        status = "XTB_FAILED"
    elif cycles and (not converged or geometry_failed):
        status = "GEOMETRY_NOT_CONVERGED"
    else:
        status = "CONVERGED" if cycles else "SP_PASS"

    result = {
        "method": method,
        "status": status,
        "command": command,
        "return_code": rc,
        "elapsed_seconds": round(
            time.monotonic() - start, 1
        ),
        "normal_termination": normal,
        "geometry_converged": converged,
        "timeout": timed_out,
        "input_sha256": sha(folder / "input.xyz"),
        "stdout_sha256": sha(folder / "xtb.out"),
        "stderr_sha256": sha(folder / "xtb.err"),
    }

    final = folder / "xtbopt.xyz"

    if final.is_file():
        result["xtbopt_sha256"] = sha(final)

    energies = ENERGY.findall(text)

    if energies:
        result["energy_Eh"] = float(energies[-1])

    return result


def main(index):
    ids = cohort()

    if not 0 <= index < len(ids):
        raise ValueError("Array index must be 0..10")

    pid = ids[index]

    meta, candidates, top, elements, before, checker = (
        context(pid)
    )

    sources, rejected = valid_sources(
        candidates, top, elements, before, checker
    )

    if not sources:
        raise ValueError(
            f"No chemistry-valid restart: {rejected}"
        )

    output = DEST / pid
    output.parent.mkdir(parents=True, exist_ok=True)
    output.mkdir(exist_ok=False)

    report = {
        "peptide_id": pid,
        "charge": int(meta["charge"]),
        "historical_source": str(OLD / pid),
        "source_candidates": [
            {
                "name": c["name"],
                "source": str(c["source"]),
                "source_sha256": sha(c["source"]),
                "source_chemistry_qc":
                    c["source_chemistry_qc"],
            }
            for c in sources
        ],
        "rejected_source_candidates": rejected,
        "status": "STARTED",
        "direct_loose": [],
        "preoptimizations": {},
        "singlepoints": {},
        "final_gfn2": [],
    }

    report_path = output / "result.json"
    save(report_path, report)

    # Reserve time before SLURM's 24-hour wall-time limit.
    deadline = time.monotonic() + 22.75 * 3600
    charge = int(meta["charge"])

    def check_final(stage, result):
        xyz = stage / "xtbopt.xyz"
        result["chemistry_qc"] = "NOT_CHECKED"

        if xyz.is_file():
            try:
                result["chemistry_metrics"] = chemistry_qc(
                    xyz, top, elements, before, checker
                )
                result["chemistry_qc"] = "PASS"
            except Exception as exc:
                result["chemistry_qc"] = "REVIEW"
                result["chemistry_reason"] = str(exc)

        return (
            result["status"] == "CONVERGED"
            and result["chemistry_qc"] == "PASS"
        )

    # STAGE 1: Direct GFN2 LooseOpt from historical candidates.
    for candidate in sources:
        stage = output / f"direct_{candidate['name']}"

        result = run_xtb(
            stage, candidate["source"], charge,
            "gfn2", 2000, 3 * 3600, deadline,
        )

        success = check_final(stage, result)

        result["source_candidate"] = candidate["name"]
        report["direct_loose"].append(result)

        if success:
            report["selected_final"] = str(
                stage / "xtbopt.xyz"
            )
            report["status"] = "XTB_CONVERGED_QC_PASS"

            save(report_path, report)

            print(
                f"FINAL_RESULT={pid} "
                f"XTB_CONVERGED_QC_PASS "
                f"ARM=direct_{candidate['name']}",
                flush=True,
            )
            return 0

        save(report_path, report)

    # STAGE 2: SCC-free preoptimization from same valid source.
    source = sources[0]["source"]
    preopt_candidates = []

    for method in ("gfn0", "gfnff"):
        stage = output / f"preopt_{method}"

        result = run_xtb(
            stage, source, charge,
            method, 600, 90 * 60, deadline,
        )

        result["chemistry_qc"] = "NOT_CHECKED"
        optimized = stage / "xtbopt.xyz"

        # A nonconverged PREOPT can be a valid intermediate.
        if (
            result["status"] in (
                "CONVERGED",
                "GEOMETRY_NOT_CONVERGED",
            )
            and optimized.is_file()
        ):
            try:
                result["chemistry_metrics"] = chemistry_qc(
                    optimized, top, elements, before, checker
                )
                result["chemistry_qc"] = "PASS_INTERMEDIATE"

                preopt_candidates.append(
                    (method, optimized)
                )
            except Exception as exc:
                result["chemistry_qc"] = "REVIEW"
                result["chemistry_reason"] = str(exc)

        report["preoptimizations"][method] = result
        save(report_path, report)

    # STAGE 3: GFN2 singlepoints for both valid geometries.
    ranked = []

    for method, xyz in preopt_candidates:
        stage = output / f"gfn2_sp_{method}"

        result = run_xtb(
            stage, xyz, charge,
            "gfn2", 0, 20 * 60, deadline,
        )

        report["singlepoints"][method] = result
        save(report_path, report)

        if (
            result["status"] == "SP_PASS"
            and "energy_Eh" in result
        ):
            ranked.append((
                result["energy_Eh"], method, xyz
            ))

    ranked.sort()

    # STAGE 4: GFN2 optimization of ranked candidates.
    for energy, method, xyz in ranked:
        stage = output / f"final_gfn2_{method}"

        result = run_xtb(
            stage, xyz, charge,
            "gfn2", 3000, 10 * 3600, deadline,
        )

        success = check_final(stage, result)

        result["preconditioner"] = method
        result["starting_gfn2_sp_energy_Eh"] = energy

        report["final_gfn2"].append(result)

        if success:
            report["selected_final"] = str(
                stage / "xtbopt.xyz"
            )
            report["selected_preconditioner"] = method
            report["status"] = "XTB_CONVERGED_QC_PASS"

            save(report_path, report)

            print(
                f"FINAL_RESULT={pid} "
                f"XTB_CONVERGED_QC_PASS ARM={method}",
                flush=True,
            )
            return 0

        save(report_path, report)

    report["status"] = "NOT_FINAL_QM_RESULT"
    save(report_path, report)

    print(
        f"FINAL_RESULT={pid} NOT_FINAL_QM_RESULT "
        f"preopt={len(preopt_candidates)} "
        f"singlepoints={len(ranked)}",
        flush=True,
    )

    return 3


def preflight():
    ids = cohort()
    problems = []

    for index, pid in enumerate(ids):
        try:
            _, candidates, top, elements, before, checker = (
                context(pid)
            )

            sources, rejected = valid_sources(
                candidates, top, elements, before, checker
            )

            if not sources:
                raise ValueError(
                    f"No valid restart source: {rejected}"
                )

            if (DEST / pid).exists():
                raise FileExistsError(DEST / pid)

            print(
                f"READY {index:02d}: {pid} "
                f"candidates={[c['name'] for c in sources]} "
                f"rejected={rejected}",
                flush=True,
            )

        except Exception as exc:
            problems.append((pid, str(exc)))

            print(
                f"REVIEW {index:02d}: {pid}: {exc}",
                flush=True,
            )

    print(
        f"READY: {len(ids) - len(problems)}/{len(ids)}",
        flush=True,
    )

    return 1 if problems else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(
            "Usage: script.py --check-all | ARRAY_INDEX"
        )

    if sys.argv[1] == "--check-all":
        sys.exit(preflight())

    index = int(sys.argv[1])

    if not 0 <= index < 11:
        sys.exit("Array index must be 0..10")

    try:
        sys.exit(main(index))
    except Exception as exc:
        print(
            f"FATAL: {type(exc).__name__}: {exc}",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(2)
