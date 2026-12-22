#!/usr/bin/env python3
"""Two-stage GFN2 recovery of AMD18704 after observed proton transfer.

Stage 1: constrained N-H geometry optimization.
Stage 2: completely unconstrained geometry optimization.
Only stage 2 may become a preliminary final QM result.
Historical results are immutable.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

from audit_amd28_restart_topology_v2 import (
    ORIGINAL, read_xyz, sha
)
from run_amd9_non_scc_recovery_v1 import (
    BASE, XTB, MANIFEST, load_context
)
import run_amd18704_gfnff_sh_restart_v1 as oldqc

PID = "dbaasps_18704"
ROOT = Path("/data/users/dwalker/Research-Project")

DEST = BASE / "amd18704_proton_recovery_v1" / PID
PLAN = (
    ROOT / "artifacts/qm_xtb_recovery_20261009"
    / "amd18704_proton_recovery_plan_v1.json"
)
SOURCE = (
    BASE / "amd9_non_scc_recovery_v1"
    / PID / "preopt_gfnff" / "xtbopt.xyz"
)
PREVIOUS = (
    BASE / "amd18704_gfnff_sh_restart_v1"
    / PID / "result.json"
)
HISTORICAL = (
    BASE / "amd9_non_scc_recovery_v1"
    / PID / "result.json"
)

BONDS = ((320, 321), (362, 363))
NORMAL = re.compile(
    r"^\s*normal termination of xtb\s*$",
    re.I | re.M
)
CONVERGED = re.compile(
    r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
    re.I
)
NEGATIVE = re.compile(
    r"abnormal termination of xtb|"
    r"geometry optimization did not converge|"
    r"self consistent charge iterator did not converge|"
    r"scf (?:is )?not converged",
    re.I
)
CONSTRAINTS = re.compile(
    r"\b2\s+constrained\s+distances?\b",
    re.I
)


def save(path, obj):
    temp = path.with_suffix(".json.tmp")
    temp.write_text(json.dumps(obj, indent=2) + "\n")
    temp.replace(path)


def context():
    pid, meta, top, elements, original, _ = (
        load_context(2)
    )
    if pid != PID or int(meta["charge"]) != 10:
        raise ValueError("Unexpected peptide/charge")

    old9 = json.loads(HISTORICAL.read_text())
    previous = json.loads(PREVIOUS.read_text())

    if (
        old9.get("pipeline_status")
        != "NO_QC_VALID_GFN2_START"
        or previous.get("status")
        != "NOT_FINAL_QM_RESULT"
        or previous.get("final", {}).get("chemistry_qc")
        != "REVIEW"
    ):
        raise ValueError("Historical results changed")

    pre = old9["preoptimizations"]["gfnff"]
    if (
        pre["status"] != "RUN_OK"
        or pre["geometry_converged"] is not True
        or sha(SOURCE) != pre["xtbopt_sha256"]
        or sha(SOURCE) != previous["source_sha256"]
    ):
        raise ValueError("GFN-FF provenance mismatch")

    symbols, coords = read_xyz(SOURCE)
    if symbols != elements:
        raise ValueError("Source atom order mismatch")

    source_qc = oldqc.chemistry_qc(
        SOURCE, top, elements, original, meta["sequence"]
    )

    atoms = list(top.atoms())
    edges = {
        frozenset((a.index + 1, b.index + 1))
        for a, b in top.bonds()
    }

    for a, b in BONDS:
        if frozenset((a, b)) not in edges:
            raise ValueError(f"Missing N-H bond {a}-{b}")
        if (
            atoms[a-1].element.symbol != "N"
            or atoms[b-1].element.symbol != "H"
            or atoms[a-1].name != "N"
        ):
            raise ValueError(f"Incorrect atom identity {a}-{b}")
        distance = float(
            __import__("numpy").linalg.norm(
                coords[a-1] - coords[b-1]
            )
        )
        if not 0.90 <= distance <= 1.20:
            raise ValueError(
                f"Invalid starting N-H {a}-{b}: {distance}"
            )

    return meta, top, elements, original, source_qc


def snapshot():
    meta, top, elems, original, source_qc = context()

    return {
        "peptide_id": PID,
        "charge": int(meta["charge"]),
        "atom_count": len(elems),
        "source": str(SOURCE),
        "source_sha256": sha(SOURCE),
        "original_sha256": sha(
            ORIGINAL / PID / "input.xyz"
        ),
        "historical_sha256": sha(HISTORICAL),
        "previous_sha256": sha(PREVIOUS),
        "manifest_sha256": sha(MANIFEST),
        "chemistry_qc_code_sha256": sha(
            Path(oldqc.__file__).resolve()
        ),
        "source_chemistry_qc": source_qc,
    }


def prepare():
    if PLAN.exists() or DEST.exists():
        raise FileExistsError(
            "Existing recovery plan or output"
        )

    frozen = {
        "version": 1,
        "runner_sha256": sha(
            Path(__file__).resolve()
        ),
        "task": snapshot(),
        "constrained_bonds": [
            [a, b, 1.03] for a, b in BONDS
        ],
        "final_must_be_unconstrained": True,
    }

    PLAN.parent.mkdir(parents=True, exist_ok=True)

    with PLAN.open("x") as f:
        json.dump(frozen, f, indent=2)
        f.write("\n")

    print("AMD18704_PROTON_PREPARE_PASS")
    print("Charge: +10")
    print("Atoms:", frozen["task"]["atom_count"])
    print("Constrained bonds:", frozen["constrained_bonds"])
    print("PLAN:", PLAN)


def step(folder, input_xyz, charge, constrained, deadline):
    folder.mkdir(exist_ok=False)
    shutil.copyfile(input_xyz, folder / "input.xyz")

    control = (
        "$scc\n"
        " maxiterations=2000\n"
        " broydamp=0.2\n"
    )

    if constrained:
        control += (
            "$constrain\n"
            " force constant=0.20\n"
            " distance: 320, 321, 1.03\n"
            " distance: 362, 363, 1.03\n"
        )

    control += "$end\n"
    (folder / "xcontrol").write_text(control)

    cmd = [
        str(XTB), "input.xyz",
        "--gfn", "2",
        "--chrg", str(charge),
        "--uhf", "0",
        "--alpb", "water",
        "--parallel", str(
            int(os.environ.get(
                "SLURM_CPUS_PER_TASK", "4"
            ))
        ),
        "--etemp", "300",
        "--iterations", "2000",
        "--input", "xcontrol",
        "--opt", "loose",
        "--cycles", "3000",
        "--verbose",
    ]

    (folder / "command.json").write_text(
        json.dumps(cmd, indent=2) + "\n"
    )

    remaining = int(deadline - time.monotonic())
    if remaining < 180:
        return {"status": "NO_TIME"}

    limit = min(
        5 * 3600 if constrained else 17 * 3600,
        remaining
    )
    started = time.monotonic()
    timed_out = False
    rc = None

    print(
        "RUN", folder.name,
        "constrained=", constrained,
        "timeout=", limit,
        flush=True
    )

    with (
        (folder / "xtb.out").open("x") as so,
        (folder / "xtb.err").open("x") as se,
    ):
        try:
            rc = subprocess.run(
                cmd, cwd=folder,
                stdout=so, stderr=se,
                timeout=limit, check=False
            ).returncode
        except subprocess.TimeoutExpired:
            timed_out = True

    log = (
        (folder / "xtb.out").read_text(
            errors="replace"
        )
        + "\n"
        + (folder / "xtb.err").read_text(
            errors="replace"
        )
    )

    output = folder / "xtbopt.xyz"
    normal = bool(NORMAL.search(log))
    converged = bool(CONVERGED.search(log))
    negative = (
        bool(NEGATIVE.search(log))
        or (folder / "NOT_CONVERGED").exists()
    )

    constraints_detected = (
        bool(CONSTRAINTS.search(log))
        if constrained else None
    )

    valid = (
        rc == 0
        and not timed_out
        and normal
        and converged
        and not negative
        and output.is_file()
        and (
            not constrained
            or constraints_detected is True
        )
    )

    status = (
        "PASS" if valid
        else "TIMEOUT" if timed_out
        else "REVIEW"
    )

    record = {
        "status": status,
        "return_code": rc,
        "timed_out": timed_out,
        "normal_termination": normal,
        "geometry_converged": converged,
        "negative_markers": negative,
        "constraints_expected": constrained,
        "constraints_detected": constraints_detected,
        "elapsed_sec": round(
            time.monotonic() - started, 2
        ),
        "input_sha256": sha(
            folder / "input.xyz"
        ),
        "command": cmd,
    }

    if output.is_file():
        record["optimized_sha256"] = sha(output)

    return record


def run():
    plan = json.loads(PLAN.read_text())

    if (
        plan["version"] != 1
        or plan["runner_sha256"]
            != sha(Path(__file__).resolve())
        or plan["task"] != snapshot()
        or plan["constrained_bonds"]
            != [[a, b, 1.03] for a, b in BONDS]
        or plan["final_must_be_unconstrained"] is not True
    ):
        raise ValueError(
            "Frozen provenance/runner mismatch"
        )

    meta, top, elements, original, source_qc = context()

    DEST.parent.mkdir(parents=True, exist_ok=True)
    DEST.mkdir(exist_ok=False)

    report = {
        "peptide_id": PID,
        "charge": 10,
        "status": "STARTED",
        "source_sha256": sha(SOURCE),
        "source_chemistry_qc": source_qc,
        "stages": {},
        "independent_qc_required": True,
    }

    output_report = DEST / "result.json"
    save(output_report, report)

    deadline = time.monotonic() + 22.5 * 3600

    def perform(name, source, constrained):
        record = step(
            DEST / name, source, 10,
            constrained, deadline
        )

        record["chemistry_qc"] = "NOT_CHECKED"

        opt = DEST / name / "xtbopt.xyz"

        if record["status"] == "PASS":
            try:
                record["chemistry_metrics"] = (
                    oldqc.chemistry_qc(
                        opt, top, elements, original,
                        meta["sequence"]
                    )
                )
                record["chemistry_qc"] = "PASS"
            except Exception as exc:
                record["chemistry_qc"] = "REVIEW"
                record["chemistry_reason"] = str(exc)

        report["stages"][name] = record
        save(output_report, report)

        print(
            "STAGE", name,
            record["status"],
            "QC=", record["chemistry_qc"],
            flush=True
        )

        return (
            record["status"] == "PASS"
            and record["chemistry_qc"] == "PASS"
        )

    first = "constrained_gfn2_300K"
    second = "unconstrained_gfn2_300K"

    if perform(first, SOURCE, True):
        intermediate = DEST / first / "xtbopt.xyz"

        if perform(second, intermediate, False):
            final = DEST / second / "xtbopt.xyz"

            report.update({
                "status": "XTB_CONVERGED_QC_PASS",
                "selected_final": str(final),
                "selected_final_sha256": sha(final),
                "selected_arm": second,
                "constraints_removed_for_final": True,
            })

            save(output_report, report)
            print(
                "FINAL_RESULT=dbaasps_18704 "
                "XTB_CONVERGED_QC_PASS",
                flush=True
            )
            return 0

    report["status"] = "NOT_FINAL_QM_RESULT"
    save(output_report, report)

    print(
        "FINAL_RESULT=dbaasps_18704 "
        "NOT_FINAL_QM_RESULT",
        flush=True
    )
    return 3


if __name__ == "__main__":
    try:
        if len(sys.argv) != 2:
            raise ValueError(
                "Usage: --prepare | --run"
            )

        if sys.argv[1] == "--prepare":
            prepare()
        elif sys.argv[1] == "--run":
            sys.exit(run())
        else:
            raise ValueError("Unknown argument")

    except Exception as exc:
        print(
            f"FATAL {type(exc).__name__}: {exc}",
            file=sys.stderr,
            flush=True
        )
        sys.exit(2)
