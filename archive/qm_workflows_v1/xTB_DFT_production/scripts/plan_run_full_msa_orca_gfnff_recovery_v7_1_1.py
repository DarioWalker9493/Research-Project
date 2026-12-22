#!/usr/bin/env python3
"""Full-MSA v7.1.1: original QC -> GFN-FF FIRE -> ORCA LooseOpt.

131 candidates from the frozen v7.1 manifest.
v6.1 timeouts and v6.2 task 21 remain excluded.
No TightOpt, no automatic chemistry release.
"""
import argparse
import csv
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import run_full_msa_xtb_gfn2_v1 as base
import run_full_msa_orca_native_gfn2_v1 as prod
import plan_run_full_msa_orca_gfnff_recovery_v7_1 as old
import plan_run_full_msa_orca_recovery_v1 as legacy
import qc_full_msa_fire_pilot_v7_1_1 as qc

ROOT = base.ROOT
MANIFEST = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_orca_gfnff_recovery_v7_1_1.csv"
)
INPUTS = ROOT / (
    "data/qm/full_msa/orca_native/recovery_v7_1_1_inputs"
)
OUTPUTS = ROOT / (
    "data/qm/full_msa/orca_native/"
    "gfnff_fire_orca_looseopt_v7_1_1"
)
XTB, ORCA = base.XTB, prod.ORCA

SUCCESS = "ORCA_LOOSEOPT_CONVERGED_CHEMISTRY_QC_PENDING"
FAIL = "ORCA_LOOSEOPT_FAIL_OR_REVIEW"

FIELDS = [
    "recovery_id", "xtb_task_id", "case_id", "peptide_id",
    "cohort", "cohort_source", "charge", "multiplicity",
    "atom_count", "original_xyz", "original_sha256",
    "original_pdb", "pdb_sha256", "input_xyz", "input_sha256",
    "v71_manifest_sha256", "v71_recovery_id",
    "runner_sha256", "qc_runner_sha256",
]

LIMITS = {
    "gfnff_fire": 3600,
    "sp_direct_300K": 7200,
    "sp_warm_1500K": 7200,
    "sp_warm_1000K": 5400,
    "sp_warm_700K": 5400,
    "sp_cool_300K": 7200,
    "looseopt_300K": 84600,
}


def need(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def save(path, obj):
    base.write_json_atomic(path, obj)


def read_plan():
    need(MANIFEST.is_file(), "Missing v7.1.1 manifest")
    side = MANIFEST.with_suffix(".sha256")
    need(
        side.is_file()
        and side.read_text().split()
        == [base.sha(MANIFEST), MANIFEST.name],
        "Manifest SHA256 invalid",
    )

    with MANIFEST.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        need(reader.fieldnames == FIELDS, "Manifest columns changed")
        rows = list(reader)

    need(len(rows) == 131, "Expected 131 candidates")
    need(
        all(int(r["recovery_id"]) == i for i, r in enumerate(rows)),
        "Task ordering changed",
    )
    need(len({r["case_id"] for r in rows}) == 131, "Duplicate cases")
    need(
        Counter(r["cohort_source"] for r in rows)
        == {"v6.2": 47, "v6.4": 84},
        "Unexpected cohort counts",
    )
    return rows


def validate(row, originals):
    src = originals[int(row["xtb_task_id"])]
    _, atoms = base.verify_case(src)

    need(
        src["input_qc_status"] == "INDEPENDENT_QC_VALIDATED",
        "Original input not QC validated",
    )
    need(
        src["xtb_case_id"] == row["case_id"]
        and src["peptide_id"] == row["peptide_id"],
        "Peptide identity mismatch",
    )
    need(
        src["xyz"] == row["original_xyz"]
        and src["xyz_sha256"] == row["original_sha256"]
        and src["pdb"] == row["original_pdb"]
        and src["pdb_sha256"] == row["pdb_sha256"],
        "Original source metadata changed",
    )
    need(
        int(src["charge"]) == int(row["charge"])
        and int(src["multiplicity"]) == int(row["multiplicity"])
        and len(atoms) == int(row["atom_count"]),
        "Charge, multiplicity or atoms differ",
    )
    need(
        row["v71_manifest_sha256"] == base.sha(old.MANIFEST),
        "v7.1 manifest changed",
    )
    need(
        row["runner_sha256"] == base.sha(Path(__file__)),
        "v7.1.1 runner changed",
    )
    need(
        row["qc_runner_sha256"] == base.sha(Path(qc.__file__)),
        "QC implementation changed",
    )

    original = base.file_under_root(
        row["original_xyz"], row["original_sha256"]
    )
    frozen = base.file_under_root(
        row["input_xyz"], row["input_sha256"]
    )
    base.file_under_root(row["original_pdb"], row["pdb_sha256"])

    need(
        base.sha(original) == base.sha(frozen)
        and base.read_xyz(frozen) == atoms,
        "Frozen input differs from original",
    )
    return frozen, atoms


def plan():
    need(not MANIFEST.exists(), "Refusing manifest overwrite")

    previous = old.read_rows()
    originals = base.read_manifest()
    need(len(previous) == 131, "Previous cohort changed")

    planned = []

    for i, prev in enumerate(previous):
        src = originals[int(prev["xtb_task_id"])]
        xyz, atoms = base.verify_case(src)

        need(
            prev["case_id"] == src["xtb_case_id"]
            and prev["peptide_id"] == src["peptide_id"]
            and prev["source_sha256"] == src["xyz_sha256"]
            and src["input_qc_status"] == "INDEPENDENT_QC_VALIDATED",
            f"Invalid original for {prev['case_id']}",
        )

        target = INPUTS / (src["xtb_case_id"] + ".xyz")

        record = {
            "recovery_id": i,
            "xtb_task_id": prev["xtb_task_id"],
            "case_id": src["xtb_case_id"],
            "peptide_id": src["peptide_id"],
            "cohort": src["cohort"],
            "cohort_source": prev["cohort_source"],
            "charge": src["charge"],
            "multiplicity": src["multiplicity"],
            "atom_count": len(atoms),
            "original_xyz": src["xyz"],
            "original_sha256": src["xyz_sha256"],
            "original_pdb": src["pdb"],
            "pdb_sha256": src["pdb_sha256"],
            "input_xyz": str(target.relative_to(ROOT)),
            "input_sha256": src["xyz_sha256"],
            "v71_manifest_sha256": base.sha(old.MANIFEST),
            "v71_recovery_id": prev["recovery_id"],
            "runner_sha256": base.sha(Path(__file__)),
            "qc_runner_sha256": base.sha(Path(qc.__file__)),
        }
        planned.append((target, xyz.read_bytes(), record))

    need(
        len({r["case_id"] for _, _, r in planned}) == 131,
        "Duplicate selected peptide",
    )

    INPUTS.mkdir(parents=True, exist_ok=True)

    for target, payload, _ in planned:
        if target.exists():
            need(
                target.read_bytes() == payload,
                f"Existing snapshot changed: {target}",
            )
        else:
            target.write_bytes(payload)

    MANIFEST.parent.mkdir(parents=True, exist_ok=True)

    with MANIFEST.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f, fieldnames=FIELDS, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(r for _, _, r in planned)

    MANIFEST.with_suffix(".sha256").write_text(
        f"{base.sha(MANIFEST)}  {MANIFEST.name}\n"
    )

    print(
        "V7_1_1_PLAN_PASS 131/131 "
        "ORIGINAL_QC_INPUTS 47+84 NO_QM_EXECUTED"
    )


def execute(cmd, folder, env, seconds, label):
    with (
        (folder / f"{label}.out").open("xb") as stdout,
        (folder / f"{label}.err").open("xb") as stderr,
    ):
        proc = subprocess.Popen(
            cmd,
            cwd=folder,
            env=env,
            stdout=stdout,
            stderr=stderr,
            start_new_session=True,
        )
        try:
            return proc.wait(timeout=seconds), False
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass

            try:
                proc.wait(timeout=20)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                proc.wait()

            return proc.returncode, True


def orca_input(row, temp, loose=False):
    lines = [
        "! Native-GFN2-xTB ALPB(Water)"
        + (" LooseOpt" if loose else ""),
        "%maxcore 5500",
        "%pal",
        "  nprocs 16",
        "end",
        "%scf",
        f"  SmearTemp {temp}",
        "  MaxIter 250",
        "end",
    ]
    if loose:
        lines += ["%geom", "  MaxIter 1400", "end"]

    lines += [
        f'* xyzfile {row["charge"]} '
        f'{row["multiplicity"]} input.xyz',
        "",
    ]
    return "\n".join(lines)


def salvage(out, expected, record):
    folder = out / "looseopt_300K"

    for name in ("orca_trj.xyz", "orca.xyz"):
        source = folder / name
        contents, nframes = legacy.saved_frames(source, expected)

        if not contents:
            continue

        dest = out / "looseopt_last_frame_REVIEW.xyz"
        dest.write_text(contents)

        record.update(
            intermediate_xyz=str(dest.relative_to(ROOT)),
            intermediate_sha256=base.sha(dest),
            intermediate_frames=nframes,
            intermediate_status="REVIEW_NOT_CONVERGED",
        )
        print(
            "SALVAGED_LAST_FRAME_REVIEW",
            nframes, name, flush=True
        )
        return


def run(row):
    source, expected = validate(row, base.read_manifest())

    need(
        int(os.environ.get("SLURM_NTASKS", "0")) == 16,
        "Requires 16 ORCA MPI ranks",
    )
    need(
        XTB.is_file() and ORCA.is_file(),
        "Missing xTB/ORCA executable",
    )

    out = OUTPUTS / row["case_id"]
    out.parent.mkdir(parents=True, exist_ok=True)
    out.mkdir(exist_ok=False)

    record = dict(row)
    record.update(
        status="STARTED",
        mpi_ranks=16,
        gfnff_threads=8,
        maxcore_MB=5500,
        chemistry_release="NO",
        conformer_selection="NONE",
        stages=[],
        manifest_sha256=base.sha(MANIFEST),
        orca_binary_sha256=base.sha(ORCA),
        xtb_binary_sha256=base.sha(XTB),
        job_id=os.environ.get("SLURM_JOB_ID", ""),
        started_epoch=time.time(),
    )

    result_path = out / "result.json"
    save(result_path, record)

    # 23.5 h total calculation budget, leaving 30 min SLURM margin.
    deadline = time.monotonic() + 84600

    env = os.environ.copy()
    env.update(
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )

    def stage(
        name, geometry, program="orca", temp=None,
        loose=False, restart=None
    ):
        folder = out / name
        folder.mkdir(exist_ok=False)
        shutil.copyfile(geometry, folder / "input.xyz")

        need(
            base.read_xyz(folder / "input.xyz") == expected,
            "Atom order differs",
        )

        if program == "xtb":
            (folder / "xcontrol").write_text(
                "$opt\n engine=inertial\n$end\n"
            )

            cmd = [
                str(XTB), "input.xyz",
                "--gfnff", "--alpb", "water",
                "--chrg", str(row["charge"]),
                "--uhf", "0",
                "--parallel", "8",
                "--norestart",
                "--opt", "loose",
                "--cycles", "600",
                "--input", "xcontrol",
            ]
            label = "xtb"

        else:
            (folder / "orca.inp").write_text(
                orca_input(row, temp, loose)
            )

            if restart is not None:
                shutil.copyfile(restart, folder / "orca.xtbw")

            cmd = [str(ORCA), "orca.inp"]
            label = "orca"

        available = max(
            0, int(deadline - time.monotonic())
        )
        seconds = min(available, LIMITS[name])

        detail = {
            "name": name,
            "status": "STARTED",
            "program": program,
            "temp_K": temp,
            "geometry_optimization": loose or program == "xtb",
            "command": cmd,
            "limit_seconds": seconds,
            "input_sha256": base.sha(folder / "input.xyz"),
            "restart_sha256": (
                base.sha(restart) if restart else None
            ),
            "started_epoch": time.time(),
        }
        record["stages"].append(detail)
        save(result_path, record)

        try:
            need(seconds >= 120, "No time remaining")

            child_env = env.copy()
            if program == "xtb":
                child_env.update(
                    OMP_NUM_THREADS="8",
                    MKL_NUM_THREADS="8",
                    OMP_MAX_ACTIVE_LEVELS="1",
                    OMP_STACKSIZE="4G",
                    OMP_DYNAMIC="FALSE",
                )

            print(
                "STAGE_START",
                row["case_id"], name, seconds,
                flush=True
            )

            rc, timed_out = execute(
                cmd, folder, child_env, seconds, label
            )
            detail.update(
                exit_code=rc, timed_out=timed_out
            )

            logs = (
                (folder / f"{label}.out")
                .read_text(errors="replace")
                + "\n"
                + (folder / f"{label}.err")
                .read_text(errors="replace")
            )

            need(
                not timed_out and rc == 0,
                f"{name}: exit={rc} timed_out={timed_out}",
            )

            if program == "xtb":
                need(
                    re.search(
                        r"normal termination of xtb",
                        logs, re.I
                    )
                    and re.search(
                        r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
                        logs, re.I
                    )
                    and not (folder / "NOT_CONVERGED").exists(),
                    "GFN-FF FIRE did not converge",
                )
                product = folder / "xtbopt.xyz"

            else:
                need(
                    "ORCA TERMINATED NORMALLY" in logs
                    and "SCF NOT CONVERGED" not in logs
                    and "ORCA finished by error termination" not in logs,
                    "ORCA SCF not converged",
                )

                product = folder / (
                    "orca.xyz" if loose else "orca.xtbw"
                )

                if loose:
                    need(
                        re.search(
                            r"OPTIMIZATION HAS CONVERGED",
                            logs, re.I
                        )
                        and "Geometry optimization failed" not in logs,
                        "ORCA LooseOpt not converged",
                    )

            need(
                product.is_file()
                and product.stat().st_size > 0,
                "Expected stage output missing",
            )

            if program == "xtb" or loose:
                need(
                    base.read_xyz(product) == expected,
                    "Output atom order differs",
                )

            detail.update(
                status="COMPLETED",
                output_sha256=base.sha(product),
                output_file=str(product.relative_to(ROOT)),
            )
            return product

        except (ValueError, RuntimeError, OSError) as exc:
            detail.update(
                status="FAILED",
                failure_reason=(
                    f"{type(exc).__name__}: {exc}"
                ),
            )
            print(
                "STAGE_FAILED",
                row["case_id"], name, str(exc),
                flush=True
            )
            return None

        finally:
            detail["finished_epoch"] = time.time()

            for ext in ("out", "err"):
                p = folder / f"{label}.{ext}"
                if p.is_file():
                    detail[f"{label}_{ext}_sha256"] = base.sha(p)

            save(result_path, record)

    try:
        # Identical starting point for all 131 candidates.
        ff = stage(
            "gfnff_fire", source, program="xtb"
        )
        need(ff is not None, "GFN-FF/FIRE failed")

        # Reuse the geometry QC developed and tested in this project.
        qc.validate(row["case_id"], ff)
        record["gfnff_geometry_qc"] = (
            "PILOT_TOPOLOGY_SCREEN_PASS"
        )
        save(result_path, record)

        def sp(name, temperature, wave=None):
            return stage(
                name, ff, temp=temperature, restart=wave
            )

        # First try the electronically simplest route.
        wave = sp("sp_direct_300K", 300)

        # Fallback: staged temperature cooling.
        if wave is None:
            wave = sp("sp_warm_1500K", 1500)
            need(wave is not None, "1500 K SCF failed")

            wave = sp("sp_warm_1000K", 1000, wave)
            need(wave is not None, "1000 K SCF failed")

            wave = sp("sp_warm_700K", 700, wave)
            need(wave is not None, "700 K SCF failed")

            wave = sp("sp_cool_300K", 300, wave)
            need(wave is not None, "300 K SCF failed")

        # Only LooseOpt, deliberately no TightOpt.
        result = stage(
            "looseopt_300K",
            ff,
            temp=300,
            loose=True,
            restart=wave,
        )
        need(
            result is not None,
            "ORCA LooseOpt failed or timed out",
        )

        shutil.copyfile(
            result, out / "orca_looseopt.xyz"
        )

        qc.validate(
            row["case_id"], out / "orca_looseopt.xyz"
        )

        record.update(
            status=SUCCESS,
            selected_looseopt_xyz=str(
                (out / "orca_looseopt.xyz").relative_to(ROOT)
            ),
            selected_looseopt_sha256=base.sha(
                out / "orca_looseopt.xyz"
            ),
            geometry_screen="PASS",
            chemistry_release="NO",
        )

        (out / SUCCESS).touch(exist_ok=False)

    except (ValueError, RuntimeError, OSError) as exc:
        record.update(
            status=FAIL,
            failure_reason=(
                f"{type(exc).__name__}: {exc}"
            ),
        )

        (out / "FAILED_REASON.txt").write_text(
            record["failure_reason"] + "\n"
        )

        # Preserve a complete trajectory frame if present.
        # Never classify a salvaged frame as converged.
        try:
            salvage(out, expected, record)
        except Exception as subexc:
            record["salvage_error"] = str(subexc)

    finally:
        record["finished_epoch"] = time.time()
        record["elapsed_sec"] = round(
            record["finished_epoch"]
            - record["started_epoch"], 1
        )
        save(result_path, record)

    print(
        "FINAL", row["case_id"],
        record["status"], flush=True
    )
    return 0 if record["status"] == SUCCESS else 2


def collect(rows):
    overall, steps = Counter(), Counter()

    for row in rows:
        path = OUTPUTS / row["case_id"] / "result.json"
        result = (
            json.loads(path.read_text())
            if path.is_file() else {}
        )

        overall[result.get("status", "NOT_RUN")] += 1

        for info in result.get("stages", []):
            steps[info["name"], info["status"]] += 1

    print("FULL-MSA v7.1.1 | FIRE -> ORCA LooseOpt")
    print("TOTAL:", len(rows))
    print("OVERALL:", dict(overall))
    print("STAGES:", dict(sorted(steps.items())))
    print("NO_CHEMISTRY_RELEASE; NO_TIGHTOPT")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--plan", action="store_true")
    group.add_argument("--preflight", action="store_true")
    group.add_argument("--collect", action="store_true")
    group.add_argument("--task-id", type=int)
    args = parser.parse_args()

    if args.plan:
        plan()
        return 0

    rows = read_plan()

    if args.preflight:
        originals = base.read_manifest()
        for row in rows:
            validate(row, originals)
        need(
            ORCA.is_file() and XTB.is_file(),
            "Missing ORCA/xTB executable",
        )
        print(
            "V7_1_1_PREFLIGHT_PASS 131/131; NO_QM_EXECUTED"
        )

    elif args.collect:
        collect(rows)

    else:
        need(
            args.task_id is not None
            and 0 <= args.task_id < len(rows),
            "Expected array task 0..130",
        )
        return run(rows[args.task_id])

    return 0


if __name__ == "__main__":
    sys.exit(main())
