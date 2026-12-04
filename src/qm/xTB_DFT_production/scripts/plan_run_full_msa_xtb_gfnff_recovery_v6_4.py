#!/usr/bin/env python3
"""Full-MSA v6.4: GFN-FF -> GFN2(1500K SP) -> GFN2(300K TightOpt)."""

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import run_full_msa_xtb_gfn2_v1 as base
import plan_run_full_msa_xtb_gfn0_recovery_v6_3 as old

ROOT = base.ROOT
MANIFEST = ROOT / "artifacts/qm_full_msa/full_msa_xtb_gfnff_recovery_v6_4.csv"
INPUTS = ROOT / "data/qm/full_msa/xtb/gfnff_recovery_v6_4_inputs"
OUTPUTS = ROOT / "data/qm/full_msa/xtb/gfnff_gfn2_recovery_v6_4"

COLUMNS = old.FIELDS + [
    "v63_manifest_sha256",
    "v63_result_sha256",
    "v64_runner_sha256",
]

SUCCESS = base.STATUS_PASS
FAIL = "XTB_FAIL_OR_REVIEW"

def need(condition, message):
    if not condition:
        raise RuntimeError(message)

def read_json(path):
    return json.loads(path.read_text()) if path.is_file() else {}

def tail(path, n=2_000_000):
    if not path.is_file():
        return ""
    with path.open("rb") as f:
        f.seek(max(0, path.stat().st_size - n))
        return f.read().decode("utf-8", errors="replace")

def verify_failure(row):
    case = row["case_id"]
    result_path = old.OUTPUTS / case / "result.json"
    record = read_json(result_path)

    need(
        record.get("case_id") == case
        and record.get("status") == FAIL
        and record.get("failure_reason")
            == "RuntimeError: gfn0_preopt: xTB exit code 1"
        and record.get("recovery_manifest_sha256")
            == base.sha(old.MANIFEST)
        and len(record.get("stages", [])) == 1
        and record["stages"][0].get("name") == "gfn0_preopt"
        and record["stages"][0].get("status") == "FAILED",
        f"Unexpected v6.3 outcome: {case}"
    )

    need(
        "Parameter file param_gfn0-xtb.txt not found" in tail(
            old.OUTPUTS / case / "gfn0_preopt/xtb.out", 10_000
        ),
        f"Unexpected v6.3 error log: {case}"
    )
    return result_path

def plan():
    need(not MANIFEST.exists(), f"Refusing overwrite: {MANIFEST}")

    queue = subprocess.run(
        [
            "squeue", "-h", "-r",
            "-u", os.environ.get("USER", "dwalker"),
            "-o", "%i",
        ],
        capture_output=True,
        text=True,
        check=True,
        timeout=60,
    )

    active = [
        job.strip()
        for job in queue.stdout.splitlines()
        if (
            job.strip() == "21901852"
            or job.strip().startswith("21901852_")
        )
    ]

    need(
        not active,
        f"Previous v6.3 array still active: {active}"
    )

    previous_rows = old.read_plan()
    sources = base.read_manifest()
    need(len(previous_rows) == 84, "Expected 84 previous rows")

    planned, snapshots = [], []

    for i, oldrow in enumerate(previous_rows):
        need(int(oldrow["recovery_id"]) == i, "Unexpected task index")
        old.verify(oldrow, sources)
        result_path = verify_failure(oldrow)

        source = ROOT / oldrow["restart_xyz"]
        target = INPUTS / (oldrow["case_id"] + ".xyz")
        payload = source.read_bytes()

        row = dict(oldrow)
        row.update(
            restart_source=oldrow["restart_xyz"],
            restart_source_sha256=oldrow["restart_sha256"],
            restart_xyz=str(target.relative_to(ROOT)),
            restart_sha256=base.sha(source),
            v63_manifest_sha256=base.sha(old.MANIFEST),
            v63_result_sha256=base.sha(result_path),
            v64_runner_sha256=base.sha(Path(__file__)),
        )

        planned.append(row)
        snapshots.append((target, payload))

    need(
        len({r["case_id"] for r in planned}) == 84,
        "Duplicate cases"
    )

    INPUTS.mkdir(parents=True, exist_ok=True)

    for target, payload in snapshots:
        if target.exists():
            need(
                target.read_bytes() == payload,
                f"Snapshot changed: {target}"
            )
        else:
            with target.open("xb") as f:
                f.write(payload)

    MANIFEST.parent.mkdir(parents=True, exist_ok=True)

    with MANIFEST.open("x", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f, fieldnames=COLUMNS, lineterminator="\n"
        )
        w.writeheader()
        w.writerows(planned)

    MANIFEST.with_suffix(".sha256").write_text(
        f"{base.sha(MANIFEST)}  {MANIFEST.name}\n"
    )

    print("V6_4_PLAN_PASS 84/84")
    print("PREVIOUS_GFN0_PARAMETER_FAILURES=84")
    print("ARRAY=0-83; GFNFF_600 -> GFN2_1500K -> GFN2_300K")
    print("NO_QM_EXECUTED; NO_CHEMISTRY_RELEASE")

def read_plan():
    rows = old.read_sha_manifest(MANIFEST, 84)
    need(
        all(int(r["recovery_id"]) == i for i, r in enumerate(rows)),
        "Invalid task ordering"
    )
    need(len({r["case_id"] for r in rows}) == 84, "Duplicate cases")
    return rows

def verify(row, sources):
    xyz, elements = old.verify(row, sources)
    result_path = old.OUTPUTS / row["case_id"] / "result.json"

    need(
        row["v63_manifest_sha256"] == base.sha(old.MANIFEST)
        and result_path.is_file()
        and row["v63_result_sha256"] == base.sha(result_path)
        and row["v64_runner_sha256"] == base.sha(Path(__file__)),
        f"Frozen provenance mismatch: {row['case_id']}"
    )

    need(
        read_json(result_path).get("status") == FAIL,
        f"Previous status changed: {row['case_id']}"
    )
    return xyz, elements

def run(row):
    xyz, elements = verify(row, base.read_manifest())

    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "0"))
    timeout = int(os.environ.get("XTB_TIMEOUT_SECONDS", "82800"))

    need(
        cpus == 8 and 60 <= timeout <= 82800,
        "Invalid CPU/time allocation"
    )
    need(
        base.XTB.is_file() and os.access(base.XTB, os.X_OK),
        "xTB unavailable"
    )

    out = OUTPUTS / row["case_id"]
    out.parent.mkdir(parents=True, exist_ok=True)
    need(not out.exists(), f"Refusing overwrite: {out}")
    out.mkdir(exist_ok=False)

    shutil.copyfile(xyz, out / "input.xyz")
    need(
        base.sha(out / "input.xyz") == row["restart_sha256"],
        "Copied input mismatch"
    )

    record = dict(row)
    record.update(
        status="STARTED",
        method="GFNFF_ALPB_water_600_GFN2_1500K_SP_300K_TightOpt",
        manifest_sha256=base.EXPECTED_MANIFEST_SHA256,
        recovery_manifest_sha256=base.sha(MANIFEST),
        runner_sha256=base.sha(Path(__file__)),
        xtb_binary_sha256=base.sha(base.XTB),
        cpus=cpus,
        timeout_seconds=timeout,
        slurm_job_id=os.environ.get("SLURM_JOB_ID", ""),
        slurm_array_task_id=os.environ.get("SLURM_ARRAY_TASK_ID", ""),
        chemistry_release="NO",
        conformer_selection="NONE",
        started_epoch=time.time(),
        stages=[],
        warm_restart_used=False,
    )
    base.write_json_atomic(out / "result.json", record)

    env = os.environ.copy()
    env.update(
        OMP_NUM_THREADS=str(cpus),
        MKL_NUM_THREADS=str(cpus),
        OPENBLAS_NUM_THREADS="1",
        OMP_MAX_ACTIVE_LEVELS="1",
        OMP_STACKSIZE="4G",
        PYTHONDONTWRITEBYTECODE="1",
    )

    stages = [
        ("gfnff_preopt", "ff", None, "loose"),
        ("gfn2_warm_1500K", "gfn2", 1500, None),
        ("gfn2_final_300K", "gfn2", 300, "tight"),
    ]

    deadline = time.monotonic() + timeout
    geometry = xyz
    electronic_restart = None
    failure = None

    try:
        for name, method, etemp, optimization in stages:
            folder = out / name
            folder.mkdir(exist_ok=False)
            shutil.copyfile(geometry, folder / "input.xyz")

            need(
                base.read_xyz(folder / "input.xyz") == elements,
                f"{name}: element order invalid"
            )

            restart_input = None

            if method == "gfn2":
                (folder / "xcontrol.inp").write_text(
                    "$scc\n"
                    " maxiterations=2000\n"
                    " broydamp=0.2\n"
                    "$end\n"
                )

            if (
                name == "gfn2_final_300K"
                and electronic_restart is not None
            ):
                shutil.copyfile(
                    electronic_restart, folder / "xtbrestart"
                )
                restart_input = base.sha(folder / "xtbrestart")

            command = [
                str(base.XTB), "input.xyz",
                "--chrg", str(int(row["charge"])),
                "--uhf", "0",
                "--parallel", str(cpus),
                "--restart" if restart_input else "--norestart",
            ]

            if method == "ff":
                command += ["--gfnff", "--alpb", "water"]
            else:
                command += [
                    "--gfn", "2",
                    "--alpb", "water",
                    "--etemp", str(etemp),
                    "--input", "xcontrol.inp",
                    "--iterations", "2000",
                ]

            if optimization is not None:
                command += [
                    "--opt", optimization,
                    "--cycles", "600" if method == "ff" else "3000",
                ]
            else:
                command += ["--sp"]

            stage = dict(
                name=name,
                status="STARTED",
                method=method,
                electronic_temperature_K=etemp,
                optimization=optimization or "SINGLE_POINT",
                command=command,
                input_sha256=base.sha(folder / "input.xyz"),
                restart_input_sha256=restart_input,
                started_epoch=time.time(),
            )
            record["stages"].append(stage)
            base.write_json_atomic(out / "result.json", record)

            remaining = deadline - time.monotonic()
            need(remaining > 60, "Total time budget exhausted")

            print(
                "STAGE_START", row["case_id"], name, flush=True
            )

            try:
                with (folder / "xtb.out").open("xb") as so, \
                     (folder / "xtb.err").open("xb") as se:
                    completed = subprocess.run(
                        command,
                        cwd=folder,
                        env=env,
                        stdout=so,
                        stderr=se,
                        timeout=remaining,
                        check=False,
                    )

                stage["exit_code"] = completed.returncode
                need(
                    completed.returncode == 0,
                    f"{name}: xTB exit code {completed.returncode}"
                )

                log = (
                    tail(folder / "xtb.out")
                    + "\n"
                    + tail(folder / "xtb.err")
                )

                need(
                    re.search(
                        r"\bnormal termination of xtb\b",
                        log, re.I
                    ),
                    f"{name}: Normal termination missing"
                )
                need(
                    not re.search(
                        r"abnormal termination of xtb|"
                        r"self consistent charge iterator did not converge|"
                        r"scf is not converged|"
                        r"geometry optimization did not converge",
                        log, re.I
                    ),
                    f"{name}: Failure marker present"
                )

                if optimization is not None:
                    need(
                        re.search(
                            r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
                            log, re.I
                        ),
                        f"{name}: Geometry not converged"
                    )

                    optimized = folder / "xtbopt.xyz"
                    need(
                        optimized.is_file()
                        and base.read_xyz(optimized) == elements,
                        f"{name}: Invalid optimized XYZ"
                    )

                    stage["optimized_xyz_sha256"] = base.sha(
                        optimized
                    )
                    geometry = optimized

                else:
                    restart = folder / "xtbrestart"

                    if (
                        restart.is_file()
                        and restart.stat().st_size > 0
                    ):
                        electronic_restart = restart
                        stage["electronic_restart_sha256"] = (
                            base.sha(restart)
                        )
                    else:
                        electronic_restart = None
                        stage["warning"] = (
                            "No electronic restart file: "
                            "300K stage will use fresh SCF"
                        )

                if name == "gfn2_final_300K":
                    record["warm_restart_used"] = (
                        restart_input is not None
                    )

                stage["status"] = "COMPLETED"

            finally:
                stage["finished_epoch"] = time.time()

                for filename, key in (
                    ("xtb.out", "stdout_sha256"),
                    ("xtb.err", "stderr_sha256"),
                ):
                    p = folder / filename
                    if p.is_file():
                        stage[key] = base.sha(p)

                base.write_json_atomic(
                    out / "result.json", record
                )

            print(
                "STAGE_COMPLETED", row["case_id"], name,
                flush=True
            )

        final = out / "gfn2_final_300K/xtbopt.xyz"
        shutil.copyfile(final, out / "xtbopt.xyz")

        need(
            base.read_xyz(out / "xtbopt.xyz") == elements,
            "Final element order mismatch"
        )

        record["xtbopt_xyz_sha256"] = base.sha(
            out / "xtbopt.xyz"
        )
        record["status"] = SUCCESS
        (out / SUCCESS).touch(exist_ok=False)

    except (
        OSError, ValueError, RuntimeError,
        subprocess.TimeoutExpired
    ) as exc:
        failure = f"{type(exc).__name__}: {exc}"
        record["status"] = FAIL
        record["failure_reason"] = failure

        if record["stages"]:
            last = record["stages"][-1]
            if last["status"] == "STARTED":
                last["status"] = "FAILED"

        (out / "FAILED_REASON.txt").write_text(
            failure + "\n"
        )

    finally:
        record["finished_epoch"] = time.time()
        record["elapsed_seconds"] = round(
            record["finished_epoch"] - record["started_epoch"], 2
        )
        base.write_json_atomic(out / "result.json", record)

    print(
        record["status"],
        row["case_id"],
        row["peptide_id"],
        failure or "",
        flush=True,
    )
    return 0 if record["status"] == SUCCESS else 2

def collect(rows):
    counts = Counter()
    stages = Counter()
    reasons = Counter()

    for row in rows:
        result = read_json(
            OUTPUTS / row["case_id"] / "result.json"
        )

        if result:
            need(
                result.get("recovery_manifest_sha256")
                    == base.sha(MANIFEST),
                f"Invalid result provenance: {row['case_id']}"
            )

        counts[result.get("status", "NOT_RUN")] += 1

        for stage in result.get("stages", []):
            stages[(stage["name"], stage["status"])] += 1

        if result.get("failure_reason"):
            reasons[result["failure_reason"]] += 1

    print("===== FULL-MSA GFNFF RECOVERY V6.4 =====")
    print("TOTAL:", len(rows))
    print("STATUS:", dict(counts))
    print("STAGES:")

    for (name, status), n in sorted(stages.items()):
        print(f"  {name:<24} {status:<12} {n:4d}")

    print("FAILURE_REASONS:")
    for reason, n in reasons.most_common(8):
        print(f"  {n:3d} {reason}")

    print("NO_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    cmd = parser.add_mutually_exclusive_group(required=True)
    cmd.add_argument("--plan", action="store_true")
    cmd.add_argument("--preflight", action="store_true")
    cmd.add_argument("--collect", action="store_true")
    cmd.add_argument("--task-id", type=int)
    args = parser.parse_args()

    if args.plan:
        plan()
        return 0

    rows = read_plan()

    if args.preflight:
        sources = base.read_manifest()
        for row in rows:
            verify(row, sources)
        need(
            base.XTB.is_file()
            and os.access(base.XTB, os.X_OK),
            "xTB executable unavailable"
        )
        print("V6_4_PREFLIGHT_PASS 84/84; NO_QM_EXECUTED")

    elif args.collect:
        collect(rows)

    else:
        need(
            args.task_id is not None
            and 0 <= args.task_id < 84,
            "Task ID must be 0..83"
        )
        return run(rows[args.task_id])

    return 0

if __name__ == "__main__":
    sys.exit(main())
