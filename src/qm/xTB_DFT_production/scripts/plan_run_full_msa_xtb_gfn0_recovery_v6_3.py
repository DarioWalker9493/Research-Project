#!/usr/bin/env python3
"""84-case GFN0 -> GFN2 high-T SCC -> GFN2 300K TightOpt recovery."""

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
import plan_run_full_msa_orca_scf_recovery_v3 as v3
import plan_run_full_msa_xtb_scf_recovery_v5 as v5
import run_full_msa_orca_native_gfn2_v1 as prod

ROOT = base.ROOT
MANIFEST = ROOT / "artifacts/qm_full_msa/full_msa_xtb_gfn0_recovery_v6_3.csv"
INPUTS = ROOT / "data/qm/full_msa/xtb/gfn0_recovery_v6_3_inputs"
OUTPUTS = ROOT / "data/qm/full_msa/xtb/gfn0_gfn2_recovery_v6_3"

SUCCESS = base.STATUS_PASS
FAIL = "XTB_FAIL_OR_REVIEW"
OLD_JOB = "21894792"

FIELDS = [
    "recovery_id", "xtb_task_id", "case_id", "peptide_id",
    "cohort", "charge", "multiplicity", "atom_count",
    "source_sha256", "restart_source", "restart_source_sha256",
    "restart_xyz", "restart_sha256",
    "v3_manifest_sha256", "v5_manifest_sha256",
    "v5_status", "v5_result_sha256",
]


def need(ok, message):
    if not ok:
        raise RuntimeError(message)


def read_json(path):
    return json.loads(path.read_text()) if path.is_file() else {}


def check_no_active_v5():
    p = subprocess.run(
        ["squeue", "-h", "-r", "-u",
         os.environ.get("USER", "dwalker"), "-o", "%i"],
        capture_output=True, text=True, timeout=60, check=True
    )
    active = [
        item.strip() for item in p.stdout.splitlines()
        if item.strip() == OLD_JOB
        or item.strip().startswith(OLD_JOB + "_")
    ]
    need(not active, f"Previous v5 tasks active: {active}")


def read_sha_manifest(path, expected):
    sidecar = path.with_suffix(".sha256")
    need(
        path.is_file()
        and sidecar.is_file()
        and sidecar.read_text().split()
            == [base.sha(path), path.name],
        f"Frozen manifest checksum mismatch: {path}"
    )
    with path.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    need(len(rows) == expected, f"Unexpected row count: {path}")
    return rows


def plan():
    need(not MANIFEST.exists(), f"Refusing overwrite: {MANIFEST}")
    check_no_active_v5()

    v3rows = v3.read_plan()
    v5rows = v5.read_plan()
    sources = base.read_manifest()

    need(len(v3rows) == len(v5rows) == 84, "Expected 84 cases")

    # The 121 cases already assigned to v6.1/v6.2 must stay excluded.
    v61 = read_sha_manifest(
        ROOT / "artifacts/qm_full_msa/full_msa_orca_recovery_v6_1.csv",
        72
    )
    v62 = read_sha_manifest(
        ROOT / "artifacts/qm_full_msa/full_msa_orca_recovery_v6_2.csv",
        49
    )
    excluded = {r["case_id"] for r in v61 + v62}
    need(len(excluded) == 121, "v6.1/v6.2 cohort overlap")

    planned, snapshots = [], []
    counts = Counter()

    for i, (old, old5) in enumerate(zip(v3rows, v5rows)):
        source = sources[int(old["xtb_task_id"])]
        case = old["case_id"]
        _, elements = base.verify_case(source)

        need(
            int(old["recovery_id"]) == i
            and int(old5["recovery_id"]) == i
            and old5["case_id"] == case
            and source["xtb_case_id"] == case
            and source["peptide_id"] == old["peptide_id"]
            and source["xyz_sha256"] == old["source_sha256"]
            and old5["restart_sha256"] == old["restart_sha256"]
            and case not in excluded,
            f"Cross-manifest mismatch: {case}"
        )

        prior_v3 = read_json(
            v3.OUTPUTS / case / "result.json"
        )
        need(
            prior_v3.get("status") in {prod.FAIL, "STARTED"}
            and prior_v3.get("case_id") == case,
            f"Unexpected prior v3 status: {case}"
        )

        oldresult = v5.OUTPUTS / case / "result.json"
        result = read_json(oldresult)
        status = result.get("status")

        need(
            status in {FAIL, "STARTED"}
            and result.get("case_id") == case
            and result.get("peptide_id") == source["peptide_id"]
            and result.get("recovery_manifest_sha256")
                == base.sha(v5.MANIFEST),
            f"Unexpected prior v5 result: {case}"
        )
        counts[status] += 1

        original = ROOT / old["restart_xyz"]
        need(
            original.is_file()
            and base.sha(original) == old["restart_sha256"]
            and base.read_xyz(original) == elements,
            f"Invalid frozen ORCA v3 geometry: {case}"
        )

        target = INPUTS / f"{case}.xyz"
        payload = original.read_bytes()
        snapshots.append((target, payload))

        planned.append({
            "recovery_id": i,
            "xtb_task_id": source["xtb_task_id"],
            "case_id": case,
            "peptide_id": source["peptide_id"],
            "cohort": source["cohort"],
            "charge": source["charge"],
            "multiplicity": source["multiplicity"],
            "atom_count": source["atom_count"],
            "source_sha256": source["xyz_sha256"],
            "restart_source": str(original.relative_to(ROOT)),
            "restart_source_sha256": base.sha(original),
            "restart_xyz": str(target.relative_to(ROOT)),
            "restart_sha256": base.sha(original),
            "v3_manifest_sha256": base.sha(v3.MANIFEST),
            "v5_manifest_sha256": base.sha(v5.MANIFEST),
            "v5_status": status,
            "v5_result_sha256": base.sha(oldresult),
        })

    need(
        counts == {FAIL: 80, "STARTED": 4},
        f"Prior v5 results changed: {dict(counts)}"
    )
    need(
        len(planned) == len({r["case_id"] for r in planned}) == 84,
        "Expected 84 unique cases"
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
        writer = csv.DictWriter(
            f, fieldnames=FIELDS, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(planned)

    MANIFEST.with_suffix(".sha256").write_text(
        f"{base.sha(MANIFEST)}  {MANIFEST.name}\n"
    )

    print("V6_3_PLAN_PASS 84/84")
    print("PRIOR_V5:", dict(counts))
    print("ARRAY=0-83; GFN0_PREOPT -> GFN2_1500K -> GFN2_300K")
    print("NO_QM_EXECUTED")


def read_plan():
    rows = read_sha_manifest(MANIFEST, 84)
    need(
        all(int(r["recovery_id"]) == i
            for i, r in enumerate(rows)),
        "Non-contiguous task IDs"
    )
    need(
        len({r["case_id"] for r in rows}) == 84,
        "Duplicate cases"
    )
    return rows


def verify(row, sources):
    src = sources[int(row["xtb_task_id"])]
    case = row["case_id"]
    _, elements = base.verify_case(src)

    need(
        src["xtb_case_id"] == case
        and src["peptide_id"] == row["peptide_id"]
        and src["xyz_sha256"] == row["source_sha256"]
        and int(src["charge"]) == int(row["charge"])
        and int(src["multiplicity"]) == int(row["multiplicity"])
        and len(elements) == int(row["atom_count"]),
        f"Input metadata mismatch: {case}"
    )

    restart = ROOT / row["restart_xyz"]
    original = ROOT / row["restart_source"]
    prior_v5 = v5.OUTPUTS / case / "result.json"

    need(
        restart.is_file()
        and original.is_file()
        and base.sha(restart) == row["restart_sha256"]
        and base.sha(original) == row["restart_source_sha256"]
        and base.read_xyz(restart) == elements
        and restart.read_bytes() == original.read_bytes()
        and prior_v5.is_file()
        and base.sha(prior_v5) == row["v5_result_sha256"]
        and row["v3_manifest_sha256"] == base.sha(v3.MANIFEST)
        and row["v5_manifest_sha256"] == base.sha(v5.MANIFEST),
        f"Restart/provenance mismatch: {case}"
    )
    need(
        read_json(prior_v5).get("status") == row["v5_status"],
        f"Prior v5 status changed: {case}"
    )
    return restart, elements


def tail(path, nbytes=4_000_000):
    if not path.is_file():
        return ""
    with path.open("rb") as f:
        f.seek(max(0, path.stat().st_size - nbytes))
        return f.read().decode("utf-8", errors="replace")


def run(row):
    source, elements = verify(row, base.read_manifest())

    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "0"))
    budget = int(os.environ.get("XTB_TIMEOUT_SECONDS", "82800"))

    need(cpus == 8, "Expected 8 OpenMP CPUs")
    need(60 <= budget <= 82800, "Invalid runtime budget")
    need(
        base.XTB.is_file()
        and os.access(base.XTB, os.X_OK),
        "xTB binary missing"
    )

    out = OUTPUTS / row["case_id"]
    out.parent.mkdir(parents=True, exist_ok=True)
    need(not out.exists(), f"Refusing overwrite: {out}")
    out.mkdir(exist_ok=False)

    shutil.copyfile(source, out / "input.xyz")
    need(
        base.sha(out / "input.xyz") == row["restart_sha256"],
        "Copied input SHA mismatch"
    )

    record = dict(row)
    record.update({
        "status": "STARTED",
        "method": "GFN0_gas_preopt_then_GFN2_ALPB_water_300K_TightOpt",
        "manifest_sha256": base.EXPECTED_MANIFEST_SHA256,
        "recovery_manifest_sha256": base.sha(MANIFEST),
        "runner_sha256": base.sha(Path(__file__)),
        "xtb_binary_sha256": base.sha(base.XTB),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID", ""),
        "slurm_array_task_id": os.environ.get(
            "SLURM_ARRAY_TASK_ID", ""
        ),
        "cpus": cpus,
        "timeout_seconds": budget,
        "started_epoch": time.time(),
        "chemistry_release": "NO",
        "conformer_selection": "NONE",
        "stages": [],
    })
    base.write_json_atomic(out / "result.json", record)

    env = os.environ.copy()
    env.update({
        "OMP_NUM_THREADS": str(cpus),
        "MKL_NUM_THREADS": str(cpus),
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_MAX_ACTIVE_LEVELS": "1",
        "OMP_STACKSIZE": "4G",
        "PYTHONDONTWRITEBYTECODE": "1",
    })

    # Independent stage directories prevent accidental cross-method restart.
    stages = [
        ("gfn0_preopt", 0, None, "loose"),
        ("gfn2_warm_1500K", 2, 1500, None),
        ("gfn2_final_300K", 2, 300, "tight"),
    ]

    deadline = time.monotonic() + budget
    last_geometry = source
    electronic_restart = None
    failure = None

    try:
        for name, method, etemp, opt_level in stages:
            folder = out / name
            folder.mkdir(exist_ok=False)

            inp_xyz = folder / "input.xyz"
            shutil.copyfile(last_geometry, inp_xyz)

            need(
                base.read_xyz(inp_xyz) == elements,
                f"{name}: input atom-order mismatch"
            )

            control = folder / "xcontrol.inp"
            control.write_text(
                "$scc\n"
                "  maxiterations=1200\n"
                "  broydamp=0.4\n"
                "$end\n",
                encoding="utf-8"
            )

            restart_mode = "--norestart"
            restart_hash = None

            if electronic_restart is not None:
                previous = folder / "xtbrestart"
                shutil.copyfile(electronic_restart, previous)
                restart_hash = base.sha(previous)
                restart_mode = "--restart"

            command = [
                str(base.XTB), "input.xyz",
                "--gfn", str(method),
                "--chrg", str(int(row["charge"])),
                "--uhf", "0",
                "--input", "xcontrol.inp",
                "--parallel", str(cpus),
                restart_mode,
            ]

            if method == 2:
                command += [
                    "--alpb", "water",
                    "--etemp", str(etemp),
                ]

            if opt_level:
                command += [
                    "--opt", opt_level,
                    "--cycles", (
                        "400" if method == 0 else "3000"
                    ),
                ]
            else:
                command += ["--sp"]

            stage = {
                "name": name,
                "status": "STARTED",
                "gfn": method,
                "electronic_temperature_K": etemp,
                "solvation": (
                    "NONE" if method == 0 else "ALPB_water"
                ),
                "optimization": opt_level or "SINGLE_POINT",
                "command": command,
                "input_xyz_sha256": base.sha(inp_xyz),
                "xcontrol_sha256": base.sha(control),
                "restart_input_sha256": restart_hash,
                "started_epoch": time.time(),
            }
            record["stages"].append(stage)
            base.write_json_atomic(out / "result.json", record)

            remaining = deadline - time.monotonic()
            need(remaining > 60, "Overall time budget exhausted")

            print(
                "STAGE_START", row["case_id"], name,
                f"atoms={len(elements)}", flush=True
            )

            try:
                with (folder / "xtb.out").open("xb") as stdout, \
                     (folder / "xtb.err").open("xb") as stderr:
                    process = subprocess.run(
                        command,
                        cwd=folder,
                        env=env,
                        stdout=stdout,
                        stderr=stderr,
                        timeout=remaining,
                        check=False,
                    )

                stage["exit_code"] = process.returncode

                output = tail(folder / "xtb.out") + "\n" + tail(
                    folder / "xtb.err"
                )

                need(
                    process.returncode == 0,
                    f"{name}: xTB exit code {process.returncode}"
                )
                need(
                    re.search(
                        r"^\s*normal termination of xtb\s*$",
                        output, re.I | re.M
                    ) is not None,
                    f"{name}: normal xTB termination missing"
                )
                need(
                    re.search(
                        r"self consistent charge iterator did not converge|"
                        r"scf is not converged|"
                        r"geometry optimization did not converge|"
                        r"abnormal termination of xtb",
                        output, re.I
                    ) is None,
                    f"{name}: failure/convergence marker present"
                )

                if opt_level:
                    need(
                        re.search(
                            r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
                            output, re.I
                        ) is not None,
                        f"{name}: geometry optimization not converged"
                    )
                    xyz = folder / "xtbopt.xyz"
                    need(
                        xyz.is_file()
                        and base.read_xyz(xyz) == elements,
                        f"{name}: optimized XYZ invalid"
                    )
                    stage["optimized_xyz_sha256"] = base.sha(xyz)
                    last_geometry = xyz
                else:
                    # SCC restart is only transferred between GFN2 stages.
                    restart = folder / "xtbrestart"
                    need(
                        restart.is_file()
                        and restart.stat().st_size > 0,
                        f"{name}: xtbrestart missing"
                    )
                    stage["electronic_restart_sha256"] = base.sha(
                        restart
                    )
                    electronic_restart = restart

                stage["status"] = "COMPLETED"

            finally:
                stage["finished_epoch"] = time.time()

                for filename, key in (
                    ("xtb.out", "stdout_sha256"),
                    ("xtb.err", "stderr_sha256"),
                ):
                    path = folder / filename
                    if path.is_file():
                        stage[key] = base.sha(path)

                base.write_json_atomic(out / "result.json", record)

            print(
                "STAGE_COMPLETED", row["case_id"], name,
                flush=True
            )

        optimized = out / "gfn2_final_300K" / "xtbopt.xyz"
        shutil.copyfile(optimized, out / "xtbopt.xyz")

        need(
            base.read_xyz(out / "xtbopt.xyz") == elements,
            "Final atom ordering mismatch"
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
        row["case_id"], row["peptide_id"],
        failure or "", flush=True
    )
    return 0 if record["status"] == SUCCESS else 2


def collect(rows):
    overall = Counter()
    stage_counts = Counter()

    for row in rows:
        result = read_json(
            OUTPUTS / row["case_id"] / "result.json"
        )
        if result:
            need(
                result.get("recovery_manifest_sha256")
                    == base.sha(MANIFEST),
                f"Provenance mismatch: {row['case_id']}"
            )

        overall[result.get("status", "NOT_RUN")] += 1

        for stage in result.get("stages", []):
            stage_counts[
                (stage["name"], stage["status"])
            ] += 1

    print("===== GFN0 -> GFN2 RECOVERY V6.3 =====")
    print("TOTAL:", len(rows))
    print("OVERALL:", dict(sorted(overall.items())))
    print("STAGES:")
    for key, value in sorted(stage_counts.items()):
        print(f"  {key[0]:22} {key[1]:12} {value:4d}")
    print("NO_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--plan", action="store_true")
    mode.add_argument("--preflight", action="store_true")
    mode.add_argument("--collect", action="store_true")
    mode.add_argument("--task-id", type=int)
    args = p.parse_args()

    if args.plan:
        plan()
        return 0

    rows = read_plan()

    if args.preflight:
        check_no_active_v5()
        sources = base.read_manifest()
        for row in rows:
            verify(row, sources)
        print("V6_3_PREFLIGHT_PASS 84/84; NO_QM_EXECUTED")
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
