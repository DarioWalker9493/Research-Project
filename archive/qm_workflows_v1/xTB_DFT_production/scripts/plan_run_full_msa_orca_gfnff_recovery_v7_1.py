#!/usr/bin/env python3
"""Frozen 131-case Full-MSA v7.1: GFN-FF geometry -> ORCA-native GFN2.

Exclude every v6.1 timeout case and the live v6.2 Cartesian task 21901803_21.
Never modify previous results; no automatic chemistry release.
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
import run_full_msa_orca_native_gfn2_v1 as orca0
import plan_run_full_msa_orca_recovery_v6_2 as v62
import plan_run_full_msa_xtb_gfnff_recovery_v6_4 as v64

ROOT = base.ROOT
MANIFEST = ROOT / "artifacts/qm_full_msa/full_msa_orca_gfnff_recovery_v7_1.csv"
INPUTS = ROOT / "data/qm/full_msa/orca_native/recovery_v7_1_inputs"
OUTPUTS = ROOT / "data/qm/full_msa/orca_native/gfnff_native_gfn2_recovery_v7_1"
XTB = base.XTB
ORCA = orca0.ORCA
SUCCESS = orca0.SUCCESS
FAIL = orca0.FAIL
COLUMNS = [
    "recovery_id", "xtb_task_id", "case_id", "peptide_id", "cohort",
    "charge", "multiplicity", "atom_count", "source_sha256",
    "cohort_source", "prior_strategy", "prior_status", "prior_manifest_sha256",
    "prior_result", "prior_result_sha256", "start_kind",
    "input_origin", "input_origin_sha256", "input_xyz", "input_sha256",
    "v7_runner_sha256",
]
# Stage limits in seconds. Entire task capped to 11.5h inside 12h SLURM walltime.
LIMITS = {
    "gfnff_preopt": 2700,
    "sp_direct_300K": 1800,
    "sp_warm_1500K": 2400,
    "sp_warm_1000K": 1800,
    "sp_warm_700K": 1800,
    "sp_cool_300K": 1800,
    "looseopt_300K": 12600,
    "tightopt_300K": 14400,
}


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def read_json(path):
    return json.loads(path.read_text()) if path.is_file() else {}


def read_rows():
    sidecar = MANIFEST.with_suffix(".sha256")
    need(MANIFEST.is_file() and sidecar.is_file(), "Missing v7.1 manifest/sidecar")
    need(sidecar.read_text().split() == [base.sha(MANIFEST), MANIFEST.name],
         "v7.1 manifest SHA256 changed")
    with MANIFEST.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    need(len(rows) == 131, f"Expected 131 cases, got {len(rows)}")
    need(len({r["case_id"] for r in rows}) == 131, "Duplicate case")
    need(all(int(r["recovery_id"]) == i for i, r in enumerate(rows)),
         "Non-contiguous recovery IDs")
    need(Counter(r["cohort_source"] for r in rows) == {"v6.2": 47, "v6.4": 84},
         "Incorrect v7.1 cohorts")
    return rows


def active_jobs():
    p = subprocess.run(
        ["squeue", "-h", "-r", "-u", os.environ.get("USER", "dwalker"), "-o", "%i"],
        capture_output=True, text=True, timeout=60, check=True,
    )
    return set(p.stdout.split())


def check_activity():
    active = active_jobs()
    forbidden = [j for j in active if re.fullmatch(r"21901803_(?:0|1|[2-9]|[1-4]\d)|21901937_\d+", j)
                 and j != "21901803_21"]
    need(not forbidden, f"Selected old recovery tasks still active: {forbidden[:12]}")


def original_rows():
    rows62 = v62.read_plan()
    rows64 = v64.read_plan()
    need(len(rows62) == 49 and len(rows64) == 84, "Old manifest counts changed")
    exclude61 = {r["case_id"] for r in v62.read_frozen_csv(v62.V61_MANIFEST, 72)}
    need(not (set(r["case_id"] for r in rows62 + rows64) & exclude61),
         "v6.1 timeout overlap found")
    need(not ({r["case_id"] for r in rows62} & {r["case_id"] for r in rows64}),
         "v6.2/v6.4 cohort overlap")
    return rows62, rows64


def candidates():
    """Read-only selection. All prior states/provenance checked before writing."""
    check_activity()
    rows62, rows64 = original_rows()
    sources = base.read_manifest()
    selected = []

    for row in rows62:
        idx = int(row["recovery_id"])
        if idx == 21:
            need(row["case_id"] == "fullmsa_0539", "Protected Cartesian case changed")
            continue
        prior_result = v62.OUTPUTS / row["case_id"] / "result.json"
        prior = read_json(prior_result)
        if prior.get("status") == v62.SUCCESS:
            continue  # One already converged v6.2 case: do not rerun.
        need(prior.get("status") in {v62.FAIL, "STARTED"},
             f"Unexpected v6.2 result: {row['case_id']}")
        v62.verify_row(row, sources)
        _, elements = base.verify_case(sources[int(row["xtb_task_id"])])
        origin = ROOT / row["restart_xyz"]
        selected.append((row, "v6.2", prior, prior_result, origin,
                         "NEEDS_GFNFF", elements, base.sha(v62.MANIFEST)))

    for row in rows64:
        prior_result = v64.OUTPUTS / row["case_id"] / "result.json"
        prior = read_json(prior_result)
        need(prior.get("status") in {v64.FAIL, "STARTED"},
             f"Unexpected v6.4 result: {row['case_id']}")
        v64.verify(row, sources)
        _, elements = base.verify_case(sources[int(row["xtb_task_id"])])
        pre = next((s for s in prior.get("stages", [])
                    if s.get("name") == "gfnff_preopt"), {})
        ff = v64.OUTPUTS / row["case_id"] / "gfnff_preopt" / "xtbopt.xyz"
        if pre.get("status") == "COMPLETED" and ff.is_file():
            need(pre.get("optimized_xyz_sha256") == base.sha(ff),
                 f"GFN-FF optimized XYZ SHA mismatch: {row['case_id']}")
            origin, kind = ff, "REUSE_GFNFF"
        else:
            origin, kind = ROOT / row["restart_xyz"], "NEEDS_GFNFF"
        selected.append((row, "v6.4", prior, prior_result, origin,
                         kind, elements, base.sha(v64.MANIFEST)))

    need(len(selected) == 131, f"Expected 131 candidates, got {len(selected)}")
    need(len({r[0]["case_id"] for r in selected}) == 131, "Duplicate cases")
    return selected


def plan():
    need(not MANIFEST.exists(), f"Refusing overwrite: {MANIFEST}")
    selected = candidates()
    snapshots, rows = [], []
    for i, (old, cohort, prior, prior_path, origin, kind, elems, prev_sha) in enumerate(selected):
        need(origin.is_file() and base.read_xyz(origin) == elems,
             f"Invalid input atom order: {old['case_id']}")
        target = INPUTS / (old["case_id"] + ".xyz")
        rows.append({
            "recovery_id": i, "xtb_task_id": old["xtb_task_id"],
            "case_id": old["case_id"], "peptide_id": old["peptide_id"],
            "cohort": old["cohort"], "charge": old["charge"],
            "multiplicity": old["multiplicity"], "atom_count": old["atom_count"],
            "source_sha256": old["source_sha256"], "cohort_source": cohort,
            "prior_strategy": old.get("strategy", "GFNFF_GFN2"),
            "prior_status": prior["status"], "prior_manifest_sha256": prev_sha,
            "prior_result": str(prior_path.relative_to(ROOT)),
            "prior_result_sha256": base.sha(prior_path), "start_kind": kind,
            "input_origin": str(origin.relative_to(ROOT)),
            "input_origin_sha256": base.sha(origin),
            "input_xyz": str(target.relative_to(ROOT)),
            "input_sha256": base.sha(origin),
            "v7_runner_sha256": base.sha(Path(__file__)),
        })
        snapshots.append((target, origin.read_bytes()))

    INPUTS.mkdir(parents=True, exist_ok=True)
    for target, payload in snapshots:
        if target.exists():
            need(target.read_bytes() == payload, f"Input snapshot changed: {target}")
        else:
            with target.open("xb") as f:
                f.write(payload)
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    with MANIFEST.open("x", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    MANIFEST.with_suffix(".sha256").write_text(
        f"{base.sha(MANIFEST)}  {MANIFEST.name}\n")
    print("V7_1_PLAN_PASS 131/131; v6.2=47; v6.4=84")
    print("GFNFF_REUSE:", sum(r["start_kind"] == "REUSE_GFNFF" for r in rows))
    print("GFNFF_TO_RUN:", sum(r["start_kind"] == "NEEDS_GFNFF" for r in rows))
    print("V6_1_EXCLUDED; V6_2_TASK_21_EXCLUDED; NO_QM_EXECUTED")


def verify(row, sources):
    src = sources[int(row["xtb_task_id"])]
    _, elems = base.verify_case(src)
    need(src["xtb_case_id"] == row["case_id"]
         and src["peptide_id"] == row["peptide_id"]
         and src["xyz_sha256"] == row["source_sha256"]
         and int(src["charge"]) == int(row["charge"])
         and int(src["multiplicity"]) == int(row["multiplicity"])
         and len(elems) == int(row["atom_count"]),
         f"Metadata mismatch: {row['case_id']}")
    for name, key in [("input_xyz", "input_sha256"),
                      ("input_origin", "input_origin_sha256"),
                      ("prior_result", "prior_result_sha256")]:
        p = base.file_under_root(row[name], row[key])
        if name != "prior_result":
            need(base.read_xyz(p) == elems, f"Element order changed: {p}")
    need(row["v7_runner_sha256"] == base.sha(Path(__file__)),
         "Runner changed after manifest freeze")
    prior = read_json(ROOT / row["prior_result"])
    need(prior.get("status") == row["prior_status"],
         f"Prior status changed: {row['case_id']}")
    need(row["prior_manifest_sha256"] == base.sha(
        v62.MANIFEST if row["cohort_source"] == "v6.2" else v64.MANIFEST),
        f"Prior manifest changed: {row['case_id']}")
    return ROOT / row["input_xyz"], elems


def endlog(path, n=2_000_000):
    with path.open("rb") as f:
        f.seek(max(0, path.stat().st_size - n))
        return f.read().decode("utf-8", errors="replace")


def execute(cmd, cwd, env, time_limit, program):
    """Kill the entire ORCA/MPI process group on timeout, not just the parent."""
    with (cwd / f"{program}.out").open("xb") as so, (cwd / f"{program}.err").open("xb") as se:
        proc = subprocess.Popen(cmd, cwd=cwd, env=env, stdout=so, stderr=se,
                                start_new_session=True)
        try:
            return proc.wait(timeout=time_limit), False
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                proc.wait(timeout=15)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                proc.wait()
            return proc.returncode, True


def orca_input(row, temperature, opt=None, cartesian=False):
    ranks = int(os.environ.get("SLURM_NTASKS", "0"))
    need(ranks == 16, "Expected 16 ORCA MPI ranks")
    method = "! Native-GFN2-xTB ALPB(Water)"
    if opt:
        method += " " + ("LooseOpt" if opt == "loose" else "TightOpt")
    result = [method, "%maxcore 5500", "%pal", "  nprocs 16", "end",
              "%scf", f"  SmearTemp {temperature}", "  MaxIter 250", "end"]
    if opt:
        result += ["%geom", "  MaxIter " + ("700" if opt == "loose" else "1400")]
        if cartesian:
            result += ["  CoordSys Cartesian"]
        result += ["end"]
    result += [f'* xyzfile {int(row["charge"])} {int(row["multiplicity"])} input.xyz', ""]
    return "\n".join(result)


def run(row):
    source, elems = verify(row, base.read_manifest())
    need(int(os.environ.get("SLURM_NTASKS", "0")) == 16, "Requires 16 MPI ranks")
    need(ORCA.is_file() and os.access(ORCA, os.X_OK), "ORCA unavailable")
    need(XTB.is_file() and os.access(XTB, os.X_OK), "GFN-FF xTB unavailable")
    out = OUTPUTS / row["case_id"]
    out.parent.mkdir(parents=True, exist_ok=True)
    need(not out.exists(), f"Refusing overwrite: {out}")
    out.mkdir(exist_ok=False)
    record = dict(row)
    record.update(status="STARTED", stages=[], mpi_ranks=16, maxcore_MB=5500,
                  chemistry_release="NO", conformer_selection="NONE",
                  runner_sha256=base.sha(Path(__file__)),
                  v7_manifest_sha256=base.sha(MANIFEST),
                  orca_binary_sha256=base.sha(ORCA), xtb_binary_sha256=base.sha(XTB),
                  slurm_job_id=os.environ.get("SLURM_JOB_ID", ""),
                  slurm_array_task_id=os.environ.get("SLURM_ARRAY_TASK_ID", ""),
                  started_epoch=time.time())
    result_path = out / "result.json"
    base.write_json_atomic(result_path, record)
    deadline = time.monotonic() + 41400  # 11.5h; 30min SLURM margin

    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               PYTHONDONTWRITEBYTECODE="1")

    def stage(name, cmd, geometry, restart=None, program="orca", temp=None,
              opt=None, cartesian=False):
        folder = out / name
        folder.mkdir(exist_ok=False)
        shutil.copyfile(geometry, folder / "input.xyz")
        need(base.read_xyz(folder / "input.xyz") == elems, "Atom order changed")
        if program == "orca":
            (folder / "orca.inp").write_text(
                orca_input(row, temp, opt, cartesian), encoding="utf-8")
            if restart is not None:
                shutil.copyfile(restart, folder / "orca.xtbw")
        limit = min(LIMITS[name], max(0, int(deadline - time.monotonic())))
        info = dict(name=name, program=program, temperature_K=temp,
                    geometry_optimization=opt or "SINGLE_POINT", command=cmd,
                    status="STARTED", input_sha256=base.sha(folder / "input.xyz"),
                    restart_sha256=base.sha(restart) if restart else None,
                    started_epoch=time.time(), time_limit_sec=limit)
        record["stages"].append(info)
        base.write_json_atomic(result_path, record)
        try:
            need(limit >= 120, "Remaining time budget too short")
            p_env = env.copy()
            if program == "xtb":
                p_env["OMP_NUM_THREADS"] = "8"
                p_env["MKL_NUM_THREADS"] = "8"
            print("STAGE_START", row["case_id"], name, flush=True)
            rc, timed_out = execute(cmd, folder, p_env, limit, program)
            info.update(exit_code=rc, timed_out=timed_out)
            logs = endlog(folder / f"{program}.out") + "\n" + endlog(folder / f"{program}.err")
            need(not timed_out and rc == 0, f"{name}: timeout={timed_out} exit={rc}")
            if program == "xtb":
                need(re.search(r"normal termination of xtb", logs, re.I)
                     and re.search(r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED", logs, re.I)
                     and not (folder / "NOT_CONVERGED").exists(),
                     "GFN-FF not converged")
                output = folder / "xtbopt.xyz"
            else:
                need("ORCA TERMINATED NORMALLY" in logs
                     and "ORCA finished by error termination" not in logs
                     and "SCF NOT CONVERGED" not in logs,
                     f"{name}: ORCA electronic convergence not confirmed")
                output = folder / "orca.xyz" if opt else folder / "orca.xtbw"
                if opt:
                    need(re.search(r"OPTIMIZATION HAS CONVERGED", logs, re.I)
                         and "Geometry optimization failed" not in logs,
                         f"{name}: geometric convergence not confirmed")
            need(output.is_file() and output.stat().st_size > 0,
                 f"{name}: expected output missing")
            if program == "xtb" or opt:
                need(base.read_xyz(output) == elems, f"{name}: atom order changed")
            info.update(status="COMPLETED", output_sha256=base.sha(output),
                        output_file=str(output.relative_to(ROOT)))
            return output
        except (OSError, RuntimeError, ValueError) as e:
            info.update(status="FAILED", failure_reason=f"{type(e).__name__}: {e}")
            print("STAGE_FAILED", row["case_id"], name, str(e), flush=True)
            return None
        finally:
            info["finished_epoch"] = time.time()
            for fn in (f"{program}.out", f"{program}.err"):
                p = folder / fn
                if p.is_file():
                    info[fn + "_sha256"] = base.sha(p)
            base.write_json_atomic(result_path, record)

    try:
        geometry = source
        if row["start_kind"] == "NEEDS_GFNFF":
            cmd = [str(XTB), "input.xyz", "--gfnff", "--alpb", "water",
                   "--chrg", str(int(row["charge"])), "--uhf", "0", "--parallel", "8",
                   "--norestart", "--opt", "loose", "--cycles", "600"]
            geometry = stage("gfnff_preopt", cmd, geometry, program="xtb")
            need(geometry is not None, "GFN-FF preoptimization failed")
        else:
            record["reused_gfnff_xyz_sha256"] = base.sha(geometry)
            base.write_json_atomic(result_path, record)

        def sp(name, temperature, previous=None):
            return stage(name, [str(ORCA), "orca.inp"], geometry,
                         restart=previous, temp=temperature)

        wave = sp("sp_direct_300K", 300)
        if wave is None:
            wave = sp("sp_warm_1500K", 1500)
            need(wave is not None, "1500K ORCA SCF failed")
            wave = sp("sp_warm_1000K", 1000, wave)
            need(wave is not None, "1000K ORCA SCF failed")
            wave = sp("sp_warm_700K", 700, wave)
            need(wave is not None, "700K ORCA SCF failed")
            wave = sp("sp_cool_300K", 300, wave)
            need(wave is not None, "300K ORCA SCF failed after warmstart")

        cart = row["prior_strategy"] == "CARTESIAN_GEOMETRY"
        loose = stage("looseopt_300K", [str(ORCA), "orca.inp"], geometry,
                      restart=wave, temp=300, opt="loose", cartesian=cart)
        need(loose is not None, "ORCA LooseOpt did not converge")
        # A converged LooseOpt is an intermediate. Do not carry an incompatible
        # wavefunction across changed XYZ geometry; ORCA will initialize afresh.
        tight = stage("tightopt_300K", [str(ORCA), "orca.inp"], loose,
                      temp=300, opt="tight", cartesian=cart)
        need(tight is not None, "ORCA TightOpt did not converge")
        shutil.copyfile(tight, out / "orca.xyz")
        record["optimized_xyz_sha256"] = base.sha(out / "orca.xyz")
        record["status"] = SUCCESS
        (out / SUCCESS).touch(exist_ok=False)
    except (RuntimeError, ValueError, OSError) as e:
        record["status"] = FAIL
        record["failure_reason"] = f"{type(e).__name__}: {e}"
        (out / "FAILED_REASON.txt").write_text(record["failure_reason"] + "\n")
    finally:
        record["finished_epoch"] = time.time()
        record["elapsed_seconds"] = round(record["finished_epoch"] - record["started_epoch"], 2)
        base.write_json_atomic(result_path, record)
    print("RESULT", row["case_id"], record["status"], flush=True)
    return 0 if record["status"] == SUCCESS else 2


def collect(rows):
    status, failed, stages = Counter(), Counter(), Counter()
    for row in rows:
        record = read_json(OUTPUTS / row["case_id"] / "result.json")
        if record:
            need(record.get("v7_manifest_sha256") == base.sha(MANIFEST),
                 f"Result manifest mismatch: {row['case_id']}")
        status[record.get("status", "NOT_RUN")] += 1
        if record.get("failure_reason"):
            failed[record["failure_reason"]] += 1
        for x in record.get("stages", []):
            stages[x["name"], x["status"]] += 1
    print("===== FULL-MSA V7.1 | ORCA GFN2 =====")
    print("TOTAL", len(rows), "STATUS", dict(status))
    for (name, state), n in sorted(stages.items()):
        print(f"  {name:<24} {state:<12} {n:4d}")
    print("FAILURE REASONS")
    for msg, n in failed.most_common(12):
        print(f"  {n:3d} {msg}")
    print("NO_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    m = p.add_mutually_exclusive_group(required=True)
    m.add_argument("--plan", action="store_true")
    m.add_argument("--preflight", action="store_true")
    m.add_argument("--collect", action="store_true")
    m.add_argument("--task-id", type=int)
    args = p.parse_args()
    if args.plan:
        plan()
        return 0
    rows = read_rows()
    if args.preflight:
        check_activity()
        sources = base.read_manifest()
        for row in rows:
            verify(row, sources)
        need(ORCA.is_file() and XTB.is_file(), "ORCA or xTB unavailable")
        print("V7_1_PREFLIGHT_PASS 131/131; NO_QM_EXECUTED")
    elif args.collect:
        collect(rows)
    else:
        need(args.task_id is not None and 0 <= args.task_id < 131,
             "Expected array task 0..130")
        return run(rows[args.task_id])
    return 0


if __name__ == "__main__":
    sys.exit(main())
