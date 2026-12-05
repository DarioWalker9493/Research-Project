#!/usr/bin/env python3
"""Full-MSA v7.2: direct LooseOpt, FIRE recovery and FIRE resume."""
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
import qc_full_msa_geometry_v7_2 as qc
import plan_run_full_msa_orca_gfnff_recovery_v7_1_1 as v711
import plan_run_full_msa_orca_recovery_v6_1 as v61
import plan_run_full_msa_orca_recovery_v6_2 as v62

ROOT = base.ROOT

MANIFEST = ROOT / "artifacts/qm_full_msa/full_msa_orca_recovery_v7_2.csv"

INPUTS = ROOT / "data/qm/full_msa/orca_native/recovery_v7_2_inputs"

OUTPUTS = ROOT / "data/qm/full_msa/orca_native/gfn2_looseopt_recovery_v7_2"

AF3 = ROOT / "artifacts/alphafold3/af3_final_qc_manifest.csv"

XTB, ORCA = base.XTB, prod.ORCA

SUCCESS = "ORCA_LOOSEOPT_CONVERGED_CHEMISTRY_QC_PENDING"
FAIL = "ORCA_LOOSEOPT_FAIL_OR_REVIEW"


FIELDS = [
    "recovery_id", "xtb_task_id", "case_id", "peptide_id",
    "cohort", "strategy", "eligibility",
    "charge", "multiplicity", "atom_count",
    "original_xyz", "original_sha256",
    "original_pdb", "pdb_sha256",
    "topology_sha256", "af3_manifest_sha256",
    "parent_version", "parent_manifest_sha256",
    "parent_result", "parent_result_sha256",
    "source_geometry", "source_geometry_sha256",
    "source_frames", "input_xyz", "input_sha256",
    "runner_sha256", "qc_runner_sha256",
]

FIRE_RESUME_CASES = {
    "fullmsa_0421",
    "fullmsa_0679",
    "fullmsa_0724",
    "fullmsa_0882",
    "fullmsa_0411",
    "fullmsa_0796",
    "fullmsa_0957",
    "fullmsa_1120",
    "fullmsa_1128",
    "fullmsa_1142",
}

SCF_CASES = {
    "fullmsa_0118", "fullmsa_0268", "fullmsa_0269",
    "fullmsa_0388", "fullmsa_0398", "fullmsa_0434",
    "fullmsa_0508", "fullmsa_0567", "fullmsa_0728",
    "fullmsa_0766", "fullmsa_0799", "fullmsa_0884",
    "fullmsa_1089", "fullmsa_1093",
}

RESTART_REJECTED = {
    "fullmsa_0191",
    "fullmsa_0281",
    "fullmsa_0680",
    "fullmsa_1088",
}

PARENTS = {
    "v6.1": v61,
    "v6.2": v62,
    "v7.1.1": v711,
}

EXPECTED_COUNTS = {
    "DIRECT_LOOSEOPT": 44,
    "FIRE_RECOVERY": 18,
    "FIRE_RESUME": 10,
}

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



def read_csv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def topology_hash(original):
    path = original.parent / "topology.json"
    return base.sha(path) if path.is_file() else ""


def read_plan():
    rows = read_csv(MANIFEST)

    need(
        MANIFEST.with_suffix(".sha256").read_text().split()
        == [base.sha(MANIFEST), MANIFEST.name],
        "Manifest hash mismatch",
    )

    need(len(rows) == 72, "Expected 72 candidates")

    need(
        len({r["case_id"] for r in rows}) == len(rows),
        "Duplicate recovery case",
    )

    need(
        all(int(r["recovery_id"]) == i for i, r in enumerate(rows)),
        "Task order mismatch",
    )

    need(
        Counter(r["strategy"] for r in rows) == EXPECTED_COUNTS,
        "Strategy counts changed",
    )

    need(
        all(r["eligibility"] == "READY" for r in rows),
        "Non-ready candidate in manifest",
    )

    expected_order = (
        ["DIRECT_LOOSEOPT"] * 44
        + ["FIRE_RECOVERY"] * 18
        + ["FIRE_RESUME"] * 10
    )

    need(
        [r["strategy"] for r in rows] == expected_order,
        "Strategy array ordering changed",
    )

    return rows


def validate(row, originals):
    src = originals[int(row["xtb_task_id"])]
    original, elements = base.verify_case(src)

    need(
        src["input_qc_status"] == "INDEPENDENT_QC_VALIDATED",
        "Original QC missing",
    )

    need(
        src["xtb_case_id"] == row["case_id"]
        and src["peptide_id"] == row["peptide_id"]
        and src["xyz_sha256"] == row["original_sha256"]
        and src["pdb_sha256"] == row["pdb_sha256"]
        and int(src["charge"]) == int(row["charge"])
        and int(src["multiplicity"]) == int(row["multiplicity"])
        and len(elements) == int(row["atom_count"]),
        "Original source mismatch",
    )

    need(
        row["runner_sha256"] == base.sha(Path(__file__))
        and row["qc_runner_sha256"] == base.sha(Path(qc.__file__)),
        "Runner or QC changed",
    )

    need(
        row["topology_sha256"] == topology_hash(original),
        "Reference topology changed",
    )

    need(
        row["af3_manifest_sha256"] == base.sha(AF3),
        "AF3 manifest changed",
    )

    parent = PARENTS[row["parent_version"]]

    need(
        row["parent_manifest_sha256"] == base.sha(parent.MANIFEST),
        "Parent manifest changed",
    )

    base.file_under_root(
        row["parent_result"], row["parent_result_sha256"]
    )

    base.file_under_root(
        row["source_geometry"], row["source_geometry_sha256"]
    )

    frozen = base.file_under_root(
        row["input_xyz"], row["input_sha256"]
    )

    need(
        base.read_xyz(frozen) == elements,
        "Frozen input element order mismatch",
    )

    return frozen, elements


def plan():
    need(not MANIFEST.exists(), "Manifest already exists")
    need(not MANIFEST.with_suffix(".sha256").exists(),
         "Manifest sidecar already exists")
    need(not INPUTS.exists(), "Frozen inputs already exist")
    need(not OUTPUTS.exists(), "Output directory already exists")

    originals = base.read_manifest()

    rows711 = v711.read_plan()
    covered = {r["case_id"] for r in rows711}

    need(len(covered) == 131, "v7.1.1 cohort changed")

    af3 = {
        r["dbaasp_id"]: r
        for r in read_csv(AF3)
    }

    planned = []

    import tempfile

    with tempfile.TemporaryDirectory(prefix="fullmsa_v72_") as tmp:

        tmp = Path(tmp)

        def add(parent_version, row):
            parent = PARENTS[parent_version]
            case = row["case_id"]
            src = originals[int(row["xtb_task_id"])]

            original, elements = base.verify_case(src)

            need(
                src["xtb_case_id"] == case
                and src["peptide_id"] == row["peptide_id"],
                "Parent identity mismatch",
            )

            need(
                src["input_qc_status"] == "INDEPENDENT_QC_VALIDATED",
                "Original QC missing",
            )

            folder = parent.OUTPUTS / case
            result_path = folder / "result.json"
            result = json.loads(result_path.read_text())

            if parent_version == "v7.1.1":
                need(result["status"] == v711.FAIL,
                     "Parent not failed")
            else:
                need(result["status"] == "ORCA_FAIL_OR_REVIEW",
                     "Parent not failed")

            need(
                "finished_epoch" in result,
                "Parent still unfinished",
            )

            reason = result.get("failure_reason", "")
            lower = reason.lower()

            geometry = original
            payload = original.read_bytes()
            frames = 1

            if parent_version == "v7.1.1":

                strategy = "FIRE_RESUME"

                fire = next(
                    s for s in result["stages"]
                    if s["name"] == "gfnff_fire"
                )

                need(fire["status"] == "COMPLETED",
                     "FIRE incomplete")

                need("Covalent bond" in reason,
                     "Unexpected parent failure")

                need(
                    all(s["name"] == "gfnff_fire"
                        for s in result["stages"]),
                    "Unexpected subsequent calculation stage",
                )

                geometry = base.file_under_root(
                    fire["output_file"],
                    fire["output_sha256"],
                )

                payload = geometry.read_bytes()

            elif case in SCF_CASES | RESTART_REJECTED:

                strategy = "FIRE_RECOVERY"

                if case in SCF_CASES:
                    need(
                        "Normal ORCA termination missing" in reason,
                        "SCF failure reason changed",
                    )

            else:

                strategy = "DIRECT_LOOSEOPT"

                need(
                    any(x in lower for x in (
                        "timeout",
                        "geometry not converged",
                        "tightopt convergence missing",
                    )),
                    f"Unexpected failure: {case}: {reason}",
                )

                candidates = []

                for name in ("orca_trj.xyz", "orca.xyz"):

                    for path in folder.rglob(name):

                        if any(
                            x.startswith("warm_")
                            for x in path.relative_to(folder).parts
                        ):
                            continue

                        content, nframes = legacy.saved_frames(
                            path, elements
                        )

                        if content is not None:
                            candidates.append((
                                path.stat().st_mtime_ns,
                                name == "orca_trj.xyz",
                                path, nframes, content,
                            ))

                need(candidates, f"No complete restart: {case}")

                latest = max(
                    candidates,
                    key=lambda x: (x[0], x[1]),
                )

                geometry = latest[2]
                frames = latest[3]
                payload = latest[4].encode()

            # Corrected QC for original and selected input.
            qc.validate(case, original)

            probe = tmp / f"{case}.xyz"
            probe.write_bytes(payload)

            qc.validate(case, probe)

            # Verify the documented AF3 chemistry scope.
            af = af3[src["peptide_id"]]

            need(
                af["main_structure_cohort"] == "True"
                and af["af3_geometry_status"] == "PASS"
                and af["has_other_intrachain_bond"] == "False"
                and not af["main_exclusion_reason"],
                f"AF3 scope review: {case}",
            )

            frozen = INPUTS / f"{case}.xyz"

            record = {
                "recovery_id": -1,
                "xtb_task_id": row["xtb_task_id"],
                "case_id": case,
                "peptide_id": src["peptide_id"],
                "cohort": src["cohort"],
                "strategy": strategy,
                "eligibility": "READY",
                "charge": src["charge"],
                "multiplicity": src["multiplicity"],
                "atom_count": len(elements),
                "original_xyz": src["xyz"],
                "original_sha256": src["xyz_sha256"],
                "original_pdb": src["pdb"],
                "pdb_sha256": src["pdb_sha256"],
                "topology_sha256": topology_hash(original),
                "af3_manifest_sha256": base.sha(AF3),
                "parent_version": parent_version,
                "parent_manifest_sha256": base.sha(parent.MANIFEST),
                "parent_result": str(result_path.relative_to(ROOT)),
                "parent_result_sha256": base.sha(result_path),
                "source_geometry": str(geometry.relative_to(ROOT)),
                "source_geometry_sha256": base.sha(geometry),
                "source_frames": frames,
                "input_xyz": str(frozen.relative_to(ROOT)),
                "input_sha256": base.sha(probe),
                "runner_sha256": base.sha(Path(__file__)),
                "qc_runner_sha256": base.sha(Path(qc.__file__)),
            }

            planned.append((record, frozen, payload))

            print(
                "PLANNED", case, src["peptide_id"],
                strategy, "READY",
                flush=True,
            )

        for version, module in [
            ("v6.1", v61), ("v6.2", v62)
        ]:

            for row in read_csv(module.MANIFEST):

                if row["case_id"] in covered:
                    continue

                path = module.OUTPUTS / row["case_id"] / "result.json"
                result = json.loads(path.read_text())

                if result["status"] == "ORCA_CONVERGED_CHEMISTRY_QC_PENDING":
                    continue

                add(version, row)

        need(len(planned) == 62,
             "Expected 62 v6 recovery cases")

        need(
            not ({r["case_id"] for r, _, _ in planned} & covered),
            "Unexpected v7.1.1 overlap",
        )

        for row in rows711:
            if row["case_id"] in FIRE_RESUME_CASES:
                add("v7.1.1", row)

    need(len(planned) == 72, "Expected total 72")

    need(
        len({r["case_id"] for r, _, _ in planned}) == 72,
        "Duplicate cases",
    )

    counts = Counter(r["strategy"] for r, _, _ in planned)

    need(
        counts == EXPECTED_COUNTS,
        f"Unexpected strategy counts: {counts}",
    )

    order = {
        "DIRECT_LOOSEOPT": 0,
        "FIRE_RECOVERY": 1,
        "FIRE_RESUME": 2,
    }

    planned.sort(key=lambda x: (
        order[x[0]["strategy"]],
        x[0]["case_id"],
    ))

    # Write only after all candidate checks have passed.
    INPUTS.mkdir(parents=True, exist_ok=False)

    for i, (row, frozen, payload) in enumerate(planned):

        row["recovery_id"] = i

        with frozen.open("xb") as f:
            f.write(payload)

        need(
            base.sha(frozen) == row["input_sha256"],
            "Frozen geometry SHA mismatch",
        )

    with MANIFEST.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(r for r, _, _ in planned)

    with MANIFEST.with_suffix(".sha256").open("x") as f:
        f.write(f"{base.sha(MANIFEST)}  {MANIFEST.name}\n")

    print("PLAN_COUNTS:", dict(counts))
    print("READY:", len(planned))
    print("HOLD: 0")
    print("PLAN_COMPLETE; NO_QM_EXECUTED")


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
    need(row["eligibility"] == "READY", "Candidate not ready")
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

        qc.validate(row["case_id"], source)

        if row["strategy"] == "DIRECT_LOOSEOPT":

            result = stage(
                "looseopt_300K",
                source,
                temp=300,
                loose=True,
            )

        else:

            if row["strategy"] == "FIRE_RECOVERY":

                ff = stage(
                    "gfnff_fire",
                    source,
                    program="xtb",
                )

                need(ff is not None, "GFN-FF/FIRE failed")

                qc.validate(row["case_id"], ff)

            elif row["strategy"] == "FIRE_RESUME":

                ff = source

            else:
                raise RuntimeError("Unknown recovery strategy")

            record["gfnff_geometry_qc"] = "CORRECTED_TOPOLOGY_SCREEN_PASS"
            save(result_path, record)

            def sp(name, temperature, wave=None):
                return stage(
                    name, ff, temp=temperature, restart=wave
                )

            wave = sp("sp_direct_300K", 300)

            if wave is None:

                for temperature, name in [
                    (1500, "sp_warm_1500K"),
                    (1000, "sp_warm_1000K"),
                    (700, "sp_warm_700K"),
                    (300, "sp_cool_300K"),
                ]:

                    wave = sp(name, temperature, wave)

                    need(wave is not None, f"{name} failed")

            result = stage(
                "looseopt_300K",
                ff,
                temp=300,
                loose=True,
                restart=wave,
            )

        need(result is not None, "ORCA LooseOpt failed or timed out")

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

    print("FULL-MSA v7.2 | DIRECT / FIRE / RESUME")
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
            "V7_2_PREFLIGHT_PASS 72/72; NO_QM_EXECUTED"
        )

    elif args.collect:
        collect(rows)

    else:
        need(
            args.task_id is not None
            and 0 <= args.task_id < len(rows),
            "Expected array task 0..71",
        )
        return run(rows[args.task_id])

    return 0


if __name__ == "__main__":
    sys.exit(main())
