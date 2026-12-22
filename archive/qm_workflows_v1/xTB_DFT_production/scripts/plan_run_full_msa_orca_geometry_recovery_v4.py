#!/usr/bin/env python3
"""Three-case ORCA native GFN2-xTB Cartesian TightOpt recovery."""

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import run_full_msa_xtb_gfn2_v1 as base
import run_full_msa_orca_native_gfn2_v1 as prod
import plan_run_full_msa_orca_recovery_v1 as v1

ROOT = base.ROOT
AUDIT = ROOT / (
    "artifacts/qm_full_msa/full_msa_orca_failure_audit_fast_v1.csv"
)
MANIFEST = ROOT / (
    "artifacts/qm_full_msa/full_msa_orca_geometry_recovery_v4.csv"
)
INPUTS = ROOT / (
    "data/qm/full_msa/orca_native/geometry_recovery_v4_inputs"
)
OUTPUTS = ROOT / (
    "data/qm/full_msa/orca_native/gfn2_alpb_water_geometry_recovery_v4"
)

CASES = [
    (57, "DBAASPR_1356", "ORIGINAL"),
    (319, "DBAASPR_3703", "ORIGINAL"),
    (1125, "DBAASPS_4870", "RECOVERY_V1"),
]

FIELDS = [
    "recovery_id", "xtb_task_id", "case_id", "peptide_id",
    "prior_stage", "prior_result", "restart_source",
    "restart_source_sha256", "restart_xyz", "restart_sha256",
    "source_sha256", "audit_sha256",
    "charge", "multiplicity", "atom_count",
]


def need(ok, message):
    if not ok:
        raise RuntimeError(message)


def read_json(path):
    return json.loads(path.read_text()) if path.is_file() else {}


def verify_exclusions():
    for filename in [
        "full_msa_orca_native_recovery_v2.csv",
        "full_msa_orca_scf_recovery_v3.csv",
    ]:
        path = ROOT / "artifacts/qm_full_msa" / filename
        sidecar = path.with_suffix(".sha256")

        need(
            path.is_file()
            and sidecar.is_file()
            and sidecar.read_text().split()
            == [base.sha(path), path.name],
            f"Concurrent recovery manifest invalid: {filename}",
        )

        with path.open(newline="") as stream:
            rows = list(csv.DictReader(stream))

        overlap = {r["case_id"] for r in rows} & {
            f"fullmsa_{i:04d}" for i, _, _ in CASES
        }

        need(not overlap, f"Overlapping recovery jobs: {overlap}")


def validate_previous(source, stage):
    case = source["xtb_case_id"]
    folder = (
        prod.RESULTS / case
        if stage == "ORIGINAL"
        else v1.OUTPUTS / case
    )
    record_path = folder / "result.json"
    result = read_json(record_path)

    need(
        result.get("status") == prod.FAIL
        and result.get("case_id") == case
        and result.get("peptide_id") == source["peptide_id"]
        and result.get("manifest_sha256")
            == base.EXPECTED_MANIFEST_SHA256
        and (
            result.get("source_xyz_sha256")
            or result.get("source_sha256")
        ) == source["xyz_sha256"],
        f"Previous result provenance mismatch: {case}",
    )

    if stage == "RECOVERY_V1":
        need(
            result.get("recovery_manifest_sha256")
            == base.sha(v1.MANIFEST),
            f"V1 provenance mismatch: {case}",
        )

    need(
        "converged" in result.get("failure_reason", "").lower(),
        f"Unexpected failure reason: {case}",
    )

    log = folder / "orca.out"

    need(log.is_file(), f"Missing ORCA output: {case}")

    ending = subprocess.run(
        ["tail", "-n", "200", str(log)],
        capture_output=True,
        text=True,
        errors="replace",
        timeout=120,
        check=True,
    ).stdout

    need(
        "Geometry optimization failed with return code 1!"
        in ending
        and "Calculating the G,G- and P matrices" in ending,
        f"Expected geometry optimizer failure missing: {case}",
    )

    return folder, record_path


def plan():
    need(not MANIFEST.exists(), "v4 manifest already exists")
    need(AUDIT.is_file(), f"Audit missing: {AUDIT}")

    verify_exclusions()

    with AUDIT.open(newline="") as stream:
        audit = list(csv.DictReader(stream))

    need(
        len(audit) == 87
        and Counter(r["category"] for r in audit)
            == {"SCF": 84, "GEOMETRY": 3},
        "Unexpected audit cohort",
    )

    geometry = {
        int(r["task_id"]): r
        for r in audit if r["category"] == "GEOMETRY"
    }

    need(
        set(geometry) == {57, 319, 1125},
        "Geometry case IDs changed",
    )

    source_rows = base.read_manifest()
    planned = []
    snapshots = []

    for recovery_id, (index, peptide, stage) in enumerate(CASES):
        source = source_rows[index]
        case = f"fullmsa_{index:04d}"

        need(
            source["xtb_case_id"] == case
            and source["peptide_id"] == peptide
            and geometry[index]["case_id"] == case
            and geometry[index]["peptide_id"] == peptide
            and geometry[index]["stage"] == stage,
            f"Source/audit mismatch: {case}",
        )

        _, elements = base.verify_case(source)
        folder, record_path = validate_previous(source, stage)

        restart_source = folder / "orca.xyz"
        snapshot, frames = v1.saved_frames(
            restart_source, elements
        )

        need(
            snapshot is not None and frames == 1,
            f"Invalid final geometry: {case}",
        )

        target = INPUTS / (case + ".xyz")

        planned.append({
            "recovery_id": recovery_id,
            "xtb_task_id": index,
            "case_id": case,
            "peptide_id": peptide,
            "prior_stage": stage,
            "prior_result": str(record_path.relative_to(ROOT)),
            "restart_source": str(restart_source.relative_to(ROOT)),
            "restart_source_sha256": base.sha(restart_source),
            "restart_xyz": str(target.relative_to(ROOT)),
            "restart_sha256": v1.sha(snapshot.encode()),
            "source_sha256": source["xyz_sha256"],
            "audit_sha256": base.sha(AUDIT),
            "charge": source["charge"],
            "multiplicity": source["multiplicity"],
            "atom_count": source["atom_count"],
        })

        snapshots.append((target, snapshot.encode()))

        print(
            f"FROZEN_CANDIDATE {recovery_id}: "
            f"{peptide} atoms={len(elements)} "
            f"source={stage}",
            flush=True,
        )

    INPUTS.mkdir(parents=True, exist_ok=True)

    for target, payload in snapshots:
        if target.exists():
            need(
                target.read_bytes() == payload,
                f"Changed snapshot: {target}",
            )
        else:
            with target.open("xb") as stream:
                stream.write(payload)

    MANIFEST.parent.mkdir(parents=True, exist_ok=True)

    with MANIFEST.open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=FIELDS, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(planned)

    MANIFEST.with_suffix(".sha256").write_text(
        f"{base.sha(MANIFEST)}  {MANIFEST.name}\n"
    )

    print("GEOMETRY_V4_PLAN_PASS 3/3")
    print("ARRAY=0-2; CARTESIAN_TIGHTOPT; NO_QM_EXECUTED")


def read_plan():
    need(MANIFEST.is_file(), f"Missing manifest: {MANIFEST}")

    sidecar = MANIFEST.with_suffix(".sha256")

    need(
        sidecar.is_file()
        and sidecar.read_text().split()
            == [base.sha(MANIFEST), MANIFEST.name],
        "Manifest checksum mismatch",
    )

    with MANIFEST.open(newline="") as stream:
        rows = list(csv.DictReader(stream))

    need(len(rows) == 3, "Expected exactly three cases")

    for i, (row, (index, peptide, stage)) in enumerate(
        zip(rows, CASES)
    ):
        need(
            int(row["recovery_id"]) == i
            and int(row["xtb_task_id"]) == index
            and row["case_id"] == f"fullmsa_{index:04d}"
            and row["peptide_id"] == peptide
            and row["prior_stage"] == stage,
            f"Manifest entry mismatch: {i}",
        )

    verify_exclusions()
    return rows


def verify_snapshot(row):
    source = base.read_manifest()[int(row["xtb_task_id"])]
    _, elements = base.verify_case(source)

    xyz = ROOT / row["restart_xyz"]
    previous = ROOT / row["restart_source"]

    need(
        row["source_sha256"] == source["xyz_sha256"]
        and row["audit_sha256"] == base.sha(AUDIT)
        and int(row["charge"]) == int(source["charge"])
        and int(row["multiplicity"])
            == int(source["multiplicity"])
        and int(row["atom_count"]) == len(elements),
        f"Source metadata mismatch: {row['case_id']}",
    )

    need(
        previous.is_file()
        and base.sha(previous)
            == row["restart_source_sha256"]
        and xyz.is_file()
        and base.sha(xyz) == row["restart_sha256"]
        and base.read_xyz(xyz) == elements,
        f"Restart provenance/geometry invalid: {row['case_id']}",
    )

    return xyz, elements


def run(row):
    source, elements = verify_snapshot(row)

    need(prod.ORCA.is_file(), "ORCA executable missing")

    ranks = int(os.environ.get("SLURM_NTASKS", "0"))
    timeout = int(
        os.environ.get("ORCA_TIMEOUT_SECONDS", "82800")
    )

    need(ranks == 4, "Expected exactly four MPI ranks")
    need(60 <= timeout <= 82800, "Invalid timeout")

    out = OUTPUTS / row["case_id"]
    out.parent.mkdir(parents=True, exist_ok=True)

    need(not out.exists(), f"Refusing overwrite: {out}")
    out.mkdir(exist_ok=False)

    shutil.copyfile(source, out / "input.xyz")

    need(
        base.sha(out / "input.xyz") == row["restart_sha256"],
        "Copied restart geometry changed",
    )

    inp = out / "orca.inp"

    inp.write_text(
        "! Native-GFN2-xTB ALPB(Water) TightOpt\n"
        "%maxcore 12000\n"
        "%pal\n"
        "  nprocs 4\n"
        "end\n"
        "%geom\n"
        "  CoordSys Cartesian\n"
        "  MaxIter 1800\n"
        "end\n"
        f'* xyzfile {row["charge"]} '
        f'{row["multiplicity"]} input.xyz\n'
    )

    record = dict(
        row,
        status="STARTED",
        method=prod.MODEL,
        geometry_intervention="CoordSys Cartesian",
        restart_kind="GEOMETRY_RESTART",
        recovery_manifest_sha256=base.sha(MANIFEST),
        manifest_sha256=base.EXPECTED_MANIFEST_SHA256,
        runner_sha256=base.sha(Path(__file__)),
        orca_input_sha256=base.sha(inp),
        mpi_ranks=ranks,
        timeout_seconds=timeout,
        slurm_job_id=os.environ.get("SLURM_JOB_ID", ""),
        slurm_array_task_id=os.environ.get(
            "SLURM_ARRAY_TASK_ID", ""
        ),
        chemistry_release="NO",
        conformer_selection="NONE",
        started_epoch=time.time(),
    )

    base.write_json_atomic(out / "result.json", record)
    error = None

    try:
        with (out / "orca.out").open("xb") as stdout, \
             (out / "orca.err").open("xb") as stderr:

            process = subprocess.run(
                [str(prod.ORCA), "orca.inp"],
                cwd=out,
                stdout=stdout,
                stderr=stderr,
                timeout=timeout,
                check=False,
            )

        record["exit_code"] = process.returncode

        need(
            process.returncode == 0,
            f"ORCA process return code {process.returncode}",
        )

        normal = False
        converged = False
        geometry_failed = False
        scf_failed = False

        with (out / "orca.out").open(
            errors="replace"
        ) as stream:
            for line in stream:
                upper = line.upper()
                normal |= "ORCA TERMINATED NORMALLY" in upper
                converged |= "OPTIMIZATION HAS CONVERGED" in upper
                geometry_failed |= (
                    "GEOMETRY OPTIMIZATION FAILED" in upper
                )
                scf_failed |= "SCF NOT CONVERGED" in upper

        need(
            normal and converged
            and not geometry_failed and not scf_failed,
            f"ORCA markers: normal={normal}, "
            f"converged={converged}, "
            f"geometry_failed={geometry_failed}, "
            f"scf_failed={scf_failed}",
        )

        optimized = out / "orca.xyz"

        need(
            optimized.is_file()
            and base.read_xyz(optimized) == elements,
            "Optimized XYZ invalid",
        )

        record["optimized_xyz_sha256"] = base.sha(optimized)
        record["status"] = prod.SUCCESS
        (out / prod.SUCCESS).touch(exist_ok=False)

    except (
        OSError, ValueError, RuntimeError,
        subprocess.TimeoutExpired
    ) as exc:
        error = f"{type(exc).__name__}: {exc}"
        record["status"] = prod.FAIL
        record["failure_reason"] = error
        (out / "FAILED_REASON.txt").write_text(error + "\n")

    finally:
        record["finished_epoch"] = time.time()

        for filename, key in [
            ("orca.out", "stdout_sha256"),
            ("orca.err", "stderr_sha256"),
        ]:
            path = out / filename
            if path.is_file():
                record[key] = base.sha(path)

        base.write_json_atomic(
            out / "result.json", record
        )

    print(
        record["status"], row["case_id"],
        row["peptide_id"], error or "", flush=True
    )

    return 0 if record["status"] == prod.SUCCESS else 2


def collect(rows):
    counts = Counter()

    for row in rows:
        path = OUTPUTS / row["case_id"] / "result.json"
        result = read_json(path)

        if result:
            need(
                result.get("recovery_manifest_sha256")
                == base.sha(MANIFEST),
                f"Recovery manifest mismatch: {path}",
            )

        status = result.get("status", "NOT_RUN")
        counts[status] += 1

        print(
            row["peptide_id"], status,
            result.get("failure_reason", "")
        )

    print("===== GEOMETRY RECOVERY V4 =====")
    print("TOTAL:", len(rows))

    for state, count in sorted(counts.items()):
        print(f"{state:43s} {count:4d}")

    print("NO_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION")


def main():
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)

    group.add_argument("--plan", action="store_true")
    group.add_argument("--preflight", action="store_true")
    group.add_argument("--task-id", type=int)
    group.add_argument("--collect", action="store_true")
    args = parser.parse_args()

    if args.plan:
        plan()
        return 0

    rows = read_plan()

    if args.preflight:
        for row in rows:
            verify_snapshot(row)

        print(
            "GEOMETRY_V4_PREFLIGHT_PASS 3/3; NO_QM_EXECUTED"
        )

    elif args.collect:
        collect(rows)

    else:
        need(
            args.task_id is not None
            and 0 <= args.task_id < 3,
            "Task ID must be 0, 1, or 2",
        )
        return run(rows[args.task_id])

    return 0


if __name__ == "__main__":
    sys.exit(main())
