#!/usr/bin/env python3
"""Full-MSA ORCA native GFN2-xTB SCF recovery v3, 84 audited cases."""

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
    "artifacts/qm_full_msa/"
    "full_msa_orca_failure_audit_fast_v1.csv"
)

V2_MANIFEST = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_orca_native_recovery_v2.csv"
)

MANIFEST = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_orca_scf_recovery_v3.csv"
)

INPUTS = ROOT / (
    "data/qm/full_msa/orca_native/"
    "scf_recovery_v3_inputs"
)

OUTPUTS = ROOT / (
    "data/qm/full_msa/orca_native/"
    "gfn2_alpb_water_scf_recovery_v3"
)

COLUMNS = [
    "recovery_id",
    "xtb_task_id",
    "case_id",
    "peptide_id",
    "cohort",
    "prior_stage",
    "prior_result",
    "restart_source",
    "restart_xyz",
    "restart_sha256",
    "source_sha256",
    "audit_sha256",
    "charge",
    "multiplicity",
    "atom_count",
]


def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def read_json(path):
    return json.loads(path.read_text()) if path.is_file() else {}


def verify_v2_exclusion():
    need(
        V2_MANIFEST.is_file(),
        f"Missing concurrent v2 manifest: {V2_MANIFEST}",
    )

    sidecar = V2_MANIFEST.with_suffix(".sha256")

    need(
        sidecar.is_file()
        and sidecar.read_text().split()
        == [base.sha(V2_MANIFEST), V2_MANIFEST.name],
        "Recovery v2 manifest SHA mismatch",
    )

    with V2_MANIFEST.open(newline="") as stream:
        cases = [
            r["case_id"]
            for r in csv.DictReader(stream)
        ]

    need(
        len(cases) == len(set(cases)) == 192,
        "Invalid recovery v2 cohort",
    )

    return set(cases)


def validate_prior(source, stage):
    case = source["xtb_case_id"]

    if stage == "ORIGINAL":
        folder = prod.RESULTS / case
    elif stage == "RECOVERY_V1":
        folder = v1.OUTPUTS / case
    else:
        raise RuntimeError(f"Unexpected prior stage: {stage}")

    record = read_json(folder / "result.json")

    need(
        record.get("status") == prod.FAIL
        and record.get("case_id") == case
        and record.get("peptide_id") == source["peptide_id"]
        and record.get("manifest_sha256")
            == base.EXPECTED_MANIFEST_SHA256
        and (
            record.get("source_xyz_sha256")
            or record.get("source_sha256")
        ) == source["xyz_sha256"],
        f"Previous result provenance/status mismatch: {case}",
    )

    if stage == "RECOVERY_V1":
        need(
            record.get("recovery_manifest_sha256")
            == base.sha(v1.MANIFEST),
            f"Recovery v1 provenance mismatch: {case}",
        )

    stdout = folder / "orca.out"
    need(stdout.is_file(), f"ORCA log missing: {case}")

    ending = subprocess.run(
        ["tail", "-n", "150", str(stdout)],
        text=True,
        capture_output=True,
        check=True,
        errors="replace",
        timeout=120,
    ).stdout

    need(
        "SCF NOT CONVERGED AFTER 125 CYCLES" in ending
        and "ORCA finished by error termination in LEANSCF"
        in ending,
        f"Expected SCF failure not confirmed: {case}",
    )

    return folder


def plan():
    need(
        not MANIFEST.exists(),
        "Frozen v3 manifest already exists; refusing overwrite",
    )
    need(AUDIT.is_file(), f"Missing audit CSV: {AUDIT}")

    audit_sha = base.sha(AUDIT)

    with AUDIT.open(newline="") as stream:
        audit_rows = list(csv.DictReader(stream))

    need(
        len(audit_rows) == 87
        and Counter(
            r["category"] for r in audit_rows
        ) == {"SCF": 84, "GEOMETRY": 3},
        "Audit is not the expected 84-SCF/3-geometry cohort",
    )

    sources = base.read_manifest()
    v2cases = verify_v2_exclusion()

    planned = []
    cases = set()
    snapshots = []

    scf_rows = sorted(
        (
            r for r in audit_rows
            if r["category"] == "SCF"
        ),
        key=lambda r: int(r["task_id"]),
    )

    for audit in scf_rows:
        index = int(audit["task_id"])

        need(0 <= index < 1225, f"Invalid task ID {index}")

        source = sources[index]
        case = source["xtb_case_id"]

        need(
            case == audit["case_id"]
            and source["peptide_id"] == audit["peptide_id"]
            and case not in cases
            and case not in v2cases,
            f"Case mismatch/overlap: {case}",
        )

        cases.add(case)

        need(
            read_json(
                prod.RESULTS / case / "result.json"
            ).get("status") != prod.SUCCESS
            and read_json(
                v1.OUTPUTS / case / "result.json"
            ).get("status") != prod.SUCCESS,
            f"Previously successful case: {case}",
        )

        _, elements = base.verify_case(source)

        folder = validate_prior(source, audit["stage"])

        previous_xyz = folder / "orca.xyz"

        content, frames = v1.saved_frames(
            previous_xyz, elements
        )

        need(
            content is not None and frames >= 1,
            f"No complete prior orca.xyz: {case}",
        )

        target = INPUTS / (case + ".xyz")

        row = dict(
            recovery_id=len(planned),
            xtb_task_id=index,
            case_id=case,
            peptide_id=source["peptide_id"],
            cohort=source["cohort"],
            prior_stage=audit["stage"],
            prior_result=str(
                (folder / "result.json").relative_to(ROOT)
            ),
            restart_source=str(
                previous_xyz.relative_to(ROOT)
            ),
            restart_xyz=str(target.relative_to(ROOT)),
            restart_sha256=v1.sha(content.encode()),
            source_sha256=source["xyz_sha256"],
            audit_sha256=audit_sha,
            charge=source["charge"],
            multiplicity=source["multiplicity"],
            atom_count=source["atom_count"],
        )

        planned.append(row)
        snapshots.append((target, content))

    need(
        len(planned) == len(cases) == 84,
        "Expected exactly 84 unique cases",
    )

    INPUTS.mkdir(parents=True, exist_ok=True)

    for target, content in snapshots:
        payload = content.encode()

        if target.exists():
            need(
                target.read_bytes() == payload,
                f"Existing restart changed: {target}",
            )
        else:
            with target.open("xb") as stream:
                stream.write(payload)

    MANIFEST.parent.mkdir(parents=True, exist_ok=True)

    with MANIFEST.open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=COLUMNS,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(planned)

    MANIFEST.with_suffix(".sha256").write_text(
        f"{base.sha(MANIFEST)}  {MANIFEST.name}\n"
    )

    counts = Counter(
        r["prior_stage"] for r in planned
    )

    print("===== SCF RECOVERY V3 FROZEN =====")
    print("TOTAL:", len(planned))
    print("ORIGINAL:", counts["ORIGINAL"])
    print("RECOVERY_V1:", counts["RECOVERY_V1"])
    print("MANIFEST:", MANIFEST)
    print("ARRAY=0-83; NO_QM_EXECUTED; TIGHTOPT")


def read_plan():
    need(MANIFEST.is_file(), f"Missing manifest: {MANIFEST}")

    checksum = MANIFEST.with_suffix(".sha256")

    need(
        checksum.is_file()
        and checksum.read_text().split()
        == [base.sha(MANIFEST), MANIFEST.name],
        "SCF recovery v3 manifest SHA mismatch",
    )

    with MANIFEST.open(newline="") as stream:
        rows = list(csv.DictReader(stream))

    need(
        len(rows) == 84
        and all(
            int(r["recovery_id"]) == i
            for i, r in enumerate(rows)
        ),
        "Expected frozen 84-task v3 array",
    )

    need(
        len({r["case_id"] for r in rows}) == 84,
        "Duplicate v3 case",
    )

    need(
        not (
            {r["case_id"] for r in rows}
            & verify_v2_exclusion()
        ),
        "Recovery v2 and v3 cohort overlap",
    )

    return rows


def verify_snapshot(row):
    source = base.read_manifest()[
        int(row["xtb_task_id"])
    ]

    _, elements = base.verify_case(source)

    need(
        row["case_id"] == source["xtb_case_id"]
        and row["peptide_id"] == source["peptide_id"]
        and row["source_sha256"] == source["xyz_sha256"]
        and int(row["charge"]) == int(source["charge"])
        and int(row["multiplicity"])
            == int(source["multiplicity"])
        and int(row["atom_count"]) == len(elements)
        and row["audit_sha256"] == base.sha(AUDIT),
        f"Case/audit provenance mismatch: {row['case_id']}",
    )

    xyz = ROOT / row["restart_xyz"]

    need(
        xyz.is_file()
        and base.sha(xyz) == row["restart_sha256"]
        and base.read_xyz(xyz) == elements,
        f"Restart XYZ invalid: {row['case_id']}",
    )

    return xyz, elements


def run(row):
    source, elements = verify_snapshot(row)

    need(prod.ORCA.is_file(), "ORCA binary missing")

    ranks = int(os.environ.get("SLURM_NTASKS", "0"))

    need(
        ranks == 4,
        "This frozen cohort requires exactly four MPI ranks",
    )

    timeout = int(
        os.environ.get("ORCA_TIMEOUT_SECONDS", "82800")
    )
    need(60 <= timeout <= 82800, "Invalid ORCA timeout")

    case = row["case_id"]
    out = OUTPUTS / case

    out.parent.mkdir(parents=True, exist_ok=True)

    need(
        not out.exists(),
        f"Output already exists; refusing overwrite: {out}",
    )

    out.mkdir(exist_ok=False)

    shutil.copyfile(source, out / "input.xyz")

    need(
        base.sha(out / "input.xyz")
        == row["restart_sha256"],
        "Copied input mismatch",
    )

    inp = out / "orca.inp"

    inp.write_text(
        "! Native-GFN2-xTB ALPB(Water) TightOpt VerySlowConv\n"
        "%maxcore 12000\n"
        "%pal\n"
        "  nprocs 4\n"
        "end\n"
        "%scf\n"
        "  UseXTBMixer false\n"
        "  MaxIter 500\n"
        "end\n"
        "%geom\n"
        "  MaxIter 1800\n"
        "end\n"
        f'* xyzfile {row["charge"]} '
        f'{row["multiplicity"]} input.xyz\n'
    )

    record = dict(
        row,
        status="STARTED",
        method=prod.MODEL,
        scf_intervention=(
            "UseXTBMixer=false;VerySlowConv;MaxIter=500"
        ),
        restart_kind="GEOMETRY_RESTART",
        recovery_manifest_sha256=base.sha(MANIFEST),
        manifest_sha256=base.EXPECTED_MANIFEST_SHA256,
        runner_sha256=base.sha(Path(__file__)),
        orca_input_sha256=base.sha(inp),
        slurm_job_id=os.environ.get("SLURM_JOB_ID", ""),
        slurm_array_task_id=os.environ.get(
            "SLURM_ARRAY_TASK_ID", ""
        ),
        timeout_seconds=timeout,
        mpi_ranks=ranks,
        chemistry_release="NO",
        conformer_selection="NONE",
        started_epoch=time.time(),
    )

    base.write_json_atomic(out / "result.json", record)
    error = None

    try:
        with (out / "orca.out").open("xb") as stdout, \
             (out / "orca.err").open("xb") as stderr:

            completed = subprocess.run(
                [str(prod.ORCA), "orca.inp"],
                cwd=out,
                stdout=stdout,
                stderr=stderr,
                timeout=timeout,
                check=False,
            )

        record["exit_code"] = completed.returncode

        need(
            completed.returncode == 0,
            f"ORCA process return code {completed.returncode}",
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
            and not geometry_failed
            and not scf_failed,
            f"ORCA markers: normal={normal}, "
            f"converged={converged}, "
            f"geometry_failed={geometry_failed}, "
            f"scf_failed={scf_failed}",
        )

        optimized = out / "orca.xyz"

        need(
            optimized.is_file()
            and base.read_xyz(optimized) == elements,
            "Optimized geometry missing or invalid",
        )

        record["optimized_xyz_sha256"] = base.sha(
            optimized
        )

        record["status"] = prod.SUCCESS
        (out / prod.SUCCESS).touch(exist_ok=False)

    except (
        OSError,
        ValueError,
        RuntimeError,
        subprocess.TimeoutExpired,
    ) as exc:
        error = f"{type(exc).__name__}: {exc}"

        record["status"] = prod.FAIL
        record["failure_reason"] = error

        (out / "FAILED_REASON.txt").write_text(
            error + "\n"
        )

    finally:
        record["finished_epoch"] = time.time()

        for name, key in (
            ("orca.out", "stdout_sha256"),
            ("orca.err", "stderr_sha256"),
        ):
            path = out / name
            if path.is_file():
                record[key] = base.sha(path)

        base.write_json_atomic(
            out / "result.json", record
        )

    print(
        record["status"],
        case,
        row["peptide_id"],
        error or "",
        flush=True,
    )

    return (
        0 if record["status"] == prod.SUCCESS else 2
    )


def collect(rows):
    counts = Counter()

    for row in rows:
        result = read_json(
            OUTPUTS / row["case_id"] / "result.json"
        )

        if result:
            need(
                result.get("recovery_manifest_sha256")
                == base.sha(MANIFEST),
                f"Recovery v3 provenance mismatch: {row['case_id']}",
            )

        counts[result.get("status", "NOT_RUN")] += 1

    print("===== FULL-MSA SCF RECOVERY V3 =====")
    print("TOTAL:", len(rows))

    for state, count in sorted(counts.items()):
        print(f"{state:43s} {count:4d}")

    print("NO_CHEMISTRY_RELEASE; NO_CONFORMER_SELECTION")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__
    )

    group = parser.add_mutually_exclusive_group(
        required=True
    )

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
        for row in rows:
            verify_snapshot(row)

        print(
            "SCF_RECOVERY_V3_PREFLIGHT_PASS 84/84; "
            "NO_QM_EXECUTED"
        )

    elif args.collect:
        collect(rows)

    else:
        need(
            args.task_id is not None
            and 0 <= args.task_id < len(rows),
            "Task index must be 0..83",
        )
        return run(rows[args.task_id])

    return 0


if __name__ == "__main__":
    sys.exit(main())
