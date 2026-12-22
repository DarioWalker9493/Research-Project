#!/usr/bin/env python3
"""Frozen four-peptide xTB recovery using existing production runner."""

import json
import sys
from pathlib import Path

import run_msa_free_supported_fallback_v1 as core

IDS = (
    "dbaasps_14326",
    "dbaasps_14340",
    "dbaasps_17340",
    "dbaasps_516",
)

OLD_PLAN = core.PLAN
OLD_DEST = core.DEST

PLAN = core.ART / "msa_free_final4_fallback_plan_v1.json"

DEST = (
    core.BASE / "msa_free_final4_fallback_v1"
)

REPAIRS = (
    core.BASE / "msa_free_terminal_clash_repair_v1"
)

RUNNER = Path(core.__file__).resolve()


def get_rows():
    rows = {
        r["peptide_id"]: r
        for r in core.table(core.MANIFEST)
    }
    return rows


def validate_old_plan():
    old = json.loads(OLD_PLAN.read_text())
    ids = [t["peptide_id"] for t in old["tasks"]]

    if len(ids) != 20 or len(set(ids)) != 20:
        raise ValueError("Original 20-task plan mismatch")

    if set(ids) & set(IDS):
        raise ValueError("Final-four IDs overlap original batch")

    return core.sha(OLD_PLAN)


def validate_repairs(pid, row):
    folder = REPAIRS / pid
    manifest = folder / "repair_manifest.json"

    records = json.loads(manifest.read_text())

    if (
        len(records) != 3
        or {r["candidate"] for r in records}
        != {"candidate_01", "candidate_02", "candidate_03"}
    ):
        raise ValueError(f"Invalid repair candidates: {pid}")

    top, elements, original = core.context(row)

    original_path = core.ORIG / pid / "input.xyz"
    original_sha = core.sha(original_path)

    candidates = []

    for record in sorted(
        records, key=lambda r: r["candidate"]
    ):
        name = record["candidate"]

        source = (
            folder / name / "repaired_input.xyz"
        )

        if (
            record["peptide_id"] != pid
            or record["group"] != row["group"]
            or record["source_xyz_sha256"] != original_sha
            or core.sha(source)
            != record["repaired_xyz_sha256"]
        ):
            raise ValueError(
                f"Repair provenance mismatch: {pid}/{name}"
            )

        metrics = core.chemistry_qc(
            row, top, elements, original, source
        )

        if metrics != record["chemistry_qc"]:
            raise ValueError(
                f"Independent recheck mismatch: {pid}/{name}"
            )

        candidates.append({
            "candidate": name,
            "source": str(source),
            "source_sha256": core.sha(source),
            "qc_metrics": metrics,
        })

    return candidates, len(elements), original_sha


def prepare():
    if PLAN.exists():
        raise FileExistsError(
            f"Plan already exists: {PLAN}"
        )

    old_sha = validate_old_plan()
    rows = get_rows()

    tasks = []

    for pid in IDS:
        row = rows[pid]

        if row["group"] not in (
            "act_amd", "n_acyl"
        ):
            raise ValueError(
                f"Unexpected group: {pid}"
            )

        if pid in (
            core.PENDING
            | core.REVIEW
            | core.ORCA_RUNNING
            | core.previous_success_ids()
        ):
            raise ValueError(
                f"Already reserved or recovered: {pid}"
            )

        if (DEST / pid).exists():
            raise FileExistsError(
                f"Existing four-peptide output: {pid}"
            )

        if (OLD_DEST / pid).exists():
            raise ValueError(
                f"Already processed by first batch: {pid}"
            )

        candidates, atoms, original_sha = (
            validate_repairs(pid, row)
        )

        # Start from the first geometrically accepted conformer.
        chosen = candidates[0]

        tasks.append({
            "peptide_id": pid,
            "group": row["group"],
            "charge": int(row["charge"]),
            "atoms": atoms,
            "source": chosen["source"],
            "source_sha256": chosen["source_sha256"],
            "original_sha256": original_sha,
            "candidates": candidates,
        })

        print(
            f"READY {pid} | "
            f"{row['group']} | "
            f"{len(candidates)} QC-PASS candidates",
            flush=True
        )

    if len(tasks) != 4:
        raise ValueError("Expected four tasks")

    plan = {
        "version": 1,
        "purpose": "separate_final_four",
        "runner_sha256": core.sha(RUNNER),
        "original_20_plan_sha256": old_sha,
        "manifest_sha256": core.sha(core.MANIFEST),
        "af3_sha256": core.sha(core.AF3),
        "tasks": tasks,
    }

    PLAN.parent.mkdir(parents=True, exist_ok=True)

    with PLAN.open("x") as f:
        json.dump(plan, f, indent=2)
        f.write("\n")

    print("\nFINAL FOUR PREPARATION PASS")
    print("TASKS:", len(tasks))
    print("PLAN:", PLAN)


def run(index):
    plan = json.loads(PLAN.read_text())

    if (
        plan["version"] != 1
        or len(plan["tasks"]) != 4
        or core.sha(RUNNER)
        != plan["runner_sha256"]
        or core.sha(OLD_PLAN)
        != plan["original_20_plan_sha256"]
        or core.sha(core.MANIFEST)
        != plan["manifest_sha256"]
        or core.sha(core.AF3)
        != plan["af3_sha256"]
    ):
        raise ValueError("Frozen plan/code SHA mismatch")

    if not 0 <= index < 4:
        raise IndexError(index)

    task = plan["tasks"][index]

    if task["peptide_id"] != IDS[index]:
        raise ValueError("Task ID ordering mismatch")

    row = get_rows()[IDS[index]]

    candidates, atoms, original_sha = validate_repairs(
        IDS[index], row
    )

    if (
        atoms != task["atoms"]
        or original_sha != task["original_sha256"]
        or candidates != task["candidates"]
    ):
        raise ValueError("Repair provenance changed")

    # Only modify the imported module's references in this
    # dedicated process. The original frozen plan is untouched.
    core.PLAN = PLAN
    core.DEST = DEST

    return core.run_task(index)


if __name__ == "__main__":
    try:
        if len(sys.argv) == 2 and sys.argv[1] == "--prepare":
            prepare()

        elif (
            len(sys.argv) == 2
            and sys.argv[1].isdigit()
        ):
            sys.exit(run(int(sys.argv[1])))

        else:
            raise ValueError(
                "Usage: script.py --prepare | INDEX"
            )

    except Exception as exc:
        print(
            f"FATAL {type(exc).__name__}: {exc}",
            file=sys.stderr,
            flush=True
        )
        sys.exit(2)
