#!/usr/bin/env python3
"""Immutable, provenance-gated recovery of two alternative conformers for 516."""

import json
import sys
from pathlib import Path

import run_msa_free_supported_fallback_v1 as core
import run_msa_free_final4_v1 as final4

PID = "dbaasps_516"
DEST = core.BASE / "msa_free_516_alternatives_v1"
PLAN = core.ART / "msa_free_516_alternatives_plan_v1.json"
PREVIOUS = final4.DEST / PID / "result.json"


def tasks():
    rows = [
        r for r in core.table(core.MANIFEST)
        if r["peptide_id"] == PID
    ]

    if len(rows) != 1 or rows[0]["group"] != "act_amd":
        raise ValueError("Unexpected peptide metadata")

    row = rows[0]
    previous = json.loads(PREVIOUS.read_text())

    if previous["status"] != "NOT_FINAL_QM_RESULT":
        raise ValueError("Previous result is not eligible for retry")

    candidates, atoms, original_sha = final4.validate_repairs(
        PID, row
    )

    old_plan = json.loads(final4.PLAN.read_text())

    if (
        len(old_plan["tasks"]) != 4
        or old_plan["tasks"][3]["peptide_id"] != PID
        or old_plan["tasks"][3]["source_sha256"]
           != candidates[0]["source_sha256"]
    ):
        raise ValueError("Previous candidate provenance mismatch")

    if candidates[1]["source_sha256"] == candidates[2]["source_sha256"]:
        raise ValueError("Alternative candidates are identical")

    result = []

    for candidate in candidates[1:]:
        name = candidate["candidate"]

        result.append({
            "peptide_id": PID,
            "candidate": name,
            "group": row["group"],
            "charge": int(row["charge"]),
            "atoms": atoms,
            "source": candidate["source"],
            "source_sha256": candidate["source_sha256"],
            "original_sha256": original_sha,
        })

    return result


def prepare():
    if PLAN.exists():
        raise FileExistsError(PLAN)

    selected = tasks()

    for i, task in enumerate(selected):
        target = DEST / task["candidate"] / PID

        if target.exists():
            raise FileExistsError(target)

        print(
            f"READY {i}: {PID} {task['candidate']}",
            flush=True
        )

    frozen = {
        "version": 1,
        "purpose": "retry_candidate_02_and_03_only",
        "runner_sha256": core.sha(Path(__file__).resolve()),
        "core_runner_sha256": core.sha(Path(core.__file__).resolve()),
        "previous_result_sha256": core.sha(PREVIOUS),
        "previous_plan_sha256": core.sha(final4.PLAN),
        "manifest_sha256": core.sha(core.MANIFEST),
        "af3_sha256": core.sha(core.AF3),
        "tasks": selected,
    }

    with PLAN.open("x") as f:
        json.dump(frozen, f, indent=2)
        f.write("\n")

    print("ALTERNATIVE_516_PREPARE_PASS", flush=True)


def run(index):
    if index not in (0, 1):
        raise ValueError("Task index must be 0 or 1")

    plan = json.loads(PLAN.read_text())

    if (
        plan["version"] != 1
        or plan["tasks"] != tasks()
        or core.sha(Path(__file__).resolve())
           != plan["runner_sha256"]
        or core.sha(Path(core.__file__).resolve())
           != plan["core_runner_sha256"]
        or core.sha(PREVIOUS)
           != plan["previous_result_sha256"]
        or core.sha(final4.PLAN)
           != plan["previous_plan_sha256"]
        or core.sha(core.MANIFEST)
           != plan["manifest_sha256"]
        or core.sha(core.AF3)
           != plan["af3_sha256"]
    ):
        raise ValueError("Frozen provenance mismatch")

    task = plan["tasks"][index]

    # Change paths only inside this isolated Python process.
    core.PLAN = PLAN
    core.DEST = DEST / task["candidate"]

    return core.run_task(index)


if __name__ == "__main__":
    try:
        if len(sys.argv) != 2:
            raise ValueError("Usage: --prepare | INDEX")

        if sys.argv[1] == "--prepare":
            prepare()
        else:
            sys.exit(run(int(sys.argv[1])))

    except Exception as exc:
        print(
            f"FATAL {type(exc).__name__}: {exc}",
            file=sys.stderr,
            flush=True
        )
        sys.exit(2)
