#!/usr/bin/env python3
"""Independent GFN2 recovery of candidates 02/03 for dbaasps_14325.

Original results and repaired geometries remain read-only.
Each candidate has a separate output directory.
"""
import json
import sys
from pathlib import Path

import numpy as np

import run_msa_free_supported_fallback_v1 as core
import run_msa_free_final4_v1 as repair

PID = "dbaasps_14325"

OLD_PLAN = core.PLAN
OLD_RESULT = (
    core.DEST / PID / "result.json"
)

PLAN = (
    core.ART /
    "msa_free_14325_alternatives_plan_v1.json"
)

DEST = (
    core.BASE /
    "msa_free_14325_alternatives_v1"
)


def candidates():
    matches = [
        row for row in core.table(core.MANIFEST)
        if row["peptide_id"] == PID
    ]

    if len(matches) != 1:
        raise ValueError("Manifest ID mismatch")

    row = matches[0]

    if (
        row["group"] != "n_acyl"
        or int(row["charge"]) != 3
    ):
        raise ValueError("Unexpected chemistry")

    old = json.loads(OLD_RESULT.read_text())

    if (
        old["peptide_id"] != PID
        or old["status"] != "NOT_FINAL_QM_RESULT"
    ):
        raise ValueError("Previous recovery status changed")

    original_plan = json.loads(OLD_PLAN.read_text())

    previous_tasks = [
        task for task in original_plan["tasks"]
        if task["peptide_id"] == PID
    ]

    if len(previous_tasks) != 1:
        raise ValueError("Original task mismatch")

    available, atoms, original_sha = (
        repair.validate_repairs(PID, row)
    )

    if (
        previous_tasks[0]["source_sha256"]
        != available[0]["source_sha256"]
        or old["source_sha256"]
        != available[0]["source_sha256"]
    ):
        raise ValueError("Candidate 01 provenance mismatch")

    if len({
        item["source_sha256"] for item in available
    }) != 3:
        raise ValueError("Candidate geometries are not distinct")

    top, elements, original = core.context(row)

    atoms_list = list(top.atoms())

    assert atoms_list[73].name == "CG"
    assert atoms_list[75].name == "HG3"
    assert atoms_list[160].name == "O"

    selected = []

    for item in available[1:]:
        source = Path(item["source"])
        symbols, xyz = core.read_xyz(source)

        if symbols != elements:
            raise ValueError("Atom order mismatch")

        ch = float(np.linalg.norm(
            xyz[73] - xyz[75]
        ))

        oh = float(np.linalg.norm(
            xyz[160] - xyz[75]
        ))

        other = min(
            float(np.linalg.norm(
                xyz[i] - xyz[75]
            ))
            for i, symbol in enumerate(elements)
            if symbol != "H" and i != 73
        )

        if not (
            1.00 <= ch <= 1.20
            and oh >= 1.40
            and other >= 1.35
        ):
            raise ValueError(
                f"Unsafe start geometry: {item['candidate']}"
            )

        selected.append({
            "peptide_id": PID,
            "candidate": item["candidate"],
            "group": row["group"],
            "charge": int(row["charge"]),
            "atoms": atoms,
            "source": str(source),
            "source_sha256": item["source_sha256"],
            "original_sha256": original_sha,
            "source_screen": {
                "c_h_angstrom": round(ch, 6),
                "o_h_angstrom": round(oh, 6),
                "nearest_other_heavy_angstrom": round(
                    other, 6
                ),
            },
        })

    if len(selected) != 2:
        raise ValueError("Expected two alternatives")

    return selected


def prepare():
    if PLAN.exists():
        raise FileExistsError(PLAN)

    selected = candidates()

    for index, task in enumerate(selected):
        target = (
            DEST / task["candidate"] / PID
        )

        if target.exists():
            raise FileExistsError(target)

        print(
            f"READY {index}: {PID} "
            f"{task['candidate']} "
            f"OH={task['source_screen']['o_h_angstrom']:.4f} A",
            flush=True
        )

    frozen = {
        "version": 1,
        "purpose": "14325_candidate_02_and_03",
        "runner_sha256": core.sha(
            Path(__file__).resolve()
        ),
        "core_sha256": core.sha(
            Path(core.__file__).resolve()
        ),
        "repair_helper_sha256": core.sha(
            Path(repair.__file__).resolve()
        ),
        "old_plan_sha256": core.sha(OLD_PLAN),
        "old_result_sha256": core.sha(OLD_RESULT),
        "manifest_sha256": core.sha(core.MANIFEST),
        "af3_sha256": core.sha(core.AF3),
        "tasks": selected,
    }

    PLAN.parent.mkdir(parents=True, exist_ok=True)

    with PLAN.open("x") as stream:
        json.dump(frozen, stream, indent=2)
        stream.write("\n")

    print("14325_ALTERNATIVES_PREPARE_PASS")


def run(index):
    if index not in (0, 1):
        raise ValueError("Index must be 0 or 1")

    frozen = json.loads(PLAN.read_text())

    if (
        frozen["version"] != 1
        or frozen["purpose"]
        != "14325_candidate_02_and_03"
        or frozen["tasks"] != candidates()
        or frozen["runner_sha256"]
        != core.sha(Path(__file__).resolve())
        or frozen["core_sha256"]
        != core.sha(Path(core.__file__).resolve())
        or frozen["repair_helper_sha256"]
        != core.sha(Path(repair.__file__).resolve())
        or frozen["old_plan_sha256"]
        != core.sha(OLD_PLAN)
        or frozen["old_result_sha256"]
        != core.sha(OLD_RESULT)
        or frozen["manifest_sha256"]
        != core.sha(core.MANIFEST)
        or frozen["af3_sha256"]
        != core.sha(core.AF3)
    ):
        raise ValueError("Frozen provenance mismatch")

    task = frozen["tasks"][index]

    # Modification applies only inside this job's Python process.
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
