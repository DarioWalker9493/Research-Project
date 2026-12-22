#!/usr/bin/env python3
"""Restart AMD22 TIMEOUT tasks from their latest valid xTB trajectory frame."""

import json
import math
import sys
import tempfile
from collections import deque
from pathlib import Path

import run_amd22_opt_resume_v2 as v2

old = v2.old

TIMEOUT_INDICES = (0, 1, 3, 7, 19)

NEW_DEST = old.ROOT / (
    "data/qm/msa_free/xtb_recovery/"
    "amd22_scc_opt_restart_v4"
)

PREVIOUS_DEST = v2.DEST

# Optional isolated output directory for repeated recovery runs.
import os as _restart_os
_restart_suffix = _restart_os.environ.get("AMD_RESTART_SUFFIX", "")
if _restart_suffix:
    if not _restart_suffix.startswith("_") or not _restart_suffix[1:].replace("_", "").isalnum():
        raise ValueError("Invalid AMD_RESTART_SUFFIX")
    NEW_DEST = NEW_DEST.with_name(NEW_DEST.name + _restart_suffix)

ORIGINAL_VALIDATE = v2.validate


def recent_frames(path, expected_elements):
    """Keep up to 25 most recent complete, correctly ordered XYZ frames."""
    frames = deque(maxlen=None)
    count = 0

    with path.open(errors="replace") as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            if not header.strip():
                continue

            try:
                n = int(header.strip())
            except ValueError:
                break

            comment = handle.readline()
            atoms = [handle.readline() for _ in range(n)]

            if not comment or any(not line for line in atoms):
                break

            if n != len(expected_elements):
                continue

            try:
                columns = [line.split() for line in atoms]
                symbols = [c[0].capitalize() for c in columns]
                coordinates = [
                    [float(x) for x in c[1:4]]
                    for c in columns
                ]

                if symbols != [e.capitalize() for e in expected_elements]:
                    continue

                if not all(
                    math.isfinite(x)
                    for xyz in coordinates
                    for x in xyz
                ):
                    continue

            except (ValueError, IndexError):
                continue

            count += 1
            xyz = f"{n}\n{comment}" + "".join(atoms)
            frames.append((count, xyz))

    return count, list(frames)


def prepare(index):
    if index not in TIMEOUT_INDICES:
        raise ValueError(f"Index {index} was not an AMD22 timeout")

    pid, candidate, meta, topology, elements, original = (
        ORIGINAL_VALIDATE(index)
    )

    previous = PREVIOUS_DEST / pid

    report = json.loads(
        (previous / "selection.json").read_text()
    )

    if report.get("status") != "STARTED":
        raise ValueError(
            f"{pid}: expected interrupted STARTED status, "
            f"got {report.get('status')}"
        )

    trajectory = previous / "optimization" / "xtbopt.log"

    if not trajectory.is_file():
        raise FileNotFoundError(
            f"{pid}: no xtbopt.log; inspect existing xTB files"
        )

    total, frames = recent_frames(trajectory, elements)

    if not frames:
        raise ValueError(f"{pid}: no complete trajectory frames")

    selected = None
    errors = []

    with tempfile.TemporaryDirectory() as tmp:
        temp_xyz = Path(tmp) / "restart.xyz"

        for frame_number, contents in reversed(frames):
            temp_xyz.write_text(contents)

            try:
                check_elements, coords = old.read_xyz(temp_xyz)

                if check_elements != elements:
                    raise ValueError("Atom order mismatch")

                old.check_candidate(
                    topology,
                    elements,
                    original,
                    coords,
                    len(meta["sequence"]),
                )

                selected = (frame_number, contents)
                break

            except Exception as exc:
                errors.append(f"frame {frame_number}: {exc}")

    if selected is None:
        raise ValueError(
            f"{pid}: no chemistry-QC-passing frame among "
            f"last {len(frames)}; "
            + "; ".join(errors[:3])
        )

    frame_number, xyz = selected

    if (NEW_DEST / pid).exists():
        raise FileExistsError(f"V3 result already exists for {pid}")

    if (NEW_DEST / "_restart_inputs" / f"{pid}.xyz").exists():
        raise FileExistsError(f"V3 restart input already exists for {pid}")

    info = {
        "peptide_id": pid,
        "array_index": index,
        "parent_output": str(previous),
        "parent_trajectory": str(trajectory),
        "parent_trajectory_sha256": old.sha(trajectory),
        "complete_valid_trajectory_frames": total,
        "selected_frame_number": frame_number,
        "selected_last_qc_valid_frame": frame_number == total,
        "restart_strategy": "latest chemistry-QC-passing trajectory frame",
    }

    return (pid, meta, topology, elements, original, xyz, info)


def run(index):
    pid, meta, topology, elements, original, xyz, info = prepare(index)

    source_dir = NEW_DEST / "_restart_inputs"
    source_dir.mkdir(parents=True, exist_ok=True)

    restart_xyz = source_dir / f"{pid}.xyz"
    restart_info = source_dir / f"{pid}.json"

    with restart_xyz.open("x") as f:
        f.write(xyz)

    info["restart_xyz_sha256"] = old.sha(restart_xyz)

    with restart_info.open("x") as f:
        json.dump(info, f, indent=2)
        f.write("\n")

    print(
        f"{pid}: restarting from trajectory frame "
        f"{info['selected_frame_number']}/"
        f"{info['complete_valid_trajectory_frames']}",
        flush=True,
    )

    # Reuse the already tested v2 optimization and result-QC workflow.
    v2.DEST = NEW_DEST
    v2.validate = lambda _: (
        pid,
        restart_xyz,
        meta,
        topology,
        elements,
        original,
    )

    return v2.run(index)


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--check-all":
        failed = []

        for i in TIMEOUT_INDICES:
            try:
                pid, _, _, _, _, _, info = prepare(i)
                print(
                    f"PASS {i:02d} {pid}: "
                    f"frame {info['selected_frame_number']}/"
                    f"{info['complete_valid_trajectory_frames']}"
                )
            except Exception as exc:
                failed.append(i)
                print(f"REVIEW {i:02d}: {exc}")

        print(f"\nRESTART READY: {len(TIMEOUT_INDICES) - len(failed)}/{len(TIMEOUT_INDICES)}")
        sys.exit(1 if failed else 0)

    if len(sys.argv) != 2:
        sys.exit("Usage: script.py --check-all | ARRAY_INDEX")

    sys.exit(run(int(sys.argv[1])))
