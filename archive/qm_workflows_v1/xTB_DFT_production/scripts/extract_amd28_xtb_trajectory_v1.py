#!/usr/bin/env python3
"""Extract preliminary geometry-restart candidates for 28 AMD-only peptides.

Original xTB data is read-only. Extracted structures are NOT yet
chemically/topologically validated or accepted QM results.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import tempfile
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"
META = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "terminal_amd_only_manifest.csv"
)
REMAINING = ART / "msa_free_remaining_recovery_v1.csv"
XTB = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"
RAW = ROOT / "data/raw/dbaasp/peptides"
DEST = ROOT / "data/qm/msa_free/conformer_recovery"

OUTPUT = ART / "amd28_xtb_trajectory_candidates_v1.csv"
SUMMARY = ART / "amd28_xtb_trajectory_audit_v1.csv"


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_frame(stream):
    header = stream.readline()
    while header and not header.strip():
        header = stream.readline()

    if not header:
        return None

    n = int(header.strip())
    if n <= 0:
        raise ValueError("Invalid XYZ atom count")

    comment = stream.readline()
    if not comment:
        raise ValueError("Missing XYZ comment")

    elements, coords = [], []

    for _ in range(n):
        fields = stream.readline().split()
        if len(fields) < 4:
            raise ValueError("Incomplete XYZ frame")

        values = [float(x) for x in fields[1:4]]
        if not all(math.isfinite(v) for v in values):
            raise ValueError("Non-finite coordinates")

        elements.append(fields[0].capitalize())
        coords.append(values)

    return elements, np.asarray(coords), comment.strip()


def read_xyz(path):
    with path.open(errors="replace") as f:
        frame = read_frame(f)
        if frame is None or f.read().strip():
            raise ValueError(f"Invalid XYZ: {path}")
    return frame


def steric_metrics(elements, coords):
    nearest = cKDTree(coords).query(coords, k=2)[0][:, 1]
    min_all = float(nearest.min())

    heavy = np.array(
        [e != "H" for e in elements],
        dtype=bool,
    )

    if heavy.sum() < 2:
        raise ValueError("Fewer than two heavy atoms")

    heavy_coords = coords[heavy]
    nearest_heavy = cKDTree(heavy_coords).query(
        heavy_coords, k=2
    )[0][:, 1]
    min_heavy = float(nearest_heavy.min())

    accepted = min_all >= 0.55 and min_heavy >= 1.10
    return min_all, min_heavy, accepted


def write_xyz(path, elements, coords, comment):
    with path.open("x", encoding="utf-8") as f:
        f.write(f"{len(elements)}\n{comment}\n")
        for element, p in zip(elements, coords):
            f.write(
                f"{element:<2s} "
                f"{p[0]:.14f} {p[1]:.14f} {p[2]:.14f}\n"
            )


def verify_invocation(pid, charge, multiplicity):
    log = (XTB / pid / "xtb_opt.out").read_text(
        errors="replace"
    )

    calls = set()

    for line in log.splitlines():
        if "program call" not in line or "--chrg" not in line:
            continue

        q = re.search(r"--chrg\s+([+-]?\d+)", line)
        u = re.search(r"--uhf\s+(\d+)", line)

        if not q or not u:
            raise ValueError(
                f"Malformed original xTB invocation: {pid}"
            )

        calls.add((int(q.group(1)), int(u.group(1))))

    if calls != {(charge, multiplicity - 1)}:
        raise ValueError(
            f"Charge/spin mismatch {pid}: {calls}"
        )


def main():
    if OUTPUT.exists() or SUMMARY.exists():
        raise FileExistsError(
            "AMD28 audit output already exists"
        )

    remaining = read_csv(REMAINING)
    meta_rows = read_csv(META)

    meta = {r["peptide_id"]: r for r in meta_rows}

    if len(meta) != len(meta_rows):
        raise ValueError("Duplicate AMD metadata")

    targets = sorted(
        (r for r in remaining if r["group"] == "amd_only"),
        key=lambda r: r["peptide_id"],
    )

    if (
        len(remaining) != 141
        or len(targets) != 28
        or len({r["peptide_id"] for r in targets}) != 28
    ):
        raise ValueError("Unexpected 28-peptide cohort")

    # Preflight all destination directories.
    for row in targets:
        out = DEST / row["peptide_id"] / "amd_scc_trajectory_v1"
        if out.exists():
            raise FileExistsError(
                f"Refusing to overwrite: {out}"
            )

    candidate_rows = []
    audit_rows = []

    print("===== AMD28 TRAJECTORY RECOVERY AUDIT =====")
    print(
        f"{'Peptide':21s} {'Q':>3s} "
        f"{'Frames':>7s} {'Best gnorm':>12s} "
        f"{'Candidates':>10s} {'Status':>12s}"
    )

    for row in targets:
        pid = row["peptide_id"]
        info = meta[pid]

        charge = int(row["charge"])
        mult = int(row["multiplicity"])

        if (
            info["sequence"] != row["sequence"]
            or int(info["charge"]) != charge
            or int(info["multiplicity"]) != mult
            or info["c_terminus"] != "AMD"
            or info["n_terminus"].strip()
            or mult != 1
        ):
            raise ValueError(
                f"AMD metadata/chemistry mismatch: {pid}"
            )

        raw_path = RAW / f"{pid.upper()}.json"
        raw = json.loads(raw_path.read_text(encoding="utf-8"))

        if (
            raw.get("nTerminus") is not None
            or not isinstance(raw.get("cTerminus"), dict)
            or raw["cTerminus"].get("name") != "AMD"
            or any(
                raw.get(field) != []
                for field in (
                    "unusualAminoAcids",
                    "intrachainBonds",
                    "interchainBonds",
                    "coordinationBonds",
                )
            )
        ):
            raise ValueError(
                f"Unexpected original DBAASP chemistry: {pid}"
            )

        folder = XTB / pid
        original = folder / "input.xyz"
        trajectory = folder / "xtbopt.log"

        if (folder / "_XTB_COMPLETE").exists():
            raise ValueError(
                f"Already originally complete: {pid}"
            )

        if not original.is_file():
            raise FileNotFoundError(original)

        verify_invocation(pid, charge, mult)

        elements, start_coords, _ = read_xyz(original)
        original_sha = sha(original)

        frames = 0
        best_gnorm = float("inf")
        best = None
        last = None
        trajectory_error = ""

        if trajectory.is_file():
            try:
                with trajectory.open(errors="replace") as f:
                    while True:
                        record = read_frame(f)

                        if record is None:
                            break

                        els, coords, comment = record

                        if els != elements:
                            raise ValueError(
                                f"Atom ordering differs at frame "
                                f"{frames + 1}"
                            )

                        frames += 1
                        last = (coords, frames)

                        match = re.search(
                            r"\bgnorm:\s*"
                            r"([+-]?\d+(?:\.\d*)?"
                            r"(?:[eE][+-]?\d+)?)",
                            comment,
                            re.I,
                        )

                        if match:
                            gnorm = float(match.group(1))
                            if (
                                math.isfinite(gnorm)
                                and gnorm < best_gnorm
                            ):
                                best_gnorm = gnorm
                                best = (coords, frames)

            except Exception as exc:
                trajectory_error = str(exc)
        else:
            trajectory_error = "No xtbopt.log"

        candidates = []

        if not trajectory_error and frames > 1:
            for name, frame in (
                ("best_gnorm", best),
                ("last", last),
            ):
                if frame is None:
                    continue

                coords, frame_number = frame
                min_all, min_heavy, ok = steric_metrics(
                    elements, coords
                )

                if ok:
                    candidates.append((
                        name,
                        frame_number,
                        coords,
                        min_all,
                        min_heavy,
                    ))

        out = DEST / pid / "amd_scc_trajectory_v1"

        if candidates:
            out.parent.mkdir(parents=True, exist_ok=True)

            with tempfile.TemporaryDirectory(
                dir=out.parent,
                prefix=".amd_scc_trajectory_staging_",
            ) as tmp:
                staging = Path(tmp) / "amd_scc_trajectory_v1"
                staging.mkdir()

                for (
                    name,
                    frame_number,
                    coords,
                    min_all,
                    min_heavy,
                ) in candidates:

                    staged = staging / f"{name}.xyz"

                    write_xyz(
                        staged,
                        elements,
                        coords,
                        f"{pid} AMD trajectory "
                        f"frame={frame_number}",
                    )

                    candidate_rows.append({
                        "peptide_id": pid,
                        "candidate": name,
                        "frame_number": frame_number,
                        "total_frames": frames,
                        "charge": charge,
                        "multiplicity": mult,
                        "natoms": len(elements),
                        "source_xyz": str(original),
                        "source_sha256": original_sha,
                        "source_dbaasp_sha256": sha(raw_path),
                        "trajectory": str(trajectory),
                        "trajectory_sha256": sha(trajectory),
                        "candidate_xyz": str(
                            out / f"{name}.xyz"
                        ),
                        "candidate_sha256": sha(staged),
                        "min_pair_angstrom": f"{min_all:.6f}",
                        "min_heavy_pair_angstrom":
                            f"{min_heavy:.6f}",
                        "status": "PRELIMINARY_GEOMETRY_PASS",
                    })

                if out.exists():
                    raise FileExistsError(out)

                os.rename(staging, out)

        audit_rows.append({
            "peptide_id": pid,
            "sequence": row["sequence"],
            "charge": charge,
            "multiplicity": mult,
            "natoms": len(elements),
            "frames": frames,
            "best_gnorm": (
                f"{best_gnorm:.9f}"
                if math.isfinite(best_gnorm) else ""
            ),
            "last_rms_displacement_angstrom": (
                f"{np.sqrt(np.mean(np.sum((last[0] - start_coords) ** 2, axis=1))):.6f}"
                if last is not None else ""
            ),
            "candidate_count": len(candidates),
            "trajectory_error": trajectory_error,
            "original_input_sha256": original_sha,
            "trajectory_sha256": (
                sha(trajectory) if trajectory.is_file() else ""
            ),
        })

        status = "READY" if candidates else "REVIEW"

        print(
            f"{pid:21s} {charge:+3d} "
            f"{frames:7d} "
            f"{best_gnorm if math.isfinite(best_gnorm) else float('nan'):12.6f} "
            f"{len(candidates):10d} "
            f"{status:>12s}",
            flush=True,
        )

    for path, records in (
        (OUTPUT, candidate_rows),
        (SUMMARY, audit_rows),
    ):
        fields = (
            list(records[0])
            if records else [
                "peptide_id", "candidate", "status"
            ]
        )

        with path.open(
            "x", newline="", encoding="utf-8"
        ) as f:
            writer = csv.DictWriter(
                f,
                fieldnames=fields,
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(records)

    ready = sum(r["candidate_count"] > 0 for r in audit_rows)

    print("\n===== FINAL SUMMARY =====")
    print("AMD-only peptides:", len(targets))
    print("With usable restart candidates:", ready)
    print("Without usable restart candidates:", 28 - ready)
    print("Extracted candidates:", len(candidate_rows))
    print("Candidate manifest:", OUTPUT)
    print("Candidate manifest SHA256:", sha(OUTPUT))
    print("Audit CSV:", SUMMARY)
    print("Audit SHA256:", sha(SUMMARY))
    print("AMD28 TRAJECTORY EXTRACTION FINISHED")


if __name__ == "__main__":
    main()
