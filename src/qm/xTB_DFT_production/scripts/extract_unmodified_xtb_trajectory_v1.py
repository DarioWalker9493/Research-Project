#!/usr/bin/env python3
"""Extract immutable xTB trajectory restart candidates for 24 peptides."""

from __future__ import annotations

import csv
import hashlib
import math
import re
from pathlib import Path

import numpy as np

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"
ORIGINAL = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"
DEST = ROOT / "data/qm/msa_free/conformer_recovery"

EXCLUDE = {
    "dbaasps_12823",
    "dbaasps_17078",
    "dbaasps_17151",
    "dbaaspr_11074",
}


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_frame(f):
    line = f.readline()

    while line and not line.strip():
        line = f.readline()

    if not line:
        return None

    n = int(line.strip())
    comment = f.readline()

    if n <= 0 or not comment:
        raise ValueError("Invalid XYZ header")

    elements = []
    coords = []

    for _ in range(n):
        fields = f.readline().split()

        if len(fields) < 4:
            raise ValueError("Incomplete XYZ frame")

        xyz = [float(v) for v in fields[1:4]]

        if not all(math.isfinite(v) for v in xyz):
            raise ValueError("Non-finite coordinates")

        elements.append(fields[0].capitalize())
        coords.append(xyz)

    return elements, np.asarray(coords), comment.strip()


def read_xyz(path):
    with path.open(errors="replace") as f:
        frame = read_frame(f)
        if frame is None or f.read().strip():
            raise ValueError(f"Invalid single-frame XYZ: {path}")
        return frame


def closest_distance(coords, indices=None):
    if indices is not None:
        coords = coords[indices]

    delta = coords[:, None, :] - coords[None, :, :]
    distances = np.linalg.norm(delta, axis=2)
    np.fill_diagonal(distances, np.inf)

    return float(distances.min())


def validate_geometry(elements, coords):
    minimum = closest_distance(coords)

    heavy = [
        i for i, element in enumerate(elements)
        if element != "H"
    ]

    if len(heavy) < 2:
        raise ValueError("Insufficient heavy atoms")

    heavy_minimum = closest_distance(coords, heavy)

    if minimum < 0.55 or heavy_minimum < 1.10:
        raise ValueError(
            f"Severe overlap: all={minimum:.3f} Å; "
            f"heavy={heavy_minimum:.3f} Å"
        )

    return minimum, heavy_minimum


def write_xyz(path, elements, coords, comment):
    with path.open("x", encoding="utf-8") as f:
        f.write(f"{len(elements)}\n")
        f.write(f"{comment}\n")

        for element, pos in zip(elements, coords):
            f.write(
                f"{element:<2s} "
                f"{pos[0]:.14f} "
                f"{pos[1]:.14f} "
                f"{pos[2]:.14f}\n"
            )


def main():
    recovered = {
        r["peptide_id"]
        for r in read_csv(
            ART / "exact_terminal_overlap_batch_v1_manifest.csv"
        )
    }

    remaining = read_csv(
        ART / "msa_free_remaining_recovery_v1.csv"
    )

    targets = [
        r for r in remaining
        if r["group"] == "unmodified"
        and r["peptide_id"] not in recovered
        and r["peptide_id"] not in EXCLUDE
    ]

    assert len(targets) == 24
    assert len({r["peptide_id"] for r in targets}) == 24

    prepared = []

    print("===== TRAJECTORY RESTART PREPARATION =====")

    # Validate every peptide before creating any output.
    for row in targets:
        pid = row["peptide_id"]

        folder = ORIGINAL / pid
        original_path = folder / "input.xyz"
        trajectory_path = folder / "xtbopt.log"

        elements, original, _ = read_xyz(original_path)

        last_elements, xtblast, _ = read_xyz(
            folder / "xtblast.xyz"
        )

        if (
            elements != last_elements
            or np.max(
                np.linalg.norm(original - xtblast, axis=1)
            ) > 0.001
        ):
            raise ValueError(
                f"Unexpected xtblast contents: {pid}"
            )

        last = None
        best = None
        best_gnorm = float("inf")
        best_frame = None
        nframes = 0

        with trajectory_path.open(errors="replace") as f:
            while True:
                frame = read_frame(f)

                if frame is None:
                    break

                frame_elements, coords, comment = frame

                if frame_elements != elements:
                    raise ValueError(
                        f"Atom order mismatch: {pid}"
                    )

                nframes += 1
                last = (coords, comment, nframes)

                match = re.search(
                    r"\bgnorm:\s*"
                    r"([+-]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?)",
                    comment,
                    re.I,
                )

                if match:
                    gnorm = float(match.group(1))

                    if math.isfinite(gnorm) and gnorm < best_gnorm:
                        best_gnorm = gnorm
                        best = (coords, comment, nframes)
                        best_frame = nframes

        if nframes <= 1 or best is None:
            raise ValueError(
                f"No useful trajectory: {pid}"
            )

        for name, frame in (
            ("last", last),
            ("best_gnorm", best),
        ):
            validate_geometry(elements, frame[0])

        out = DEST / pid / "xtb_trajectory_v1"

        if out.exists():
            raise FileExistsError(
                f"Refusing to overwrite: {out}"
            )

        prepared.append({
            "peptide_id": pid,
            "charge": int(row["charge"]),
            "multiplicity": int(row["multiplicity"]),
            "elements": elements,
            "original_path": original_path,
            "trajectory_path": trajectory_path,
            "nframes": nframes,
            "best_frame": best_frame,
            "best_gnorm": best_gnorm,
            "last": last,
            "best_gnorm_data": best,
            "out": out,
        })

        print(
            f"PASS {pid:22s} "
            f"frames={nframes:4d} "
            f"best_frame={best_frame:4d} "
            f"best_gnorm={best_gnorm:.6f}"
        )

    assert len(prepared) == 24

    # All checks passed: write exclusively to new directories.
    records = []

    for item in prepared:
        out = item["out"]
        out.mkdir(parents=True, exist_ok=False)

        for name, key in (
            ("last", "last"),
            ("best_gnorm", "best_gnorm_data"),
        ):
            coords, comment, frame_number = item[key]

            path = out / f"{name}.xyz"

            write_xyz(
                path,
                item["elements"],
                coords,
                comment,
            )

            minimum, heavy_min = validate_geometry(
                item["elements"],
                coords,
            )

            records.append({
                "peptide_id": item["peptide_id"],
                "candidate": name,
                "frame_number": frame_number,
                "total_frames": item["nframes"],
                "charge": item["charge"],
                "multiplicity": item["multiplicity"],
                "natoms": len(item["elements"]),
                "source_xyz": str(item["original_path"]),
                "source_sha256": sha(item["original_path"]),
                "trajectory": str(item["trajectory_path"]),
                "trajectory_sha256": sha(
                    item["trajectory_path"]
                ),
                "candidate_xyz": str(path),
                "candidate_sha256": sha(path),
                "min_pair_angstrom": f"{minimum:.6f}",
                "min_heavy_pair_angstrom": f"{heavy_min:.6f}",
                "status": "PRELIMINARY_GEOMETRY_PASS",
            })

    manifest = (
        ART / "unmodified_xtb_trajectory_candidates_v1.csv"
    )

    with manifest.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(records[0]),
        )
        writer.writeheader()
        writer.writerows(records)

    assert len(records) == 48

    print("\n===== FINAL SUMMARY =====")
    print("Peptides:", len(prepared))
    print("Restart candidates:", len(records))
    print("Excluded problem cases:", 3)
    print("Output manifest:", manifest)
    print("Manifest SHA256:", sha(manifest))
    print("EXTRACTION PASS")


if __name__ == "__main__":
    main()
