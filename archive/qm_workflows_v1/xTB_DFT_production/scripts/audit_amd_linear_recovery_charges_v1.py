#!/usr/bin/env python3
"""Read-only charge/provenance audit for 48 AMD-only overlap-recovery peptides.

Run at the root of Research-Project with its Python interpreter.
Requires only Python standard library.
Does not change inputs or outputs.
"""

from __future__ import annotations

import csv
import hashlib
import re
import sys

from collections import Counter
from pathlib import Path


ROOT = Path.cwd()

COHORT = (
    ROOT
    / "artifacts/qm_xtb_recovery_20261009"
    / "amd_linear_overlap_batch_v1_manifest.csv"
)

META = (
    ROOT
    / "src/qm/xTB_DFT_production/manifests"
    / "terminal_amd_only_manifest.csv"
)

XTB = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"

RECOVERY = ROOT / "data/qm/msa_free/conformer_recovery"

PILOT = "dbaasps_11379"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def read_int(value: str, label: str) -> int:
    n = float(value.strip())

    if not n.is_integer():
        raise ValueError(
            f"{label} not integral: {value!r}"
        )

    return int(n)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:

    cohort = read_csv(COHORT)

    ids = [PILOT] + [
        row["peptide_id"].strip()
        for row in cohort
    ]

    if len(cohort) != 47 or len(ids) != len(set(ids)):
        raise RuntimeError(
            "Expected exactly 47 unique cohort IDs "
            "excluding the pilot"
        )

    meta_rows = read_csv(META)

    lookup = {}

    for row in meta_rows:

        pid = row.get("peptide_id", "").strip()

        if pid in ids:

            if pid in lookup:
                raise RuntimeError(
                    f"Duplicate metadata for {pid}"
                )

            lookup[pid] = row

    errors = []
    warnings = []

    charge_count = Counter()
    n_terms = Counter()
    c_terms = Counter()

    confirmed = 0

    print(
        "===== AMD-ONLY CHARGE AUDIT: "
        "48 PEPTIDES ====="
    )

    for pid in ids:

        try:

            if pid not in lookup:
                raise ValueError(
                    "Missing terminal_amd_only_manifest row"
                )

            row = lookup[pid]

            sequence = row["sequence"].strip().upper()

            charge = read_int(
                row["charge"],
                "manifest charge",
            )

            mult = read_int(
                row["multiplicity"],
                "manifest multiplicity",
            )

            if mult < 1:
                raise ValueError(
                    f"Invalid multiplicity: {mult}"
                )

            n_term = row.get(
                "n_terminus", ""
            ).strip()

            c_term = row.get(
                "c_terminus", ""
            ).strip()

            n_terms[n_term] += 1
            c_terms[c_term] += 1

            # -----------------------------------------
            # Verify original xTB invocation
            # -----------------------------------------

            orig_dir = XTB / pid

            orig_xyz = orig_dir / "input.xyz"
            log = orig_dir / "xtb_opt.out"

            if (
                not orig_xyz.is_file()
                or not log.is_file()
            ):
                raise ValueError(
                    "Original input.xyz or xtb_opt.out missing"
                )

            calls = [
                line
                for line in log.read_text(
                    errors="replace"
                ).splitlines()
                if "program call" in line
                and "--chrg" in line
            ]

            if not calls:
                raise ValueError(
                    "No xTB invocation with --chrg "
                    "in original log"
                )

            call_charges = set()
            call_uhfs = set()

            for line in calls:

                mc = re.search(
                    r"--chrg\s+([+-]?\d+)(?:\s|$)",
                    line,
                )

                mu = re.search(
                    r"--uhf\s+(\d+)(?:\s|$)",
                    line,
                )

                if not mc or not mu:
                    raise ValueError(
                        "xTB invocation missing parseable "
                        "--chrg / --uhf"
                    )

                call_charges.add(
                    int(mc.group(1))
                )

                call_uhfs.add(
                    int(mu.group(1))
                )

            if (
                call_charges != {charge}
                or call_uhfs != {mult - 1}
            ):
                raise ValueError(
                    f"Manifest charge/multiplicity="
                    f"{charge}/{mult} vs "
                    f"xTB --chrg/--uhf="
                    f"{sorted(call_charges)}/"
                    f"{sorted(call_uhfs)}"
                )

            # -----------------------------------------
            # Verify recovered amidated candidates
            # -----------------------------------------

            am = (
                RECOVERY
                / pid
                / "amidated_v1"
                / "manifest.csv"
            )

            am_rows = read_csv(am)

            expected_candidates = {
                f"candidate_{i:02d}"
                for i in range(1, 6)
            }

            if (
                len(am_rows) != 5
                or {
                    r["candidate"]
                    for r in am_rows
                } != expected_candidates
            ):
                raise ValueError(
                    "Amidated manifest lacks exactly "
                    "five distinct candidates"
                )

            original_digest = sha256(orig_xyz)

            for r in am_rows:

                if (
                    r["peptide_id"] != pid
                    or r["sequence"].upper() != sequence
                ):
                    raise ValueError(
                        "Amidated provenance mismatch: "
                        f"{r['candidate']}"
                    )

                if (
                    r["accepted"].strip().lower()
                    != "true"
                ):
                    raise ValueError(
                        "Unaccepted amidated candidate: "
                        f"{r['candidate']}"
                    )

                if (
                    r["original_xtb_input_sha256"]
                    != original_digest
                ):
                    raise ValueError(
                        "Original input SHA mismatch: "
                        f"{r['candidate']}"
                    )

                xyz = (
                    am.parent
                    / r["candidate"]
                    / "input.xyz"
                )

                if (
                    not xyz.is_file()
                    or sha256(xyz)
                    != r["amidated_input_sha256"]
                ):
                    raise ValueError(
                        "Amidated XYZ SHA mismatch: "
                        f"{r['candidate']}"
                    )

            # -----------------------------------------
            # Independent sequence-based charge check
            # -----------------------------------------
            #
            # Assumptions:
            # Free protonated N-terminus: +1
            # Lysine: +1
            # Arginine: +1
            # Aspartate: -1
            # Glutamate: -1
            # Histidine: neutral
            # C-terminal amide: neutral
            #
            # This is a first-pass check, not proof
            # of the exact protonation microstate.
            # -----------------------------------------

            estimate = (
                1
                + sequence.count("K")
                + sequence.count("R")
                - sequence.count("D")
                - sequence.count("E")
            )

            flag = "OK"

            if charge != estimate:

                flag = "REVIEW_SEQUENCE_PROTONATION"

                warnings.append(
                    (
                        pid,
                        f"manifest={charge}, "
                        f"standard sequence estimate={estimate}, "
                        f"H={sequence.count('H')}, "
                        f"N-term={n_term!r}, "
                        f"C-term={c_term!r}",
                    )
                )

            print(
                f"{pid:19s} "
                f"charge={charge:+3d} "
                f"mult={mult} "
                f"sequence_est={estimate:+3d} "
                f"{flag}"
            )

            charge_count[charge] += 1
            confirmed += 1

        except Exception as exc:

            errors.append(
                (pid, str(exc))
            )

            print(
                f"{pid:19s} ERROR: {exc}"
            )

    # -----------------------------------------
    # Final summary
    # -----------------------------------------

    print("\n===== SUMMARY =====")

    print(
        f"Cohort size: {len(ids)}"
    )

    print(
        "Manifest/xTB/provenance confirmed: "
        f"{confirmed}/{len(ids)}"
    )

    print(
        "Charge distribution:",
        dict(sorted(charge_count.items())),
    )

    print(
        "N-terminal annotations:",
        dict(n_terms),
    )

    print(
        "C-terminal annotations:",
        dict(c_terms),
    )

    print(
        f"Sequence/protonation warnings: "
        f"{len(warnings)}"
    )

    for pid, msg in warnings:
        print("WARNING:", pid, msg)

    print(
        f"Hard errors: {len(errors)}"
    )

    for pid, msg in errors:
        print("ERROR:", pid, msg)

    if errors:

        print(
            "CHARGE AUDIT FAILED: "
            "do not submit xTB"
        )

        return 1

    if warnings:

        print(
            "CHARGE AUDIT REQUIRES CHEMICAL REVIEW "
            "before xTB"
        )

        return 2

    print(
        "CHARGE AUDIT PASS "
        "(manifest/log consistency and "
        "standard sequence estimate)"
    )

    return 0


if __name__ == "__main__":
    sys.exit(main())
