#!/usr/bin/env python3
"""Build the remaining MSA-free QM recovery inventory.

Uses existing production manifests and validated success markers.
Does not launch calculations or modify existing QM results.

The historical and current cohort sizes are checked strictly.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path


ROOT = Path("/data/users/dwalker/Research-Project")

MANIFEST_DIR = ROOT / "src/qm/xTB_DFT_production/manifests"

ARTIFACTS = ROOT / "artifacts/qm_xtb_recovery_20261009"

XTB_ROOT = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"

ORCA_ROOT = ROOT / "data/qm/msa_free/xtb_orca_native"

RECOVERY_ROOT = ROOT / "data/qm/msa_free/xtb_recovery"

OUTPUT = ARTIFACTS / "msa_free_remaining_recovery_v1.csv"

SUMMARY = ARTIFACTS / "msa_free_remaining_recovery_v1_summary.json"

PILOT = "dbaasps_11379"

# Expected counts from the previous recovery inventory.
EXPECTED_GROUP_SIZES = {
    "unmodified": 3692,
    "amd_only": 4509,
    "act_amd": 208,
    "n_acyl": 157,
    "exotic": 57,
}

EXPECTED_OLD_MISSING = {
    "unmodified": 42,
    "amd_only": 76,
    "act_amd": 6,
    "n_acyl": 8,
    "exotic": 57,
}

EXPECTED_NEW_MISSING = {
    "unmodified": 42,
    "amd_only": 28,
    "act_amd": 6,
    "n_acyl": 8,
    "exotic": 57,
}

GROUP_MANIFESTS = {
    "unmodified": "msa_free_exact_manifest.csv",
    "amd_only": "terminal_amd_only_manifest.csv",
    "act_amd": "terminal_act_amd_manifest.csv",
    "n_acyl": "terminal_n_acyl_manifest.csv",
    "exotic": "terminal_remaining_exotic_manifest.csv",
}

# Only explicit positive completion markers are counted.
# NOT_CONVERGED, FAILED and trajectories alone are NOT successes.
XTB_SUCCESS_MARKERS = (
    "XTB_OPT_CONVERGED",
    "XTB_CONVERGED",
    "XTB_COMPLETE",
    "_XTB_COMPLETE",
    "_XTB_OPT_COMPLETE",
    "OPT_CONVERGED",
    "CONVERGED",
    "OPTIMIZATION_CONVERGED",
)

PEPTIDE_PATTERN = re.compile(r"^dbaasp[a-z]?_\d+$")


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def classify_initial_failure(pid):
    folder = XTB_ROOT / pid

    if not folder.is_dir():
        return "NO_XTB_DIRECTORY"

    log = folder / "xtb_opt.out"

    if not log.is_file():
        return "NO_XTB_LOG"

    text = log.read_text(errors="replace").lower()

    if "geometry optimization did not converge" in text:
        return "GEOMETRY_NOT_CONVERGED"

    if "scc is not converged" in text or "scc did not converge" in text:
        return "SCC_NOT_CONVERGED"

    if "abnormal termination of xtb" in text:
        return "ABNORMAL_TERMINATION"

    if (folder / "NOT_CONVERGED").exists():
        return "NOT_CONVERGED_MARKER"

    return "NO_CONFIRMED_SUCCESS"


def get_metadata():
    metadata = {}
    sizes = Counter()

    for group, filename in GROUP_MANIFESTS.items():
        path = MANIFEST_DIR / filename

        rows = read_csv(path)
        sizes[group] = len(rows)

        for row in rows:
            pid = row["peptide_id"].strip()

            if not PEPTIDE_PATTERN.fullmatch(pid):
                raise ValueError(f"Invalid peptide ID: {pid}")

            if pid in metadata:
                raise ValueError(
                    f"Peptide appears in multiple chemistry groups: {pid}"
                )

            metadata[pid] = {
                **row,
                "_group": group,
                "_source_manifest": filename,
            }

    if dict(sizes) != EXPECTED_GROUP_SIZES:
        raise RuntimeError(
            f"Production cohort size mismatch: {dict(sizes)}"
        )

    if len(metadata) != 8623:
        raise RuntimeError(
            f"Expected 8623 unique MSA-free peptides, got {len(metadata)}"
        )

    return metadata


def original_xtb_successes(metadata):
    successes = set()
    marker_counts = Counter()

    for pid in metadata:
        folder = XTB_ROOT / pid

        found = [
            name for name in XTB_SUCCESS_MARKERS
            if (folder / name).is_file()
        ]

        if found:
            if (folder / "NOT_CONVERGED").exists():
                raise RuntimeError(
                    f"Conflicting xTB success/failure markers: {pid}"
                )

            successes.add(pid)
            marker_counts.update(found)

    print("Original xTB successes:", len(successes))
    print("Original marker distribution:", dict(marker_counts))

    if len(successes) != 7572:
        print("\nOriginal xTB marker discovery requires review.")

        # Print a small diagnostic sample without scanning all logs.
        examples = 0

        for pid in metadata:
            folder = XTB_ROOT / pid

            if not folder.is_dir():
                continue

            if (
                (folder / "xtbopt.xyz").exists()
                and pid not in successes
            ):
                print(
                    "Unrecognized success candidate:",
                    pid,
                    sorted(p.name for p in folder.iterdir()
                           if p.is_file())[:15],
                )
                examples += 1

            if examples >= 5:
                break

        raise RuntimeError(
            "Original xTB marker count differs from prior audit. "
            "Do not construct the remaining inventory yet."
        )

    return successes


def orca_successes(metadata):
    successes = set()
    sources = {}
    unmatched = []

    if not ORCA_ROOT.is_dir():
        raise RuntimeError(f"ORCA root not found: {ORCA_ROOT}")

    for marker in ORCA_ROOT.rglob("_ORCA_XTB_COMPLETE"):
        if not marker.is_file():
            continue

        matching = [
            part for part in marker.parts
            if part in metadata
        ]

        if len(set(matching)) != 1:
            unmatched.append(str(marker))
            continue

        pid = matching[0]
        folder = marker.parent

        # ORCA recovery output can contain the optimized
        # trajectory even when orca.xyz is absent.
        if not (
            (folder / "orca_trj.xyz").is_file()
            or (folder / "orca.xyz").is_file()
        ):
            raise RuntimeError(
                f"ORCA completion marker without geometry: {marker}"
            )

        successes.add(pid)
        sources.setdefault(pid, []).append(str(folder))


    # Register two external conformer ORCA successes.
    # These lie under conformer_recovery, not xtb_orca_native.
    external = [
        (
            "dbaasps_7635",
            "orca_7635_candidate02_from_xtb_manifest.csv",
            "candidate_02",
        ),
        (
            "dbaasps_21078",
            "orca_21078_candidate04_from_xtb_manifest.csv",
            "candidate_04",
        ),
    ]

    for pid, filename, candidate in external:
        records = read_csv(ARTIFACTS / filename)

        if len(records) != 1:
            raise RuntimeError(
                f"Expected one external recovery record: {filename}"
            )

        row = records[0]

        if (
            row["peptide_id"] != pid
            or row["source_task_id"] != candidate
            or pid not in metadata
            or metadata[pid]["_group"] != "amd_only"
            or int(row["charge"]) != int(metadata[pid]["charge"])
        ):
            raise RuntimeError(
                f"External recovery metadata mismatch: {pid}"
            )

        expected_dir = (
            ROOT
            / "data/qm/msa_free/conformer_recovery"
            / pid
            / "orca_native_gfn2_alpb_v1"
            / candidate
        )

        output_dir = Path(row["output_dir"])

        if output_dir.resolve() != expected_dir.resolve():
            raise RuntimeError(
                f"External recovery directory mismatch: {pid}"
            )

        restart_xyz = Path(row["restart_xyz"])

        if (
            not restart_xyz.is_file()
            or sha256(restart_xyz) != row["restart_sha256"]
        ):
            raise RuntimeError(
                f"External recovery source checksum mismatch: {pid}"
            )

        if int(restart_xyz.open().readline().strip()) != int(row["natoms"]):
            raise RuntimeError(
                f"External recovery atom count mismatch: {pid}"
            )

        marker = output_dir / "_ORCA_XTB_COMPLETE"

        if (
            not marker.is_file()
            or not any(
                (output_dir / name).is_file()
                and (output_dir / name).stat().st_size > 0
                for name in ("orca_trj.xyz", "orca.xyz")
            )
        ):
            raise RuntimeError(
                f"External ORCA success marker/geometry missing: {pid}"
            )

        if pid in successes:
            raise RuntimeError(
                f"Duplicate ORCA success coverage: {pid}"
            )

        successes.add(pid)
        sources.setdefault(pid, []).append(str(output_dir))

        print(f"External ORCA recovery confirmed: {pid} / {candidate}")

    print("ORCA-covered unique peptides:", len(successes))
    print("Unmatched ORCA success markers:", len(unmatched))

    if unmatched:
        for item in unmatched[:10]:
            print("UNMATCHED:", item)
        raise RuntimeError(
            "ORCA completion markers could not be matched to peptides"
        )

    if len(successes) != 862:
        raise RuntimeError(
            "ORCA success coverage differs from prior audit "
            f"(expected 862, got {len(successes)}). "
            "Check other recovery directories before proceeding."
        )

    return successes, sources


def selected_amd_successes(metadata):
    cohort = read_csv(
        ARTIFACTS / "amd_linear_overlap_batch_v1_manifest.csv"
    )

    if len(cohort) != 47:
        raise RuntimeError("AMD recovery cohort must contain 47 rows")

    ids = [PILOT] + [row["peptide_id"] for row in cohort]

    if len(ids) != 48 or len(set(ids)) != 48:
        raise RuntimeError("Invalid AMD recovery peptide set")

    successes = set()

    for pid in ids:
        if metadata[pid]["_group"] != "amd_only":
            raise RuntimeError(f"Unexpected chemistry for {pid}")

        folder = (
            RECOVERY_ROOT
            / "amd_linear_selected_v1"
            / pid
        )

        if pid == PILOT:
            report = json.loads(
                (folder / "posthoc_selection_v1.json").read_text()
            )

            candidate = report["selected_candidate"]

            matches = [
                x for x in report["results"]
                if x["candidate"] == candidate
                and x["status"] == "PASS"
            ]

            if len(matches) != 1:
                raise RuntimeError("Pilot posthoc QC not verified")

            expected_sha = matches[0]["xtbopt_sha256"]

        else:
            report = json.loads(
                (folder / "selection.json").read_text()
            )

            candidate = report["selected_candidate"]

            attempts = [
                x for x in report["attempts"]
                if x["candidate"] == candidate
                and x["status"] == "PASS"
            ]

            if (
                len(attempts) != 1
                or not (folder / "SELECTED_XTB_COMPLETE").exists()
                or not (
                    folder / candidate
                    / "XTB_CONVERGED_GEOMETRY_QC_PASS"
                ).exists()
            ):
                raise RuntimeError(
                    f"Selected xTB result not verified: {pid}"
                )

            expected_sha = attempts[0]["xtbopt_sha256"]

        if candidate not in {
            f"candidate_{i:02d}"
            for i in range(1, 6)
        }:
            raise RuntimeError(f"Invalid selected candidate: {pid}")

        xyz = folder / candidate / "xtbopt.xyz"

        if not xyz.is_file() or sha256(xyz) != expected_sha:
            raise RuntimeError(
                f"Optimized xTB geometry SHA mismatch: {pid}"
            )

        successes.add(pid)

    print("Validated new AMD successes:", len(successes))
    return successes


def group_counts(ids, metadata):
    return dict(
        Counter(metadata[pid]["_group"] for pid in ids)
    )


def main():
    if OUTPUT.exists() or SUMMARY.exists():
        raise FileExistsError(
            "Recovery inventory already exists; refusing to overwrite"
        )

    metadata = get_metadata()

    original = original_xtb_successes(metadata)
    orca, orca_sources = orca_successes(metadata)
    amd = selected_amd_successes(metadata)

    all_ids = set(metadata)

    duplicate_original_orca = original & orca

    if duplicate_original_orca:
        raise RuntimeError(
            f"{len(duplicate_original_orca)} original/ORCA overlaps "
            "require reconciliation"
        )

    historical_success = original | orca
    historical_missing = all_ids - historical_success

    if amd & historical_success:
        raise RuntimeError(
            "New AMD recoveries overlap previously successful peptides"
        )

    current_success = historical_success | amd
    remaining = all_ids - current_success

    old_counts = group_counts(historical_missing, metadata)
    new_counts = group_counts(remaining, metadata)

    print("\n===== COVERAGE AUDIT =====")
    print("Total MSA-free peptides:", len(all_ids))
    print("Original xTB successes:", len(original))
    print("Prior ORCA successes:", len(orca))
    print("New AMD successes:", len(amd))
    print("Historically missing:", len(historical_missing))
    print("Currently missing:", len(remaining))
    print("Historical groups:", old_counts)
    print("Remaining groups:", new_counts)

    if (
        len(historical_missing) != 189
        or len(remaining) != 141
        or old_counts != EXPECTED_OLD_MISSING
        or new_counts != EXPECTED_NEW_MISSING
    ):
        raise RuntimeError(
            "Recovery counts differ from historical analysis. "
            "Nothing written; inspect marker coverage."
        )

    output_rows = []

    for pid in sorted(remaining):
        m = metadata[pid]
        group = m["_group"]

        source_xyz = XTB_ROOT / pid / "input.xyz"

        if group == "unmodified":
            plan = "review_terminal_overlap_or_other_failure"
        elif group == "amd_only":
            plan = "review_remaining_amd_failure"
        elif group == "act_amd":
            plan = "act_amd_specific_reconstruction"
        elif group == "n_acyl":
            plan = "n_acyl_specific_reconstruction"
        else:
            plan = "manual_exotic_chemistry_review"

        output_rows.append({
            "peptide_id": pid,
            "group": group,
            "sequence": m.get("sequence", ""),
            "length": m.get("length", ""),
            "charge": m.get("charge", ""),
            "multiplicity": m.get("multiplicity", ""),
            "chemistry_status": m.get("chemistry_status", ""),
            "qm_eligible": m.get("qm_eligible", ""),
            "af3_model_cif": m.get("af3_model_cif", ""),
            "source_manifest": m["_source_manifest"],
            "original_xtb_failure": classify_initial_failure(pid),
            "original_xtb_input_xyz":
                str(source_xyz) if source_xyz.is_file() else "",
            "original_xtb_input_sha256":
                sha256(source_xyz) if source_xyz.is_file() else "",
            "geometry_issue": "not_yet_persistently_classified",
            "planned_recovery": plan,
            "recovery_status": "OPEN",
        })

    fields = list(output_rows[0])

    ARTIFACTS.mkdir(parents=True, exist_ok=True)

    # Immutable outputs.
    with OUTPUT.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(output_rows)

    summary = {
        "total_msa_free": len(all_ids),
        "original_xtb_success": len(original),
        "prior_orca_success": len(orca),
        "new_amd_success": len(amd),
        "historical_missing": len(historical_missing),
        "current_missing": len(remaining),
        "historical_group_counts": old_counts,
        "remaining_group_counts": new_counts,
        "pending_orca_11074_job": "20393941",
        "pending_job_counted_as_success": False,
        "manifest_sha256": sha256(OUTPUT),
        "note": (
            "Coverage is based on validated success markers. "
            "Geometry subtypes remain to be annotated; "
            "no new geometric analysis was performed."
        ),
    }

    with SUMMARY.open("x", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
        f.write("\n")

    print("\nRECOVERY INVENTORY PASS")
    print("Manifest:", OUTPUT)
    print("Summary:", SUMMARY)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"\nRECOVERY INVENTORY NOT WRITTEN: {exc}", file=sys.stderr)
        sys.exit(1)
