#!/usr/bin/env python3
"""Global AMP xTB production audit.

Reconciles historical production accounting, documented recovery
results and the original AF3 SCREEN_PASS cohort.

No QM source files are modified.
No final chemistry release or conformer selection is performed.
"""

import csv
import json
import hashlib
import argparse

from pathlib import Path
from collections import Counter, defaultdict
from datetime import datetime, timezone

import build_remaining_recovery_manifest_v1 as old
import run_full_msa_xtb_gfn2_v1 as full


# ============================================================
# Paths
# ============================================================

ROOT = Path(__file__).resolve().parents[4]

QM = ROOT / "data/qm"

ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

AF3 = ROOT / "artifacts/alphafold3/af3_final_qc_manifest.csv"

RECOVERY = QM / "msa_free/xtb_recovery"

DEFAULT_OUT = ROOT / "artifacts/qm_global/global_audit_v1"

HISTORICAL = ART / "msa_free_remaining_recovery_v1.csv"

HISTORICAL_SUMMARY = (
    ART / "msa_free_remaining_recovery_v1_summary.json"
)


# ============================================================
# Full-MSA production versions
# ============================================================

XTB_SUCCESS = "XTB_CONVERGED_CHEMISTRY_QC_PENDING"

ORCA_SUCCESS = "ORCA_CONVERGED_CHEMISTRY_QC_PENDING"

LOOSE_SUCCESS = "ORCA_LOOSEOPT_CONVERGED_CHEMISTRY_QC_PENDING"

FULL_VERSIONS = [
    ("xtb/gfn2_alpb_water_candidates_v1", XTB_SUCCESS),
    ("orca_native/gfn2_alpb_water_candidates_v1", ORCA_SUCCESS),
    ("orca_native/gfn2_alpb_water_recovery_v1", ORCA_SUCCESS),
    ("orca_native/gfn2_alpb_water_recovery_v2", ORCA_SUCCESS),
    ("orca_native/gfn2_alpb_water_scf_recovery_v3", ORCA_SUCCESS),
    ("orca_native/gfn2_alpb_water_geometry_recovery_v4", ORCA_SUCCESS),
    ("xtb/gfn2_alpb_water_scf_recovery_v5", XTB_SUCCESS),
    ("orca_native/gfn2_alpb_water_recovery_v6_1", ORCA_SUCCESS),
    ("orca_native/gfn2_alpb_water_recovery_v6_2", ORCA_SUCCESS),
    ("xtb/gfn0_gfn2_recovery_v6_3", XTB_SUCCESS),
    ("xtb/gfnff_gfn2_recovery_v6_4", XTB_SUCCESS),
    ("orca_native/gfnff_native_gfn2_recovery_v7_1", ORCA_SUCCESS),
    ("orca_native/gfnff_fire_orca_looseopt_v7_1_1", LOOSE_SUCCESS),
    ("orca_native/gfn2_looseopt_recovery_v7_2", LOOSE_SUCCESS),
]


# ============================================================
# Audit containers
# ============================================================

success = defaultdict(set)
evidence = []
issues = []


# ============================================================
# Helpers
# ============================================================

def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def read_json(path):
    return json.loads(path.read_text())


def sha(path):
    h = hashlib.sha256()

    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)

    return h.hexdigest()


def relative(path):

    if not path:
        return ""

    path = Path(path)

    if not path.is_absolute():
        path = ROOT / path

    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def write_csv(path, rows, fields):

    with path.open("x", newline="", encoding="utf-8") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            extrasaction="ignore",
        )

        writer.writeheader()
        writer.writerows(rows)


def issue(pid, source, reason, detail=""):

    issues.append({
        "peptide_id": pid.upper(),
        "source": source,
        "reason": reason,
        "detail": str(detail),
    })


def add_evidence(
    pid,
    source,
    status,
    reference="",
    geometry="",
    expected_sha="",
    hash_status="NOT_CHECKED",
    case="",
    counted=True,
    geometry_role="",
):

    pid = pid.lower()

    if counted:
        success[pid].add(source)

    evidence.append({
        "peptide_id": pid.upper(),
        "case_id": case,
        "source": source,
        "recorded_status": status,
        "reference": relative(reference),
        "geometry_path": relative(geometry),
        "geometry_role": geometry_role,
        "recorded_sha256": expected_sha or "",
        "hash_status": hash_status,
        "counted_as_production_success": counted,
        "final_chemistry_release": "NOT_ASSIGNED",
    })


def accept_recovery(
    pid, source, status, xyz, expected, reference, msa_ids
):

    pid = pid.lower()
    xyz = ROOT / xyz

    if pid not in msa_ids:

        issue(pid, source, "UNKNOWN_MSA_FREE_ID")
        return

    if (
        not expected
        or not xyz.is_file()
        or sha(xyz) != expected
    ):

        issue(
            pid, source, "GEOMETRY_HASH_REVIEW",
            relative(xyz),
        )

        return

    add_evidence(
        pid,
        source,
        status,
        reference=reference,
        geometry=xyz,
        expected_sha=expected,
        hash_status="MATCH",
        geometry_role="DOCUMENTED_RECOVERY_OUTPUT",
    )


# ============================================================
# 1. Historical MSA-free production
# ============================================================

def historical_baseline():

    metadata = old.get_metadata()

    msa_ids = {pid.lower() for pid in metadata}

    summary = read_json(HISTORICAL_SUMMARY)

    if sha(HISTORICAL) != summary["manifest_sha256"]:
        raise RuntimeError("Historical manifest checksum mismatch")

    missing = {
        row["peptide_id"].lower()
        for row in read_csv(HISTORICAL)
    }

    baseline = msa_ids - missing

    assert len(msa_ids) == 8623
    assert len(missing) == 141
    assert missing <= msa_ids
    assert len(baseline) == 8482

    for pid in baseline:

        add_evidence(
            pid,
            "HISTORICAL_MSA_FREE_SUCCESS",
            "FROZEN_HISTORICAL_PRODUCTION_SUCCESS",
            reference=HISTORICAL_SUMMARY,
        )

    print("\n===== HISTORICAL MSA-FREE BASELINE =====")
    print("TOTAL:", len(msa_ids))
    print("DOCUMENTED_SUCCESS:", len(baseline))
    print("HISTORICAL_MISSING:", len(missing))

    return metadata, msa_ids, baseline


# ============================================================
# 2. Locate historical output evidence
# ============================================================

def locate_historical_outputs(baseline):

    located = set()

    # Original standalone xTB production.

    for pid in sorted(baseline):

        folder = old.XTB_ROOT / pid

        markers = [
            folder / name
            for name in old.XTB_SUCCESS_MARKERS
            if (folder / name).is_file()
        ]

        if not markers:
            continue

        xyz = folder / "xtbopt.xyz"

        if (folder / "NOT_CONVERGED").exists():

            issue(
                pid, "ORIGINAL_XTB",
                "CONFLICTING_COMPLETION_MARKERS",
                relative(folder),
            )

        if not xyz.is_file() or xyz.stat().st_size == 0:

            issue(
                pid, "ORIGINAL_XTB",
                "HISTORICAL_OUTPUT_MISSING",
                relative(folder),
            )

            continue

        add_evidence(
            pid,
            "ORIGINAL_XTB",
            "HISTORICAL_COMPLETION_MARKER",
            reference=markers[0],
            geometry=xyz,
            geometry_role="HISTORICAL_OPTIMIZED_OUTPUT",
        )

        located.add(pid)

    # Historical ORCA production and retry completion markers.

    orca_markers = list(
        old.ORCA_ROOT.rglob("_ORCA_XTB_COMPLETE")
    )

    # Two documented external conformer recoveries.

    for pid, candidate in (
        ("dbaasps_7635", "candidate_02"),
        ("dbaasps_21078", "candidate_04"),
    ):

        marker = (
            QM / "msa_free/conformer_recovery"
            / pid / "orca_native_gfn2_alpb_v1"
            / candidate / "_ORCA_XTB_COMPLETE"
        )

        if marker.is_file():
            orca_markers.append(marker)

    for marker in sorted(set(orca_markers)):

        ids = {
            part.lower()
            for part in marker.parts
            if part.lower() in baseline
        }

        if len(ids) != 1:
            continue

        pid = next(iter(ids))

        xyz = marker.parent / "orca.xyz"

        if xyz.is_file() and xyz.stat().st_size > 0:

            role = "HISTORICAL_OPTIMIZED_OUTPUT"

        else:

            xyz = marker.parent / "orca_trj.xyz"

            role = "TRAJECTORY_REQUIRES_FRAME_VALIDATION"

        if not xyz.is_file() or xyz.stat().st_size == 0:

            issue(
                pid, "HISTORICAL_ORCA",
                "HISTORICAL_OUTPUT_MISSING",
                relative(marker),
            )

            continue

        add_evidence(
            pid,
            "HISTORICAL_ORCA",
            "HISTORICAL_COMPLETION_MARKER",
            reference=marker,
            geometry=xyz,
            geometry_role=role,
        )

        located.add(pid)

    # Historical selected AMD recoveries.

    amd_manifest = (
        ART / "amd_linear_overlap_batch_v1_manifest.csv"
    )

    amd_ids = {old.PILOT}

    if amd_manifest.is_file():

        amd_ids.update(
            row["peptide_id"].lower()
            for row in read_csv(amd_manifest)
        )

    else:

        issue(
            "", "HISTORICAL_AMD",
            "MANIFEST_MISSING", relative(amd_manifest),
        )

    for pid in sorted(amd_ids & baseline):

        folder = RECOVERY / "amd_linear_selected_v1" / pid

        if pid == old.PILOT:

            reference = folder / "posthoc_selection_v1.json"
            key = "results"

        else:

            reference = folder / "selection.json"
            key = "attempts"

        if not reference.is_file():

            issue(
                pid, "HISTORICAL_AMD",
                "SELECTION_MISSING", relative(reference),
            )

            continue

        report = read_json(reference)

        chosen = report.get("selected_candidate")

        matches = [
            row for row in report.get(key, [])
            if row.get("candidate") == chosen
            and row.get("status") == "PASS"
        ]

        if len(matches) != 1 or not chosen:

            issue(pid, "HISTORICAL_AMD", "SELECTION_REVIEW")
            continue

        xyz = folder / chosen / "xtbopt.xyz"

        expected = matches[0].get("xtbopt_sha256")

        if (
            not expected
            or not xyz.is_file()
            or sha(xyz) != expected
        ):

            issue(
                pid, "HISTORICAL_AMD",
                "GEOMETRY_HASH_REVIEW", relative(xyz),
            )

            continue

        add_evidence(
            pid,
            "HISTORICAL_AMD",
            "SELECTED_CANDIDATE_PASS",
            reference=reference,
            geometry=xyz,
            expected_sha=expected,
            hash_status="MATCH",
            geometry_role="DOCUMENTED_RECOVERY_OUTPUT",
        )

        located.add(pid)

    for pid in sorted(baseline - located):

        issue(
            pid,
            "HISTORICAL_MSA_FREE_SUCCESS",
            "HISTORICAL_OUTPUT_LOCATION_PENDING",
        )

    print("\n===== HISTORICAL OUTPUT LOCATIONS =====")
    print("BASELINE:", len(baseline))
    print("OUTPUT_LOCATED:", len(located))
    print("LOCATION_PENDING:", len(baseline - located))

    return located


# ============================================================
# 3. Subsequent MSA-free recoveries
# ============================================================

def later_msa_recoveries(msa_ids):

    # Exact-linear selected candidates.

    manifest = ART / "exact_terminal_overlap_batch_v1_manifest.csv"

    for row in read_csv(manifest):

        pid = row["peptide_id"].lower()

        folder = RECOVERY / "exact_linear_selected_v1" / pid

        reference = folder / "selection.json"

        if not reference.is_file():

            issue(pid, "EXACT_LINEAR", "NO_SELECTION")
            continue

        report = read_json(reference)

        chosen = report.get("selected_candidate")

        matches = [
            a for a in report.get("attempts", [])
            if a.get("candidate") == chosen
            and a.get("status") == "PASS"
        ]

        if (
            len(matches) != 1
            or not chosen
            or not (folder / "SELECTED_XTB_COMPLETE").is_file()
        ):

            issue(pid, "EXACT_LINEAR", "SELECTION_REVIEW")
            continue

        accept_recovery(
            pid,
            "EXACT_LINEAR_SELECTED",
            "SELECTED_CANDIDATE_PASS",
            folder / chosen / "xtbopt.xyz",
            matches[0]["xtbopt_sha256"],
            reference,
            msa_ids,
        )

    # Existing independently audited recovery manifests.

    for name in (
        "unmodified_completed_15_accepted_v1.csv",
        "unmodified_completed_16_independent_qc_v1.csv",
        "msa_free_new10_accepted_v1.csv",
    ):

        path = ART / name

        if not path.is_file():

            issue("", name, "LOCAL_MANIFEST_NOT_FOUND")
            continue

        for row in read_csv(path):

            if row["status"] != "INDEPENDENT_CHEMISTRY_QC_PASS":
                continue

            accept_recovery(
                row["peptide_id"],
                name,
                row["status"],
                row["geometry_path"],
                row["geometry_sha256"],
                path,
                msa_ids,
            )

    # Targeted GFN2 recoveries.

    path = ART / "gfn2_recovery5_validated_20261031.csv"

    for row in read_csv(path):

        if row["status"] == "INDEPENDENT_TECHNICAL_QC_PASS":

            accept_recovery(
                row["peptide_id"],
                "TARGETED_GFN2",
                row["status"],
                row["final_xyz"],
                row["sha256"],
                path,
                msa_ids,
            )

        else:

            issue(
                row["peptide_id"],
                "TARGETED_GFN2",
                row["status"],
                row["final_xyz"],
            )

            add_evidence(
                row["peptide_id"],
                "TARGETED_GFN2",
                row["status"],
                reference=path,
                geometry=row["final_xyz"],
                expected_sha=row["sha256"],
                counted=False,
                geometry_role="REVIEW_ONLY",
            )

    # Exotic41 final audited selection.

    path = ART / "exotic41_xtb_final_qc_v1.csv"

    for row in read_csv(path):

        if row["status"] != "CHEMISTRY_QC_PASS":
            continue

        accept_recovery(
            row["peptide_id"],
            "EXOTIC41_FINAL_QC",
            row["status"],
            Path(row["output_dir"]) / "xtbopt.xyz",
            row["optimized_sha256"],
            path,
            msa_ids,
        )

    # Later chemistry-gated fallback runners.

    for name in (
        "msa_free_supported_fallback_v1",
        "msa_free_final4_fallback_v1",
        "msa_free_14325_alternatives_v1",
        "msa_free_516_alternatives_v1",
        "amd18704_proton_recovery_v1",
    ):

        folder = RECOVERY / name

        if not folder.is_dir():

            issue("", name, "LOCAL_RECOVERY_NOT_FOUND")
            continue

        for path in sorted(folder.rglob("result.json")):

            report = read_json(path)

            if report.get("status") != "XTB_CONVERGED_QC_PASS":
                continue

            accept_recovery(
                report["peptide_id"],
                name,
                report["status"],
                report["selected_final"],
                report["selected_final_sha256"],
                path,
                msa_ids,
            )

    # Document altered protonation without automatic acceptance.

    path = ART / "amd5852_proton_transfer_audit_v2.json"

    if path.is_file():

        report = read_json(path)

        add_evidence(
            report["peptide_id"],
            "AMD5852_PROTON_TRANSFER",
            report["classification"],
            reference=path,
            geometry=report["final_xyz"],
            expected_sha=report["final_sha256"],
            counted=False,
            geometry_role="ALTERED_PROTONATION_REVIEW",
        )

        issue(
            report["peptide_id"],
            "AMD5852_PROTON_TRANSFER",
            "ORIGINAL_TOPOLOGY_CHANGED",
        )


# ============================================================
# 4. Full-MSA production and recovery reconciliation
# ============================================================

def full_msa_production(msa_ids):

    rows = full.read_manifest()

    case_map = {
        row["xtb_case_id"]: row["peptide_id"].lower()
        for row in rows
    }

    full_ids = set(case_map.values())

    assert len(case_map) == 1225
    assert len(full_ids) == 1161
    assert not msa_ids & full_ids

    assert Counter(Counter(case_map.values()).values()) == {
        1: 1129,
        3: 32,
    }

    successful_cases = set()
    version_summary = []

    print("\n===== FULL-MSA PRODUCTION HISTORY =====")

    for version, status in FULL_VERSIONS:

        folder = QM / "full_msa" / version

        if not folder.is_dir():

            issue("", version, "DIRECTORY_NOT_FOUND")
            continue

        recorded = set()
        recorded_cases = set()

        for path in sorted(
            folder.glob("fullmsa_*/result.json")
        ):

            report = read_json(path)

            if report.get("status") != status:
                continue

            case = path.parent.name
            pid = str(report.get("peptide_id", "")).lower()

            if case_map.get(case) != pid:

                issue(
                    pid, version, "IDENTITY_MISMATCH", case
                )

                continue

            if status == XTB_SUCCESS:

                xyz = path.parent / "xtbopt.xyz"

                expected = report.get("xtbopt_xyz_sha256")

            elif status == LOOSE_SUCCESS:

                xyz = path.parent / "orca_looseopt.xyz"

                expected = report.get(
                    "selected_looseopt_sha256"
                )

            else:

                xyz = path.parent / "orca.xyz"

                expected = report.get("optimized_xyz_sha256")

            if not xyz.is_file() or xyz.stat().st_size == 0:

                issue(
                    pid, version, "MISSING_FINAL_XYZ", case
                )

                continue

            if expected and sha(xyz) != expected:

                issue(pid, version, "HASH_MISMATCH", case)
                continue

            recorded.add(pid)
            recorded_cases.add(case)

            add_evidence(
                pid,
                version,
                status,
                reference=path,
                geometry=xyz,
                expected_sha=expected,
                hash_status=(
                    "MATCH" if expected else "NOT_RECORDED"
                ),
                case=case,
                geometry_role="DOCUMENTED_OPTIMIZED_OUTPUT",
            )

            if not expected:

                issue(
                    pid, version, "OUTPUT_HASH_PENDING", case
                )

        new_cases = recorded_cases - successful_cases

        successful_cases.update(recorded_cases)

        version_summary.append({
            "version": version,
            "successful_cases": len(recorded_cases),
            "successful_peptides": len(recorded),
            "new_successful_cases": len(new_cases),
        })

        print(
            f"CASES={len(recorded_cases):4d} | "
            f"PEPTIDES={len(recorded):4d} | "
            f"NEW_CASES={len(new_cases):4d} | "
            f"{version}"
        )

    full_success = set(success) & full_ids

    assert {
        case_map[case] for case in successful_cases
    } == full_success

    return case_map, full_ids, successful_cases, version_summary


# ============================================================
# 5. Global peptide manifest
# ============================================================

def build_global_manifest(
    af3, msa_ids, full_ids, baseline, case_map, successful_cases
):

    production = msa_ids | full_ids
    successful = set(success)

    assert successful <= production

    cases_by_pid = defaultdict(list)
    successful_cases_by_pid = defaultdict(list)
    evidence_by_pid = defaultdict(list)

    for case, pid in case_map.items():

        cases_by_pid[pid].append(case)

        if case in successful_cases:

            successful_cases_by_pid[pid].append(case)

    for row in evidence:

        evidence_by_pid[
            row["peptide_id"].lower()
        ].append(row)

    manifest = []

    for row in af3:

        pid = row["dbaasp_id"].lower()

        if pid in msa_ids:

            cohort = "MSA_FREE"

        elif pid in full_ids:

            cohort = "FULL_MSA"

        else:

            cohort = "OUTSIDE_QM_PRODUCTION"

        if pid in successful:

            status = "DOCUMENTED_PRODUCTION_SUCCESS"

        elif pid in production:

            status = "NO_DOCUMENTED_PRODUCTION_SUCCESS"

        else:

            status = "NOT_IN_QM_PRODUCTION"

        outputs = {
            e["geometry_path"]
            for e in evidence_by_pid[pid]
            if e["geometry_path"]
            and e["counted_as_production_success"]
        }

        manifest.append({
            "peptide_id": pid.upper(),
            "sequence": row["sequence"],
            "af3_group": row["af3_group"],
            "af3_screen_status": row["gnn_screen_status"],
            "af3_geometry_status": row["af3_geometry_status"],
            "main_structure_cohort": row["main_structure_cohort"],
            "main_exclusion_reason": row["main_exclusion_reason"],
            "cycle_types": row.get("cycle_types", ""),
            "qm_production_cohort": cohort,
            "production_status": status,
            "historical_baseline_success": pid in baseline,
            "success_sources": ";".join(
                sorted(success.get(pid, set()))
            ),
            "full_msa_cases": ";".join(
                sorted(cases_by_pid[pid])
            ),
            "successful_full_msa_cases": ";".join(
                sorted(successful_cases_by_pid[pid])
            ),
            "located_output_paths": len(outputs),
            "opened_cycle_exclusion": "NOT_YET_RECONCILED",
            "final_chemistry_qc": "NOT_ASSIGNED",
            "selected_geometry": "",
            "dft_release": "NO",
        })

    return manifest


# ============================================================
# 6. Global audit execution
# ============================================================

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--out", type=Path, default=DEFAULT_OUT
    )

    args = parser.parse_args()

    out = args.out.resolve()

    if out.exists():

        raise FileExistsError(
            f"Refusing to overwrite existing audit: {out}"
        )

    if not out.is_relative_to(ROOT / "artifacts/qm_global"):

        raise ValueError(
            "Output must be within artifacts/qm_global"
        )

    metadata, msa_ids, baseline = historical_baseline()

    located = locate_historical_outputs(baseline)

    later_msa_recoveries(msa_ids)

    msa_success = set(success) & msa_ids

    print("\n===== MSA-FREE PRODUCTION =====")
    print("TOTAL:", len(msa_ids))
    print("HISTORICAL_SUCCESS:", len(baseline))
    print("ADDITIONAL_SUCCESS:", len(msa_success - baseline))
    print("DOCUMENTED_SUCCESS:", len(msa_success))
    print("REMAINING:", len(msa_ids - msa_success))

    (
        case_map,
        full_ids,
        successful_cases,
        version_summary,
    ) = full_msa_production(msa_ids)

    full_success = set(success) & full_ids

    af3 = read_csv(AF3)

    af3_ids = {
        row["dbaasp_id"].lower()
        for row in af3
    }

    screen = {
        row["dbaasp_id"].lower()
        for row in af3
        if row["gnn_screen_status"] == "SCREEN_PASS"
    }

    production = msa_ids | full_ids

    successful = set(success)

    remaining = production - successful

    assert len(af3) == len(af3_ids) == 10354
    assert len(screen) == 9576
    assert len(production) == 9784
    assert production <= af3_ids
    assert successful <= production

    manifest = build_global_manifest(
        af3,
        msa_ids,
        full_ids,
        baseline,
        case_map,
        successful_cases,
    )

    remaining_rows = [
        row for row in manifest
        if row["peptide_id"].lower() in remaining
    ]

    groups = defaultdict(Counter)

    for row in manifest:

        if row["af3_screen_status"] != "SCREEN_PASS":
            continue

        pid = row["peptide_id"].lower()

        group = row["af3_group"]

        groups[group]["total"] += 1

        if pid in successful:

            groups[group]["success"] += 1

        elif pid in production:

            groups[group]["production_remaining"] += 1

        else:

            groups[group]["not_in_qm_production"] += 1

    summary = {
        "audit_version": "global_audit_v1",
        "generated_utc": datetime.now(
            timezone.utc
        ).isoformat(),

        "original_dataset": len(af3_ids),
        "screen_pass": len(screen),

        "qm_production_population": len(production),

        "msa_free_population": len(msa_ids),
        "msa_free_historical_success": len(baseline),
        "msa_free_additional_success": len(msa_success - baseline),
        "msa_free_success": len(msa_success),
        "msa_free_remaining": len(msa_ids - msa_success),

        "historical_output_locations_found": len(located),
        "historical_output_locations_pending": len(baseline - located),

        "full_msa_candidates": len(case_map),
        "full_msa_successful_candidates": len(successful_cases),
        "full_msa_remaining_candidates": (
            len(case_map) - len(successful_cases)
        ),

        "full_msa_unique_peptides": len(full_ids),
        "full_msa_success": len(full_success),
        "full_msa_remaining": len(full_ids - full_success),

        "total_documented_success": len(successful),
        "total_production_remaining": len(remaining),

        "production_success_rate_percent": round(
            100 * len(successful) / len(production), 4
        ),

        "screen_pass_with_success": len(screen & successful),
        "screen_pass_without_success": len(screen - successful),

        "screen_pass_coverage_percent": round(
            100 * len(screen & successful) / len(screen), 4
        ),

        "success_outside_screen_pass": len(successful - screen),

        "screen_pass_not_in_qm_production": len(screen - production),

        "screen_pass_in_production_without_success": len(
            (screen & production) - successful
        ),

        "screen_pass_group_breakdown": {
            group: dict(counts)
            for group, counts in sorted(groups.items())
        },

        "full_msa_version_summary": version_summary,

        "evidence_records": len(evidence),
        "evidence_gaps": len(issues),

        "af3_manifest_sha256": sha(AF3),
        "historical_manifest_sha256": sha(HISTORICAL),
        "full_msa_manifest_sha256": sha(full.MANIFEST),
        "audit_script_sha256": sha(Path(__file__)),

        "final_chemistry_release": False,
        "opened_cycle_exclusions_reconciled": False,
        "final_conformer_selection": False,
        "dft_release": False,

        "limitations": [
            "Historical production success is reconstructed from the frozen historical inventory.",
            "Historical completion markers do not independently establish chemistry QC.",
            "Located historical output paths are not final selected geometries.",
            "Special cases with changed protonation require separate review.",
            "Artificially opened cycles have not yet been excluded.",
            "No QM source files were modified.",
        ],
    }

    # Verify reproduction of the documented production snapshot.

    expected = {
        "msa_free_success": 8583,
        "full_msa_success": 1035,
        "full_msa_successful_candidates": 1099,
        "total_documented_success": 9618,
        "total_production_remaining": 166,
        "screen_pass_with_success": 9425,
        "screen_pass_without_success": 151,
        "success_outside_screen_pass": 193,
    }

    differences = {
        key: {
            "expected": value,
            "observed": summary[key],
        }
        for key, value in expected.items()
        if summary[key] != value
    }

    summary["production_snapshot_matches"] = not differences

    summary["production_snapshot_differences"] = differences

    if differences:

        print("\nPRODUCTION_SNAPSHOT_REVIEW")

        print(json.dumps(differences, indent=2))

        raise RuntimeError(
            "Production snapshot changed. "
            "Review differences before writing audit."
        )

    assert len(manifest) == 10354

    assert len(remaining_rows) == len(remaining)

    assert len(successful) + len(remaining) == len(production)

    # Write only new audit artifacts.

    out.mkdir(parents=True, exist_ok=False)

    write_csv(
        out / "peptide_manifest.csv",
        manifest,
        list(manifest[0]),
    )

    write_csv(
        out / "production_evidence.csv",
        evidence,
        list(evidence[0]),
    )

    write_csv(
        out / "remaining_peptides.csv",
        remaining_rows,
        list(manifest[0]),
    )

    write_csv(
        out / "evidence_gaps.csv",
        issues,
        ["peptide_id", "source", "reason", "detail"],
    )

    with (out / "summary.json").open("x") as f:

        json.dump(summary, f, indent=2)

        f.write("\n")

    with (out / "SHA256SUMS").open("x") as f:

        for path in sorted(out.iterdir()):

            if path.name != "SHA256SUMS":

                f.write(f"{sha(path)}  {path.name}\n")

    print("\n===== GLOBAL PRODUCTION AUDIT =====")

    print(json.dumps(summary, indent=2))

    print("\nOUTPUT:", out)

    print("\nPRODUCTION_SNAPSHOT_MATCH: PASS")

    print("GLOBAL_AUDIT_COMPLETE")

    print("NO_QM_FILES_MODIFIED")
    print("NO_FINAL_CHEMISTRY_RELEASE")
    print("NO_DFT_RELEASE")


if __name__ == "__main__":
    main()
