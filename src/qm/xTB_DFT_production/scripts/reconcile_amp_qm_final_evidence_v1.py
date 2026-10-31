#!/usr/bin/env python3
"""Read-only final evidence reconciliation for AMP QM recovery.

Historical 189 = remaining 141 + selected AMD 47 + pilot 11379.
Historical QM outputs are never modified.
"""

import csv
import hashlib
import json
import re
import subprocess

from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"
DEST = ART / "final_recovery_reconciliation_20261031_v1"

MANIFESTS = ROOT / "src/qm/xTB_DFT_production/manifests"
AMD = ROOT / "data/qm/msa_free/xtb_recovery/amd_linear_selected_v1"
ORCA = ROOT / (
    "data/qm/msa_free/xtb_orca_native/"
    "crash_recovery_retries_20261017"
)

PILOT = "dbaasps_11379"

EXPECTED_GROUPS = {
    "unmodified": 42,
    "amd_only": 76,
    "act_amd": 6,
    "n_acyl": 8,
    "exotic": 57,
}

GROUP_FILES = {
    "unmodified": "msa_free_exact_manifest.csv",
    "amd_only": "terminal_amd_only_manifest.csv",
    "act_amd": "terminal_act_amd_manifest.csv",
    "n_acyl": "terminal_n_acyl_manifest.csv",
    "exotic": "terminal_remaining_exotic_manifest.csv",
}


def read_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(
            lambda: f.read(1024 * 1024), b""
        ):
            h.update(chunk)
    return h.hexdigest()


def write_csv(name, data, columns):
    with (DEST / name).open(
        "x", newline="", encoding="utf-8"
    ) as f:
        writer = csv.DictWriter(
            f,
            fieldnames=columns,
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(data)


def log_qc(path):
    if not path.is_file():
        return {
            "log_present": False,
            "log_normal": False,
            "log_converged": False,
            "log_failure": False,
            "log_sha256": "",
        }

    text = path.read_text(errors="replace")

    return {
        "log_present": True,
        "log_normal": bool(re.search(
            r"normal termination of xtb",
            text, re.I
        )),
        "log_converged": bool(re.search(
            r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
            text, re.I
        )),
        "log_failure": bool(re.search(
            r"abnormal termination of xtb|"
            r"geometry optimization did not converge|"
            r"self consistent charge iterator did not converge",
            text, re.I
        )),
        "log_sha256": sha256(path),
    }


def main():
    if DEST.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing audit: {DEST}"
        )

    summary_path = (
        ART / "msa_free_remaining_recovery_v1_summary.json"
    )
    previous = json.loads(summary_path.read_text())

    assert previous["historical_missing"] == 189
    assert previous["current_missing"] == 141
    assert previous["new_amd_success"] == 48
    assert previous["historical_group_counts"] == EXPECTED_GROUPS

    remaining_path = ART / "msa_free_remaining_recovery_v1.csv"

    assert sha256(remaining_path) == previous["manifest_sha256"]

    remaining = read_rows(remaining_path)
    amd_batch = read_rows(
        ART / "amd_linear_overlap_batch_v1_manifest.csv"
    )
    orca_manifest = read_rows(
        ART / "orca_crash_recovery_manifest.csv"
    )
    completed = read_rows(
        ART / "completed_frames_19516671.csv"
    )
    timeouts = read_rows(
        ART / "timeout_frames_19516671.csv"
    )
    timeout_retry = read_rows(
        ART / "timeout_retries_24h_v1_manifest.csv"
    )

    assert len(remaining) == 141
    assert len(amd_batch) == 47
    assert len(orca_manifest) == 864
    assert len(completed) == 603
    assert len(timeouts) == 255
    assert len(timeout_retry) == 255

    remaining_by_id = {
        row["peptide_id"]: row
        for row in remaining
    }

    amd_ids = [PILOT] + [
        row["peptide_id"]
        for row in amd_batch
    ]

    assert len(amd_ids) == len(set(amd_ids)) == 48
    assert not (set(amd_ids) & set(remaining_by_id))

    historical = set(remaining_by_id) | set(amd_ids)

    assert len(historical) == 189

    original_orca_ids = {
        row["peptide_id"]
        for row in orca_manifest
    }

    assert len(original_orca_ids) == 864
    assert len(historical & original_orca_ids) == 2
    assert len(historical | original_orca_ids) == 1051

    print("HISTORICAL_189_RECONSTRUCTED: PASS")

    # Reconstruct chemistry-group membership from the
    # original production manifests, not inferred names.
    metadata = {}

    for group, filename in GROUP_FILES.items():
        for row in read_rows(MANIFESTS / filename):
            pid = row["peptide_id"]
            assert pid not in metadata
            metadata[pid] = {
                **row,
                "group": group,
            }

    assert len(metadata) == 8623

    actual_groups = dict(Counter(
        metadata[pid]["group"]
        for pid in historical
    ))

    assert actual_groups == EXPECTED_GROUPS
    assert all(
        metadata[pid]["group"] == "amd_only"
        for pid in amd_ids
    )

    print("HISTORICAL_GROUP_COUNTS: PASS", actual_groups)

    # ---------------------------------------------------
    # Independent file/log verification of the AMD 48.
    # ---------------------------------------------------

    audited_amd = []
    amd_attempts = []
    issues = []

    for pid in amd_ids:
        folder = AMD / pid

        report_file = folder / (
            "posthoc_selection_v1.json"
            if pid == PILOT
            else "selection.json"
        )

        evidence = {
            "peptide_id": pid,
            "source": "HISTORICAL_AMD48",
            "report_path": str(
                report_file.relative_to(ROOT)
            ),
            "report_present": report_file.is_file(),
            "selected_candidate": "",
            "runner_qc_pass": False,
            "selected_xyz_present": False,
            "sha256_verified": False,
            "log_converged": False,
            "log_normal": False,
            "marker_present": False,
            "n_attempts_in_report": 0,
            "selected_xyz_sha256": "",
            "selected_xyz_path": "",
            "status": "UNVERIFIED",
        }

        if report_file.is_file():
            report = json.loads(report_file.read_text())

            selected = report.get("selected_candidate")

            candidates = report.get(
                "results" if pid == PILOT else "attempts",
                [],
            )

            evidence["selected_candidate"] = selected or ""
            evidence["n_attempts_in_report"] = len(candidates)

            for ordinal, candidate_row in enumerate(
                candidates, 1
            ):
                candidate = candidate_row.get("candidate", "")
                candidate_folder = folder / candidate

                xyz = candidate_folder / "xtbopt.xyz"
                logfile = candidate_folder / "xtb_opt.out"

                log = log_qc(logfile)

                actual_hash = (
                    sha256(xyz) if xyz.is_file() else ""
                )
                expected_hash = candidate_row.get(
                    "xtbopt_sha256", ""
                )

                amd_attempts.append({
                    "peptide_id": pid,
                    "candidate": candidate,
                    "attempt_ordinal": ordinal,
                    "attempt_status": candidate_row.get(
                        "status", ""
                    ),
                    "failure_reason": candidate_row.get(
                        "reason", ""
                    ),
                    "input_sha256_reported": candidate_row.get(
                        "input_sha256", ""
                    ),
                    "expected_xyz_sha256": expected_hash,
                    "actual_xyz_sha256": actual_hash,
                    "hash_verified": bool(
                        expected_hash
                        and expected_hash == actual_hash
                    ),
                    **log,
                })

            matching = [
                row for row in candidates
                if row.get("candidate") == selected
                and row.get("status") == "PASS"
            ]

            if len(matching) == 1:
                chosen = matching[0]

                xyz = folder / selected / "xtbopt.xyz"
                actual = (
                    sha256(xyz) if xyz.is_file() else ""
                )
                expected = chosen.get("xtbopt_sha256", "")

                log = log_qc(
                    folder / selected / "xtb_opt.out"
                )

                if pid == PILOT:
                    marker = True
                else:
                    marker = (
                        (folder / "SELECTED_XTB_COMPLETE").is_file()
                        and (
                            folder / selected /
                            "XTB_CONVERGED_GEOMETRY_QC_PASS"
                        ).is_file()
                    )

                accepted = bool(
                    expected
                    and expected == actual
                    and log["log_normal"]
                    and log["log_converged"]
                    and not log["log_failure"]
                    and marker
                )

                evidence.update({
                    "runner_qc_pass": True,
                    "selected_xyz_present": xyz.is_file(),
                    "sha256_verified": expected == actual,
                    "log_converged": log["log_converged"],
                    "log_normal": log["log_normal"],
                    "marker_present": marker,
                    "selected_xyz_sha256": actual,
                    "selected_xyz_path": str(
                        xyz.relative_to(ROOT)
                    ),
                    "status": (
                        "VERIFIED_GFN2_SELECTED_QC_PASS"
                        if accepted else "AUDIT_REVIEW"
                    ),
                })

        if evidence["status"] != "VERIFIED_GFN2_SELECTED_QC_PASS":
            issues.append({
                "peptide_id": pid,
                "issue": "AMD48_SELECTED_NOT_FULLY_VERIFIED",
                "detail": evidence["status"],
            })

        audited_amd.append(evidence)

    n_amd_pass = sum(
        row["status"] == "VERIFIED_GFN2_SELECTED_QC_PASS"
        for row in audited_amd
    )

    print(
        f"AMD48_SELECTED_VERIFICATION: {n_amd_pass}/48"
    )

    # ---------------------------------------------------
    # Original ORCA cohort and retry evidence.
    # ---------------------------------------------------

    completed_ids = {
        row["peptide_id"]
        for row in completed
    }
    timeout_ids = {
        row["peptide_id"]
        for row in timeouts
    }

    assert not (completed_ids & timeout_ids)

    other_ids = (
        original_orca_ids
        - completed_ids
        - timeout_ids
    )

    assert len(other_ids) == 6
    assert {
        row["peptide_id"]
        for row in timeout_retry
    } == timeout_ids

    audit_file = ART / "recovery_audit_19516671.csv"

    audited_orca = (
        {
            row["peptide_id"]: row
            for row in read_rows(audit_file)
        }
        if audit_file.is_file()
        else {}
    )

    if audited_orca and set(audited_orca) != original_orca_ids:
        issues.append({
            "peptide_id": "*",
            "issue": "ORCA_ORIGINAL_AUDIT_ID_MISMATCH",
            "detail": str(len(audited_orca)),
        })

    # Optional live accounting lookup. If SLURM no longer
    # retains these records, the earlier audit remains.
    sacct = {}
    sacct_error = ""

    try:
        process = subprocess.run(
            [
                "sacct",
                "-j", "19516671",
                "-X",
                "--parsable2",
                "--noheader",
                "--format=JobID,State,ExitCode,Elapsed",
            ],
            capture_output=True,
            text=True,
            timeout=90,
        )

        if process.returncode != 0:
            raise RuntimeError(
                process.stderr.strip()
                or f"sacct exit {process.returncode}"
            )

        for line in process.stdout.splitlines():
            fields = line.split("|")

            match = (
                re.fullmatch(r"19516671_(\d+)", fields[0])
                if fields else None
            )

            if match and len(fields) >= 4:
                sacct[int(match.group(1))] = {
                    "state": fields[1],
                    "exit_code": fields[2],
                    "elapsed": fields[3],
                }

    except (
        OSError,
        subprocess.TimeoutExpired,
        RuntimeError,
    ) as exc:
        sacct_error = str(exc)

    retry_families = [
        "timeout_runs_24h_v1",
        "timeout_runs_24h_v2",
        "targeted_timeout_retries_24h_v1",
        "failed_runs_24h_v1",
        "failed_scf_runs_v2",
        "failed_scf_runs_v3_veryslowconv",
        "timeout_failed_runs_4r_v1",
    ]

    orca_rows = []

    for row in orca_manifest:
        pid = row["peptide_id"]
        recovery_id = int(row["recovery_id"])

        original_audit = audited_orca.get(pid, {})

        retry_directories = []
        success_directories = []

        for family in retry_families:
            folder = ORCA / family / pid

            if not folder.is_dir():
                continue

            retry_directories.append(family)

            if (folder / "_ORCA_XTB_COMPLETE").is_file():
                success_directories.append(family)

        accounting = sacct.get(recovery_id, {})

        orca_rows.append({
            "peptide_id": pid,
            "recovery_id": recovery_id,
            "original_category": (
                "COMPLETED_FRAMES"
                if pid in completed_ids
                else "TIMEOUT"
                if pid in timeout_ids
                else "OTHER_SIX"
            ),
            "original_audit_present": bool(original_audit),
            "original_sacct_state_audit":
                original_audit.get("slurm_state", ""),
            "original_sacct_state_live":
                accounting.get("state", ""),
            "original_sacct_exit_live":
                accounting.get("exit_code", ""),
            "original_audit_anomalies":
                original_audit.get("anomalies", ""),
            "original_output_complete_marker":
                original_audit.get("complete_marker", ""),
            "retry_dirs": ";".join(retry_directories),
            "retry_completion_marker_families":
                ";".join(success_directories),
            "eventual_retry_completion_marker":
                bool(success_directories),
            "chemistry_QC_independently_established": False,
        })

    no_retry_marker = [
        row["peptide_id"]
        for row in orca_rows
        if (
            row["original_category"] == "TIMEOUT"
            and not row["eventual_retry_completion_marker"]
        )
    ]

    for pid in no_retry_marker:
        issues.append({
            "peptide_id": pid,
            "issue": "TIMEOUT_WITHOUT_RETRY_COMPLETE_MARKER",
            "detail": "",
        })

    # ---------------------------------------------------
    # Historical 189-row peptide-specific register.
    # ---------------------------------------------------

    prior_stages_path = (
        ART / "full_recovery_ledger_v2/recovery_attempts.csv"
    )

    prior_stages = (
        read_rows(prior_stages_path)
        if prior_stages_path.is_file()
        else []
    )

    stage_counts = Counter(
        row["peptide_id"]
        for row in prior_stages
    )

    historical_rows = []

    for pid in sorted(historical):
        info = metadata[pid]

        amd_status = next(
            (
                row["status"]
                for row in audited_amd
                if row["peptide_id"] == pid
            ),
            "NOT_APPLICABLE",
        )

        historical_rows.append({
            "peptide_id": pid,
            "group": info["group"],
            "historical_189_member": True,
            "historical_cohort_origin": (
                "AMD48_SELECTED"
                if pid in amd_ids
                else "REMAINING_141_SNAPSHOT"
            ),
            "in_ORCA_864": pid in original_orca_ids,
            "remaining_snapshot_status":
                remaining_by_id.get(pid, {}).get(
                    "recovery_status", ""
                ),
            "AMD48_validation_status": amd_status,
            "recovery_stage_rows_in_prior_ledger":
                stage_counts[pid],
            "sequence": info.get("sequence", ""),
            "charge": info.get("charge", ""),
            "multiplicity": info.get("multiplicity", ""),
        })

    # Write only new audit outputs.
    DEST.mkdir(parents=True, exist_ok=False)

    write_csv(
        "historical_msa_free_189_reconstructed.csv",
        historical_rows,
        list(historical_rows[0]),
    )

    write_csv(
        "AMD48_independent_file_and_log_checks.csv",
        audited_amd,
        list(audited_amd[0]),
    )

    write_csv(
        "AMD48_all_recorded_candidate_attempts.csv",
        amd_attempts,
        list(amd_attempts[0]),
    )

    write_csv(
        "ORCA864_original_and_retry_evidence.csv",
        orca_rows,
        list(orca_rows[0]),
    )

    write_csv(
        "evidence_gaps.csv",
        issues,
        ["peptide_id", "issue", "detail"],
    )

    summary = {
        "generated_utc":
            datetime.now(timezone.utc).isoformat(),
        "historical_189": len(historical),
        "msa_free_141_snapshot": len(remaining),
        "historical_AMD_48": len(amd_ids),
        "historical_AMD_48_verified": n_amd_pass,
        "AMD48_candidate_attempt_records": len(amd_attempts),
        "historical_msa_group_counts":
            dict(Counter(
                row["group"]
                for row in historical_rows
            )),
        "original_ORCA_manifest": 864,
        "original_ORCA_completed_frames": 603,
        "original_ORCA_timeout_frames": 255,
        "original_ORCA_other": sorted(other_ids),
        "ORCA_original_audit_records": len(audited_orca),
        "ORCA_live_sacct_tasks": len(sacct),
        "ORCA_live_sacct_error": sacct_error,
        "ORCA_255_eventual_retry_completion_markers":
            255 - len(no_retry_marker),
        "ORCA_255_unresolved_retry_markers":
            no_retry_marker,
        "historical_189_intersection_ORCA_864":
            len(historical & original_orca_ids),
        "union_unique_recovery_related_peptides":
            len(historical | original_orca_ids),
        "issues": len(issues),
        "interpretation": (
            "Completion markers establish recorded runner "
            "success, not independent chemistry-QC acceptance."
        ),
    }

    with (DEST / "summary.json").open("x") as f:
        json.dump(summary, f, indent=2)
        f.write("\n")

    print(json.dumps(summary, indent=2))
    print("OUTPUT:", DEST)
    print("FINAL_RECONCILIATION_COLLECTED")


if __name__ == "__main__":
    main()
