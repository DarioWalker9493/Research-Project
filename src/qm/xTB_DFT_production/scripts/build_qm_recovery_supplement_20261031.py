#!/usr/bin/env python3
"""Build reproducible QM recovery supplement from frozen HPC audits.

No QM jobs are executed. Original data and prior audits remain unchanged.
"""

import csv
import json
from pathlib import Path
from collections import defaultdict, Counter

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

REC = ART / "final_recovery_reconciliation_20261031_v1"
AMD = ART / "amd48_combined_log_audit_20261031_v1"
LEDGER = ART / "full_recovery_ledger_v2"

DEST = ROOT / "docs/supplements/qm_recovery_20261031"


def read_csv(path):
    if not path.is_file():
        raise FileNotFoundError(path)
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def yes(value):
    return str(value).strip().lower() in (
        "true", "1", "yes", "pass"
    )


def clean(value):
    return str(value or "").replace("|", "/").replace("\n", " ")


def group(rows):
    result = defaultdict(list)
    for row in rows:
        result[row["peptide_id"]].append(row)
    return result


def write_csv(path, rows):
    if not rows:
        raise ValueError("Empty output")
    with path.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    historical = read_csv(
        REC / "historical_msa_free_189_reconstructed.csv"
    )
    orca = read_csv(
        REC / "ORCA864_original_and_retry_evidence.csv"
    )
    amd = read_csv(
        AMD / "amd48_final_audit.csv"
    )
    candidates = read_csv(
        REC / "AMD48_all_recorded_candidate_attempts.csv"
    )
    stages = read_csv(
        LEDGER / "recovery_attempts.csv"
    )
    reports = read_csv(
        LEDGER / "recovery_reports.csv"
    )
    audits = read_csv(
        LEDGER / "recovery_independent_audits.csv"
    )
    memberships = read_csv(
        LEDGER / "recovery_manifest_memberships.csv"
    )
    scheduler = read_csv(
        LEDGER / "recovery_scheduler_logs.csv"
    )

    H = {r["peptide_id"]: r for r in historical}
    O = {r["peptide_id"]: r for r in orca}
    A = {r["peptide_id"]: r for r in amd}

    assert len(H) == 189
    assert len(O) == 864
    assert len(A) == 48
    assert len(candidates) == 52
    assert len(stages) == 922
    assert len(reports) == 71

    assert all(r["final_audit"] == "PASS" for r in amd)
    assert all(r["attempt_status"] == "PASS" for r in candidates)

    ids = sorted(set(H) | set(O))
    assert len(set(H) & set(O)) == 2
    assert len(ids) == 1051

    S = group(stages)
    R = group(reports)
    Q = group(audits)
    M = group(memberships)
    C = group(candidates)

    scheduler_counts = Counter(
        r["peptide_id"] for r in scheduler
    )

    def classification(pid):
        if pid in A:
            return (
                "SELECTED_GFN2_CHEMISTRY_QC_PASS_"
                "INDEPENDENT_LOG_AND_SHA_AUDIT"
            )

        for a in Q.get(pid, []):
            if (
                pid == "dbaasps_5852"
                and "PROTON_TRANSFER" in a["audit_type"]
                and yes(a["recomputed_file_sha256_match"])
            ):
                return (
                    "CONVERGED_PROTON_TRANSFER_"
                    "GEOMETRY_QC_PASS"
                )

            if (
                pid == "dbaasps_18704"
                and yes(a["recomputed_file_sha256_match"])
            ):
                return "TECHNICAL_QC_PASS_WITH_TRANSCRIPT"

        for a in Q.get(pid, []):
            if yes(a["recomputed_file_sha256_match"]):
                return a["audit_type"]

        o = O.get(pid)
        if o and (
            yes(o["original_output_complete_marker"])
            or yes(o["eventual_retry_completion_marker"])
        ):
            return (
                "ORCA_RUNNER_COMPLETION_"
                "NO_INDEPENDENT_CHEMISTRY_QC"
            )

        if S.get(pid):
            return "STAGES_FOUND_FINAL_QC_UNVERIFIED"

        if o:
            return "ORCA_JOB_ACCOUNTED_FINAL_QC_UNVERIFIED"

        return "MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED"

    register = []

    for pid in ids:
        h = H.get(pid, {})
        o = O.get(pid, {})
        a = A.get(pid, {})

        register.append({
            "peptide_id": pid,
            "historical_MSA_189": bool(h),
            "MSA_group": h.get("group", ""),
            "MSA_origin": h.get(
                "historical_cohort_origin", ""
            ),
            "original_ORCA_864": bool(o),
            "ORCA_job": (
                "19516671_" + o["recovery_id"]
                if o else ""
            ),
            "ORCA_original_state": o.get(
                "original_sacct_state_live", ""
            ),
            "ORCA_original_exit": o.get(
                "original_sacct_exit_live", ""
            ),
            "ORCA_original_complete": o.get(
                "original_output_complete_marker", ""
            ),
            "ORCA_retry_families": o.get(
                "retry_dirs", ""
            ),
            "ORCA_retry_complete_families": o.get(
                "retry_completion_marker_families", ""
            ),
            "AMD48_selected": bool(a),
            "AMD_selected_candidate": a.get(
                "selected_candidate", ""
            ),
            "AMD_final_audit": a.get(
                "final_audit", ""
            ),
            "AMD_final_sha256": a.get(
                "xyz_sha256", ""
            ),
            "candidate_attempts": len(C.get(pid, [])),
            "stage_records": len(S.get(pid, [])),
            "report_records": len(R.get(pid, [])),
            "independent_audit_records": len(Q.get(pid, [])),
            "scheduler_log_records": scheduler_counts[pid],
            "classification": classification(pid),
        })

    DEST.mkdir(parents=True, exist_ok=False)

    write_csv(
        DEST / "RECOVERY_PEPTIDE_REGISTER_1051.csv",
        register
    )

    supplement = (
        DEST / "SUPPLEMENT_ALL_1051_PEPTIDE_HISTORIES.md"
    )

    with supplement.open("x", encoding="utf-8") as f:
        f.write(
            "# Supplementary QM recovery histories\n\n"
            "**Evidence cutoff:** 31 October 2026.\n\n"
            "The 1,051 unique peptide IDs comprise 864 original "
            "ORCA-recovery members and 189 historical MSA-free "
            "members, with two IDs present in both cohorts.\n\n"
            "A completion marker is not independent chemical QC. "
            "The historical 141-peptide snapshot is not a current "
            "unresolved-peptide count.\n\n"
        )

        for row in register:
            pid = row["peptide_id"]

            f.write(f"## {pid}\n\n")
            f.write(
                f"**Evidence classification:** "
                f"`{row['classification']}`\n\n"
            )

            if pid in H:
                h = H[pid]
                f.write(
                    f"**Historical MSA-free cohort:** "
                    f"{h['group']}; "
                    f"{h['historical_cohort_origin']}.\n\n"
                )

            if pid in O:
                o = O[pid]
                f.write(
                    f"**Original ORCA task:** "
                    f"`19516671_{o['recovery_id']}`; "
                    f"state `{o['original_sacct_state_live']}`; "
                    f"exit `{o['original_sacct_exit_live']}`.\n\n"
                )
                f.write(
                    "**Recorded retry families:** "
                    + clean(o["retry_dirs"] or "none")
                    + ".\n\n"
                )
                f.write(
                    "**Retry completion-marker families:** "
                    + clean(
                        o["retry_completion_marker_families"]
                        or "none"
                    )
                    + ".\n\n"
                )

            if pid in A:
                a = A[pid]
                f.write(
                    f"**AMD selected structure:** "
                    f"`{a['selected_candidate']}`; "
                    f"audit `{a['final_audit']}`; "
                    f"SHA256 `{a['xyz_sha256']}`.\n\n"
                )

            if C.get(pid):
                f.write(
                    "| Candidate | Runner status | "
                    "Log converged | Geometry SHA verified |\n"
                    "|---|---|---|---|\n"
                )
                for c in C[pid]:
                    f.write(
                        f"| {clean(c['candidate'])} "
                        f"| {clean(c['attempt_status'])} "
                        f"| {clean(c['log_converged'])} "
                        f"| {clean(c['hash_verified'])} |\n"
                    )
                f.write("\n")

            if Q.get(pid):
                f.write("**Independent audits:**\n\n")
                for audit in Q[pid]:
                    f.write(
                        f"- `{audit['audit_type']}`; "
                        f"evidence `{audit['evidence_level']}`; "
                        f"file SHA256 verified "
                        f"`{audit['recomputed_file_sha256_match']}`.\n"
                    )
                f.write("\n")

            if S.get(pid):
                f.write(
                    "| Execution stage | Method | Optimizer | "
                    "Solvent | Log assessment | Output SHA256 |\n"
                    "|---|---|---|---|---|---|\n"
                )

                for stage in S[pid]:
                    f.write(
                        f"| {clean(stage['stage'])} "
                        f"| {clean(stage['method'])} "
                        f"| {clean(stage['optimizer'])} "
                        f"| {clean(stage['solvent'])} "
                        f"| {clean(stage['execution_assessment'])} "
                        f"| `{clean(stage['output_sha256'])}` |\n"
                    )
                f.write("\n")
            else:
                f.write(
                    "**File-backed execution-stage records:** "
                    "none in the scanned stage inventory. "
                    "This is not proof that no job ran.\n\n"
                )

            if R.get(pid):
                f.write("**Archived JSON result reports:**\n\n")
                for r in R[pid]:
                    f.write(
                        f"- `{r['report']}`; "
                        f"status `{r['overall_status']}`.\n"
                    )
                f.write("\n")

            if M.get(pid):
                source_names = sorted({
                    r["manifest"] for r in M[pid]
                })
                f.write(
                    "**Manifest references:** "
                    + "; ".join(f"`{s}`" for s in source_names)
                    + ".\n\n"
                )

            f.write(
                f"**Indexed scheduler logs:** "
                f"{scheduler_counts[pid]}; full paths "
                "in the original scheduler-log index.\n\n"
            )

    summary = {
        "date": "2026-10-31",
        "original_ORCA": len(O),
        "historical_MSA_free": len(H),
        "overlap": len(set(H) & set(O)),
        "union": len(ids),
        "AMD_selected_independently_verified": len(A),
        "AMD_recorded_candidate_attempts": len(candidates),
        "file_backed_stage_records": len(stages),
        "archived_result_reports": len(reports),
        "independent_case_audit_records": len(audits),
        "classification_counts": dict(
            Counter(r["classification"] for r in register)
        ),
        "limitations": [
            "Not every peptide has surviving execution logs.",
            "Completion markers do not imply chemical QC.",
            "The historical remaining-141 cohort is a snapshot.",
            "A recovered proton-transfer geometry is not an unchanged-topology result.",
        ],
    }

    with (DEST / "summary.json").open("x") as f:
        json.dump(summary, f, indent=2)
        f.write("\n")

    print(json.dumps(summary, indent=2))
    print("SUPPLEMENT_1051_GENERATED:", DEST)


if __name__ == "__main__":
    main()
