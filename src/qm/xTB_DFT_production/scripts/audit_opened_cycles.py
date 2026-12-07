#!/usr/bin/env python3
"""Audit artificially closed AF3 geometries opened during recovery.

Exclusions require both:
    1. Short original AF3 terminal N-C distance.
    2. Documented geometry-opening recovery provenance.

Terminal modification clashes alone are not exclusion criteria.
Genuine disulfide bonds are not exclusion criteria.

Original AF3 and QM production files remain unchanged.
"""

import argparse
import csv
import hashlib
import json

from pathlib import Path
from collections import Counter, defaultdict

import numpy as np

from openmm import unit
from openmm.app import PDBxFile, PDBFile

import build_remaining_recovery_manifest_v1 as old
import run_full_msa_xtb_gfn2_v1 as full


# ============================================================
# Configuration
# ============================================================

ROOT = Path(__file__).resolve().parents[4]

ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

FULL = ROOT / "artifacts/qm_full_msa"

GLOBAL = ROOT / "artifacts/qm_global/global_audit_v1"

AF3 = ROOT / "artifacts/alphafold3/af3_final_qc_manifest.csv"

QM = ROOT / "data/qm"

RECOVERY = QM / "msa_free/xtb_recovery"

OUT = ROOT / "artifacts/qm_global/opened_cycle_audit_v1"

# Operational screening thresholds, not covalent bond definitions.

CLOSED_NC = 1.6
OPENED_NC = 2.3
BORDERLINE_NC = 2.0

SUCCESS = "DOCUMENTED_PRODUCTION_SUCCESS"

MSA_LINEAR_SOURCES = {
    "EXACT_LINEAR_SELECTED",
    "HISTORICAL_AMD",
}

MSA_FALLBACK_SOURCES = {
    "msa_free_supported_fallback_v1",
    "msa_free_final4_fallback_v1",
    "msa_free_14325_alternatives_v1",
    "msa_free_516_alternatives_v1",
}

FULL_TORSION_GROUPS = {
    "SEVERE_SCREEN27",
    "SEVERE_PILOT",
    "AF3_TERMINAL3",
    "TERMINAL_RECOVERY_V2",
}

FULL_OTHER_REPAIR_GROUPS = {
    "CONTACT41",
    "OXT16574",
}


# ============================================================
# Helpers
# ============================================================

def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def read_json(path):
    return json.loads(path.read_text())


def sha(path):
    h = hashlib.sha256()

    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)

    return h.hexdigest()


def absolute(path):
    return ROOT / Path(path)


def relative(path):

    if not path:
        return ""

    path = absolute(path)

    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def truth(value):
    return str(value).strip().lower() == "true"


def write_csv(path, rows, fields):

    with path.open("x", newline="", encoding="utf-8") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            lineterminator="\n",
            extrasaction="ignore",
        )

        writer.writeheader()
        writer.writerows(rows)


def verify_global_audit():

    for line in (GLOBAL / "SHA256SUMS").read_text().splitlines():

        expected, name = line.split(maxsplit=1)

        path = GLOBAL / name.strip()

        need(
            path.is_file() and sha(path) == expected,
            f"Global audit checksum mismatch: {path}",
        )

    summary = read_json(GLOBAL / "summary.json")

    need(
        sha(AF3) == summary["af3_manifest_sha256"],
        "AF3 manifest checksum mismatch",
    )

    need(
        sha(full.MANIFEST)
        == summary["full_msa_manifest_sha256"],
        "Full-MSA manifest checksum mismatch",
    )

    return summary


# ============================================================
# Original AF3 geometry measurement
# ============================================================

def terminal_nc(path):

    path = absolute(path)

    if path.suffix.lower() == ".cif":
        structure = PDBxFile(str(path))
    else:
        structure = PDBFile(str(path))

    chains = list(structure.topology.chains())

    need(len(chains) == 1, f"Expected one chain: {path}")

    residues = list(chains[0].residues())

    need(len(residues) >= 2, f"Invalid residue count: {path}")

    first = [
        atom.index
        for atom in residues[0].atoms()
        if atom.name == "N"
    ]

    last = [
        atom.index
        for atom in residues[-1].atoms()
        if atom.name == "C"
    ]

    need(
        len(first) == 1 and len(last) == 1,
        f"Ambiguous terminal atom mapping: {path}",
    )

    coords = np.asarray(
        structure.positions.value_in_unit(unit.angstrom)
    )

    need(
        np.isfinite(coords).all(),
        f"Nonfinite coordinates: {path}",
    )

    return float(np.linalg.norm(
        coords[first[0]] - coords[last[0]]
    ))


# ============================================================
# Historical AF3 provenance
# ============================================================

def historical_hashes():

    records = defaultdict(set)
    references = defaultdict(set)

    for name in (
        "exact_terminal_overlap_batch_v1_manifest.csv",
        "amd_linear_overlap_batch_v1_manifest.csv",
    ):

        path = ART / name

        for row in read_csv(path):

            pid = row["peptide_id"].lower()

            expected = row.get("original_af3_sha256", "")

            if expected:
                records[pid].add(expected)

            references[pid].add(relative(path))

    return records, references


# ============================================================
# Recovery evidence collection
# ============================================================

def collect_msa_free_evidence(evidence, audit):

    candidates = []

    for row in evidence:

        pid = row["peptide_id"].lower()

        if audit[pid]["qm_production_cohort"] != "MSA_FREE":
            continue

        if audit[pid]["production_status"] != SUCCESS:
            continue

        if not truth(row["counted_as_production_success"]):
            continue

        source = row["source"]
        geometry = row["geometry_path"]

        if not geometry:
            continue

        item = {
            "peptide_id": pid,
            "cohort": "MSA_FREE",
            "source": source,
            "case_id": "",
            "recovery_reference": row["reference"],
            "optimized_geometry": geometry,
            "recorded_output_sha256": row["recorded_sha256"],
            "prepared_geometry": "",
            "prepared_geometry_sha256": "",
            "opening_evidence": "",
            "collection_error": "",
        }

        # Previously selected linear conformer recoveries.

        if source in MSA_LINEAR_SOURCES:

            item["opening_evidence"] = (
                "DOCUMENTED_SELECTED_LINEAR_RECOVERY"
            )

        # Individually generated linear conformers optimized
        # using the historical ORCA recovery workflow.

        elif (
            source == "HISTORICAL_ORCA"
            and "/conformer_recovery/" in geometry
            and "/orca_native_gfn2_alpb_v1/" in geometry
        ):

            precursor_manifest = (
                QM / "msa_free/conformer_recovery"
                / pid / "linear_v1/manifest.csv"
            )

            if not precursor_manifest.is_file():

                item["collection_error"] = (
                    "LINEAR_PRECURSOR_MANIFEST_MISSING"
                )

            else:

                item["opening_evidence"] = (
                    "DOCUMENTED_INDIVIDUAL_LINEAR_RECOVERY"
                )

                item["additional_reference"] = relative(
                    precursor_manifest
                )

        # Read the actual preparation method instead of
        # hardcoding individual unmodified peptide IDs.

        elif "three_unmodified" in geometry:

            prep_manifest = (
                QM / "msa_free/three_unmodified_repair_v1"
                / pid / "prepared_v1/manifest.csv"
            )

            if not prep_manifest.is_file():

                item["collection_error"] = (
                    "UNMODIFIED_PREPARATION_MANIFEST_MISSING"
                )

            else:

                rows = read_csv(prep_manifest)

                methods = {
                    r["method"]
                    for r in rows
                    if r["peptide_id"].lower() == pid
                }

                if methods == {"terminal_torsions"}:

                    item["opening_evidence"] = (
                        "DOCUMENTED_TERMINAL_TORSION_REPAIR"
                    )

                    item["additional_reference"] = relative(
                        prep_manifest
                    )

                elif methods == {"fresh_af3_hydrogens"}:

                    # Hydrogen reconstruction is not an
                    # artificial cycle-opening procedure.
                    continue

                else:

                    item["collection_error"] = (
                        "PREPARATION_METHOD_REVIEW"
                    )

        # Later fallback runs: require the selected recovery
        # to actually originate from a torsion-repaired input.

        elif source in MSA_FALLBACK_SOURCES:

            reference = absolute(row["reference"])

            if not reference.is_file():

                item["collection_error"] = (
                    "RECOVERY_REFERENCE_MISSING"
                )

            else:

                report = read_json(reference)

                source_xyz = str(report.get("source", ""))

                if (
                    "msa_free_terminal_clash_repair_v1"
                    not in source_xyz
                ):
                    continue

                path = absolute(source_xyz)

                expected = report.get("source_sha256", "")

                item["prepared_geometry"] = relative(path)

                item["prepared_geometry_sha256"] = expected

                if (
                    expected
                    and path.is_file()
                    and sha(path) == expected
                ):

                    item["opening_evidence"] = (
                        "HASH_VERIFIED_TORSION_REPAIRED_INPUT"
                    )

                else:

                    item["collection_error"] = (
                        "TORSION_SOURCE_HASH_REVIEW"
                    )

        else:
            continue

        candidates.append(item)

    return candidates


# ============================================================
# Full-MSA recovery evidence collection
# ============================================================

def collect_full_msa_evidence(audit):

    candidates = []

    for row in full.read_manifest():

        pid = row["peptide_id"].lower()

        if audit[pid]["production_status"] != SUCCESS:
            continue

        successful_cases = set(
            audit[pid]["successful_full_msa_cases"].split(";")
        )

        case_id = row["xtb_case_id"]

        if case_id not in successful_cases:
            continue

        group = row["source_group"]

        if group not in (
            FULL_TORSION_GROUPS | FULL_OTHER_REPAIR_GROUPS
        ):
            continue

        item = {
            "peptide_id": pid,
            "cohort": "FULL_MSA",
            "source": group,
            "case_id": case_id,
            "recovery_reference": relative(row["source_qc_report"]),
            "optimized_geometry": "",
            "recorded_output_sha256": "",
            "prepared_geometry": relative(row["pdb"]),
            "prepared_geometry_sha256": row["pdb_sha256"],
            "prepared_xyz_sha256": row["xyz_sha256"],
            "af3_path": row["af3_source_cif"],
            "expected_af3_sha256": row["af3_source_sha256"],
            "opening_evidence": "",
            "collection_error": "",
        }

        if group in FULL_TORSION_GROUPS:

            item["opening_evidence"] = (
                "DOCUMENTED_FULL_MSA_TORSION_RECOVERY"
            )

        # Verify that the selected terminal recovery really
        # used a nonempty set of torsion rotations.

        if group == "TERMINAL_RECOVERY_V2":

            path = (
                FULL / "terminal150_recovery_v2"
                / f"{pid}.json"
            )

            item["additional_reference"] = relative(path)

            if not path.is_file():

                item["collection_error"] = (
                    "TERMINAL_RECOVERY_REPORT_MISSING"
                )

            else:

                report = read_json(path)

                selected = [
                    a for a in report["attempts"]
                    if a["number"] == report["selected_attempt"]
                ]

                if (
                    len(selected) != 1
                    or not selected[0]["torsions"]
                    or report.get("recovered_xyz_sha256")
                    != row["xyz_sha256"]
                ):

                    item["opening_evidence"] = ""

                    item["collection_error"] = (
                        "TERMINAL_TORSION_PROVENANCE_REVIEW"
                    )

        candidates.append(item)

    return candidates


# ============================================================
# Evaluate an individual recovery record
# ============================================================

def evaluate(item, metadata, af3, hashes, hash_references):

    pid = item["peptide_id"]

    result = {
        **item,
        "original_af3_path": "",
        "original_af3_sha256": "",
        "historical_af3_sha256": "",
        "af3_hash_status": "",
        "historical_manifest_references": "",
        "original_nc_angstrom": "",
        "prepared_nc_angstrom": "",
        "recovery_reference_sha256": "",
        "additional_reference_sha256": "",
        "decision": "REVIEW",
        "reason": "",
        "borderline": False,
    }

    try:

        reference = absolute(item["recovery_reference"])

        need(
            reference.is_file(),
            f"Missing recovery reference: {reference}",
        )

        result["recovery_reference_sha256"] = sha(reference)

        additional = item.get("additional_reference", "")

        if additional:

            path = absolute(additional)

            need(path.is_file(), f"Missing reference: {path}")

            result["additional_reference_sha256"] = sha(path)

        if item["cohort"] == "FULL_MSA":

            path = absolute(item["af3_path"])

            expected = {item["expected_af3_sha256"]}

        else:

            # Use the original IBU production path rather than
            # the historical UBELIX path in the AF3 manifest.

            path = absolute(metadata[pid]["af3_model_cif"])

            expected = set(hashes.get(pid, set()))

            result["historical_manifest_references"] = ";".join(
                sorted(hash_references.get(pid, set()))
            )

        result["original_af3_path"] = str(path)

        need(path.is_file(), f"Missing AF3 structure: {path}")

        actual = sha(path)

        result["original_af3_sha256"] = actual

        result["historical_af3_sha256"] = ";".join(
            sorted(expected)
        )

        if expected:

            need(
                expected == {actual},
                f"Historical AF3 hash mismatch: {pid}",
            )

            result["af3_hash_status"] = "HASH_MATCH"

        else:

            result["af3_hash_status"] = (
                "PRODUCTION_MANIFEST_PATH_ONLY"
            )

        original_nc = terminal_nc(path)

        result["original_nc_angstrom"] = f"{original_nc:.6f}"

        result["borderline"] = (
            CLOSED_NC <= original_nc < BORDERLINE_NC
        )

        # Full-MSA: measure the actual prepared conformer.

        if item["cohort"] == "FULL_MSA":

            prepared = absolute(item["prepared_geometry"])

            need(
                sha(prepared) == item["prepared_geometry_sha256"],
                f"Prepared PDB hash mismatch: {pid}",
            )

            prepared_nc = terminal_nc(prepared)

            result["prepared_nc_angstrom"] = (
                f"{prepared_nc:.6f}"
            )

        else:

            prepared_nc = None

        # Retain terminal modification clashes that were not
        # already nearly closed in the original AF3 structure.

        if original_nc >= CLOSED_NC:

            result["decision"] = "RETAIN"

            result["reason"] = (
                "NO_SHORT_ORIGINAL_AF3_NC_BY_SCREENING_RULE"
            )

        elif truth(af3[pid]["has_other_intrachain_bond"]):

            result["reason"] = (
                "ANNOTATED_NON_DISULFIDE_CHEMISTRY_REVIEW"
            )

        elif item["collection_error"]:

            result["reason"] = item["collection_error"]

        elif not item["opening_evidence"]:

            result["reason"] = (
                "OPENING_PROVENANCE_NOT_ESTABLISHED"
            )

        elif (
            prepared_nc is not None
            and prepared_nc < OPENED_NC
        ):

            result["reason"] = (
                "PREPARED_STRUCTURE_NOT_SUFFICIENTLY_OPEN"
            )

        else:

            result["decision"] = "EXCLUDE"

            result["reason"] = (
                "SHORT_ORIGINAL_AF3_NC_WITH_DOCUMENTED_OPENING"
            )

    except Exception as exc:

        result["decision"] = "REVIEW"

        result["reason"] = (
            f"{type(exc).__name__}: {exc}"
        )

    return result


# ============================================================
# Aggregate decisions at unique peptide level
# ============================================================

def aggregate(records, audit):

    by_pid = defaultdict(list)

    for row in records:
        by_pid[row["peptide_id"]].append(row)

    decisions = []

    for pid, row in sorted(audit.items()):

        if row["production_status"] != SUCCESS:
            continue

        evidence = by_pid[pid]

        statuses = {
            r["decision"] for r in evidence
        }

        # Preserve uncertainty instead of silently resolving
        # conflicting recovery evidence.

        if "REVIEW" in statuses:

            decision = "REVIEW"

        elif statuses == {"EXCLUDE"}:

            decision = "EXCLUDE"

        elif "EXCLUDE" in statuses:

            decision = "REVIEW"

        else:

            decision = "RETAIN"

        if not evidence:

            reason = (
                "NO_TARGETED_OPENING_RECOVERY_EVIDENCE"
            )

        elif decision == "REVIEW" and len(statuses) > 1:

            reason = "MIXED_RECOVERY_EVIDENCE_REVIEW"

        else:

            reason = ";".join(sorted({
                r["reason"] for r in evidence
            }))

        distances = [
            float(r["original_nc_angstrom"])
            for r in evidence
            if r["original_nc_angstrom"] != ""
        ]

        decisions.append({
            "peptide_id": pid.upper(),
            "qm_production_cohort": row["qm_production_cohort"],
            "af3_screen_status": row["af3_screen_status"],
            "production_status": row["production_status"],
            "opening_recovery_evidence_records": len(evidence),
            "recovery_sources": ";".join(sorted({
                r["source"] for r in evidence
            })),
            "full_msa_cases": ";".join(sorted({
                r["case_id"]
                for r in evidence
                if r["case_id"]
            })),
            "original_af3_nc_min_angstrom": (
                f"{min(distances):.6f}"
                if distances else ""
            ),
            "borderline_nc_review": any(
                r["borderline"] for r in evidence
            ),
            "opened_cycle_decision": decision,
            "decision_reason": reason,
            "chemistry_qc_eligible": (
                "YES" if decision == "RETAIN" else "NO"
            ),
            "final_chemistry_release": "NOT_ASSIGNED",
            "dft_release": "NO",
        })

    return decisions


# ============================================================
# Main audit
# ============================================================

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--write",
        action="store_true",
        help="Write new immutable audit artifacts.",
    )

    args = parser.parse_args()

    global_summary = verify_global_audit()

    metadata = {
        pid.lower(): row
        for pid, row in old.get_metadata().items()
    }

    af3 = {
        r["dbaasp_id"].lower(): r
        for r in read_csv(AF3)
    }

    audit = {
        r["peptide_id"].lower(): r
        for r in read_csv(GLOBAL / "peptide_manifest.csv")
    }

    evidence = read_csv(GLOBAL / "production_evidence.csv")

    hashes, hash_references = historical_hashes()

    candidates = (
        collect_msa_free_evidence(evidence, audit)
        + collect_full_msa_evidence(audit)
    )

    print("RECOVERY_EVIDENCE_RECORDS:", len(candidates))

    print("UNIQUE_TARGETED_PEPTIDES:", len({
        r["peptide_id"] for r in candidates
    }))

    records = []

    for item in candidates:

        records.append(evaluate(
            item, metadata, af3, hashes, hash_references
        ))

    decisions = aggregate(records, audit)

    exclusions = [
        r for r in decisions
        if r["opened_cycle_decision"] == "EXCLUDE"
    ]

    retained = [
        r for r in decisions
        if r["opened_cycle_decision"] == "RETAIN"
    ]

    pending = [
        r for r in decisions
        if r["opened_cycle_decision"] == "REVIEW"
    ]

    success_count = global_summary["total_documented_success"]

    need(
        len(decisions) == success_count,
        "Global production population mismatch",
    )

    need(
        len({r["peptide_id"] for r in decisions}) == success_count,
        "Duplicate peptide decisions",
    )

    need(
        len(exclusions) + len(retained) + len(pending)
        == success_count,
        "Decision accounting mismatch",
    )

    cohorts = Counter(
        r["qm_production_cohort"] for r in exclusions
    )

    screen_retained = sum(
        r["af3_screen_status"] == "SCREEN_PASS"
        for r in retained
    )

    print("\n===== EXCLUDED PEPTIDES =====")

    for row in exclusions:

        print(
            row["peptide_id"],
            row["qm_production_cohort"],
            row["recovery_sources"],
            row["original_af3_nc_min_angstrom"],
            row["decision_reason"],
            sep=" | ",
        )

    print("\n===== RETAINED TARGETED RECOVERY PEPTIDES =====")

    for row in retained:

        if row["opening_recovery_evidence_records"]:

            print(
                row["peptide_id"],
                row["recovery_sources"],
                row["original_af3_nc_min_angstrom"],
                f"BORDERLINE={row['borderline_nc_review']}",
                sep=" | ",
            )

    print("\n===== UNRESOLVED REVIEW =====")

    for row in pending:

        print(
            row["peptide_id"],
            row["decision_reason"],
            sep=" | ",
        )

    summary = {
        "audit_version": "opened_cycle_audit_v1",

        "original_nc_threshold_angstrom": CLOSED_NC,
        "minimum_prepared_nc_angstrom": OPENED_NC,
        "borderline_nc_upper_angstrom": BORDERLINE_NC,

        "production_success": success_count,

        "recovery_evidence_records": len(records),

        "unique_targeted_peptides": len({
            r["peptide_id"] for r in records
        }),

        "excluded_msa_free": cohorts["MSA_FREE"],
        "excluded_full_msa": cohorts["FULL_MSA"],
        "total_excluded": len(exclusions),

        "manual_review": len(pending),

        "chemistry_qc_population": len(retained),
        "screen_pass_qc_population": screen_retained,

        "retained_borderline_peptides": [
            r["peptide_id"]
            for r in retained
            if r["borderline_nc_review"]
        ],

        "global_audit_summary_sha256": sha(
            GLOBAL / "summary.json"
        ),

        "global_peptide_manifest_sha256": sha(
            GLOBAL / "peptide_manifest.csv"
        ),

        "global_production_evidence_sha256": sha(
            GLOBAL / "production_evidence.csv"
        ),

        "af3_manifest_sha256": sha(AF3),

        "audit_script_sha256": sha(Path(__file__)),

        "final_chemistry_release": False,
        "dft_release": False,

        "limitations": [
            "Short terminal distance is a geometric screening criterion.",
            "Only identified documented opening recovery routes are evaluated.",
            "Absence of opening evidence is not independent structural QC.",
            "Historical AF3 hashes are not available for all MSA-free cases.",
            "Prepared terminal distances are explicitly measured for Full-MSA.",
        ],
    }

    # Previous read-only audit results are comparison values,
    # not selection criteria.

    previous = {
        "excluded_msa_free": 72,
        "excluded_full_msa": 34,
        "total_excluded": 106,
        "chemistry_qc_population": 9512,
        "screen_pass_qc_population": 9319,
    }

    differences = {
        key: {
            "previous": value,
            "observed": summary[key],
        }
        for key, value in previous.items()
        if summary[key] != value
    }

    summary["previous_audit_matches"] = not differences

    summary["previous_audit_differences"] = differences

    print("\n===== GLOBAL OPENED-CYCLE ACCOUNTING =====")

    print(json.dumps(summary, indent=2))

    if not args.write:

        print("\nDRY_RUN_COMPLETE")
        print("NO_FILES_MODIFIED")
        return

    need(
        not pending,
        "Unresolved review cases: inspect dry run before freezing.",
    )

    need(
        not OUT.exists(),
        f"Refusing to overwrite existing audit: {OUT}",
    )

    OUT.mkdir(parents=True, exist_ok=False)

    evidence_fields = sorted({
        key
        for row in records
        for key in row
    })

    decision_fields = list(decisions[0])

    write_csv(
        OUT / "recovery_evidence.csv",
        records,
        evidence_fields,
    )

    write_csv(
        OUT / "peptide_decisions.csv",
        decisions,
        decision_fields,
    )

    write_csv(
        OUT / "exclusions.csv",
        exclusions,
        decision_fields,
    )

    write_csv(
        OUT / "qc_population.csv",
        retained,
        decision_fields,
    )

    with (OUT / "summary.json").open("x") as f:

        json.dump(summary, f, indent=2)
        f.write("\n")

    with (OUT / "SHA256SUMS").open("x") as f:

        for path in sorted(OUT.iterdir()):

            if path.name != "SHA256SUMS":

                f.write(f"{sha(path)}  {path.name}\n")

    print("\nOPENED_CYCLE_AUDIT_COMPLETE")
    print("OUTPUT:", OUT)
    print("NO_ORIGINAL_QM_FILES_MODIFIED")
    print("NO_FINAL_CHEMISTRY_RELEASE")


if __name__ == "__main__":
    main()
