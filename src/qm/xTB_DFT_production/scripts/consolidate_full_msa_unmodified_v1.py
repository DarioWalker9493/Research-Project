#!/usr/bin/env python3
"""Consolidate Full-MSA unmodified QC: 1022 peptides.

One row per peptide. All validated conformers retained.
No conformer selected. No xTB release.
Never modifies source structures or frozen reports.
"""

import argparse
import csv
import hashlib
import json
import os
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import prepare_full_msa_unmodified_v1 as prep

ROOT = Path(__file__).resolve().parents[4]
ART = ROOT / "artifacts/qm_full_msa"
DATA = ROOT / "data/qm/full_msa"

PROVENANCE = ART / "full_msa_unmodified_clash_provenance_v1.csv"
PROVENANCE_SHA = (
    "1cfc4fe629e12a30edc8630ba5872acb5bbfe38f"
    "96e55d5087e12e77d7d6d2c8"
)

REPORTS = {
    "ORIGINAL_942": (
        "full_msa_unmodified_independent_qc_v1.csv",
        "a0d68f4e26308c50b874ff80b28548ef65c3a4e022461d7c08b938ea675647e7",
        942, 942,
        "PENDING_FULL_CHEMISTRY_QC",
    ),
    "SEVERE_PILOT": (
        "full_msa_severe_relaxed_independent_qc_v2.csv",
        "cbb3a909fda08f22ac61ac3823a3eb58522deabae058af37d9474e672b702d9d",
        9, 3,
        "STRUCTURE_REVIEW",
    ),
    "SEVERE_SCREEN27": (
        "full_msa_screen27_relaxed_independent_qc_v1.csv",
        "8103a3d6e2716acc835ef9e885aa382ef57bfa362bd539f3f40d07b968eb3aad",
        81, 27,
        "STRUCTURE_REVIEW",
    ),
    "AF3_TERMINAL3": (
        "full_msa_af3_terminal3_independent_qc_v1.csv",
        "8449e6cfc10cd7fafb59a0b80c93c8d24138a2ebc3594d71977135e180801aea",
        9, 3,
        "STRUCTURE_REVIEW",
    ),
    "CONTACT41": (
        "full_msa_contact41_relaxed_independent_qc_v1.csv",
        "9240ba2a9015fb85f45e53c4b7a67321a2a93e7fb2d0dd5517e7e248f2e42333",
        41, 41,
        "CONTACT_REVIEW",
    ),
    "OXT16574": (
        "full_msa_oxt16574_independent_qc_v1.csv",
        "4088766d2218c66196cfe27adc435e71f6db6fb8e59eb00b4dfabeea127a76ca",
        1, 1,
        "TERMINAL_OXT_REVIEW",
    ),
}

DIRS = {
    "ORIGINAL_942": DATA / "unmodified_disulfide_prepared_v1",
    "SEVERE_PILOT": DATA / "unmodified_disulfide_recovery_relaxed_pilot_v1",
    "SEVERE_SCREEN27": DATA / "unmodified_disulfide_recovery_screen27_relaxed_v1",
    "AF3_TERMINAL3": DATA / "unmodified_disulfide_recovery_af3_terminal3_relaxed_v1",
    "CONTACT41": DATA / "unmodified_disulfide_contact41_relaxed_v1",
    "OXT16574": DATA / "unmodified_disulfide_recovery_oxt16574_relaxed_v1",
}

HOLD_IDS = {
    "DBAASPR_4111",
    "DBAASPR_8050",
    "DBAASPS_1580",
    "DBAASPS_24207",
    "DBAASPS_4296",
}

REVIEW_IDS = {
    "DBAASPR_1669",
    "DBAASPR_1673",
    "DBAASPR_3719",
    "DBAASPR_3721",
    "DBAASPS_5855",
}

OUT = ART / "full_msa_unmodified_consolidated_qc_v1.csv"

FIELDS = [
    "task_id",
    "peptide_id",
    "sequence_length",
    "original_review_status",
    "source_group",
    "chemistry_qc_status",
    "preparation_qc_status",
    "consolidated_status",
    "validated_candidate_count",
    "candidate_selection_status",
    "single_validated_xyz",
    "validated_candidates_json",
    "qc_report",
    "qc_report_sha256",
    "original_af3_cif",
    "xtb_release",
    "note",
]


def need(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    need(path.is_file(), f"Missing file: {path}")
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def relative(path):
    return str(path.relative_to(ROOT))


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def verify_file(path, expected):
    need(
        digest(path) == expected,
        f"SHA256 mismatch: {path}",
    )


def load_qc_reports():
    grouped = {}
    assignments = {}

    for label, (filename, expected_sha, nrows,
                nunique, origin) in REPORTS.items():

        path = ART / filename
        checksum = path.with_suffix(".sha256")

        verify_file(path, expected_sha)

        need(
            checksum.is_file(),
            f"Missing SHA256 sidecar: {checksum}",
        )

        parts = checksum.read_text().strip().split()
        need(
            len(parts) == 2
            and parts[0] == expected_sha
            and parts[1] == filename,
            f"Invalid SHA256 sidecar: {filename}",
        )

        rows = read_csv(path)
        groups = defaultdict(list)

        for record in rows:
            pid = record["peptide_id"].upper()
            task = int(record["task_id"])

            chemistry = record.get(
                "independent_chemistry_qc",
                record.get("independent_qc_status"),
            )

            need(
                chemistry == "PASS",
                f"Unexpected chemistry status: {label} {pid}",
            )
            need(
                record.get("xtb_release", "NO") == "NO",
                f"Unexpected xTB release: {pid}",
            )

            groups[(task, pid)].append(record)

        need(
            len(rows) == nrows
            and len(groups) == nunique,
            f"QC cohort mismatch: {label}",
        )

        for key, records in groups.items():
            need(
                key not in assignments,
                f"Peptide occurs in multiple reports: {key}",
            )
            assignments[key] = label

            if label in (
                "SEVERE_PILOT",
                "SEVERE_SCREEN27",
                "AF3_TERMINAL3",
            ):
                need(
                    len(records) == 3
                    and {r["candidate"] for r in records}
                    == {
                        "candidate_01",
                        "candidate_02",
                        "candidate_03",
                    },
                    f"Candidate count/identity mismatch: {key}",
                )
            else:
                need(
                    len(records) == 1,
                    f"Unexpected duplicate: {key}",
                )

        grouped[label] = groups

        print(
            f"REPORT_PASS {label} "
            f"ROWS={len(rows)} PEPTIDES={len(groups)}",
            flush=True,
        )

    return grouped, assignments


def candidate_inventory(label, task, pid, records, cif):
    """Validate actual structure files against their QC reports."""

    inventory = []

    for record in sorted(
        records, key=lambda r: r.get("candidate", "")
    ):
        candidate = record.get("candidate", "")

        folder = DIRS[label] / pid.lower()

        if candidate:
            folder = folder / candidate

        if label == "ORIGINAL_942":
            pdb = folder / "input.pdb"
            xyz = folder / "input.xyz"
        else:
            pdb = folder / "relaxed.pdb"
            xyz = folder / "relaxed.xyz"

        meta_path = folder / "metadata.json"
        need(
            meta_path.is_file(),
            f"Metadata missing: {meta_path}",
        )

        metadata = json.loads(meta_path.read_text())

        need(
            metadata["peptide_id"].upper() == pid,
            f"Metadata peptide mismatch: {pid}",
        )

        if "task_id" in metadata:
            need(
                int(metadata["task_id"]) == task,
                f"Metadata task mismatch: {pid}",
            )

        if "prepare_task_id" in metadata:
            need(
                int(metadata["prepare_task_id"]) == task,
                f"Preparation task mismatch: {pid}",
            )

        if "xtb_release" in metadata:
            need(
                metadata["xtb_release"] is False,
                f"Unexpected xTB release: {pid}",
            )

        if label == "ORIGINAL_942":
            need(
                metadata["status"] == "PREPARATION_QC_PASS",
                f"Prepared input status mismatch: {pid}",
            )
            pdb_sha = metadata["input_pdb_sha256"]
            xyz_sha = metadata["input_xyz_sha256"]
        else:
            need(
                metadata["relaxation_status"] in (
                    "RELAXATION_SCREEN_PASS",
                    "RELAXATION_REVIEW",
                ),
                f"Unexpected relaxation status: {pid}",
            )
            pdb_sha = metadata["relaxed_pdb_sha256"]
            xyz_sha = metadata["relaxed_xyz_sha256"]

        verify_file(pdb, pdb_sha)
        verify_file(xyz, xyz_sha)

        # Cross-check structure checksum in the independent QC.
        if record.get("relaxed_pdb_sha256"):
            need(
                record["relaxed_pdb_sha256"] == pdb_sha,
                f"QC PDB checksum mismatch: {pid}",
            )

        if record.get("relaxed_xyz_sha256"):
            need(
                record["relaxed_xyz_sha256"] == xyz_sha,
                f"QC XYZ checksum mismatch: {pid}",
            )

        if label == "ORIGINAL_942":
            verify_file(
                cif, metadata["source_cif_sha256"]
            )

        inventory.append({
            "candidate": candidate or "single",
            "pdb": relative(pdb),
            "xyz": relative(xyz),
            "pdb_sha256": pdb_sha,
            "xyz_sha256": xyz_sha,
        })

    return inventory


def consolidate():
    verify_file(PROVENANCE, PROVENANCE_SHA)

    provenance = read_csv(PROVENANCE)
    manifest = prep.read_manifest()

    need(
        len(provenance) == len(manifest) == 1022,
        "Manifest/provenance size mismatch",
    )

    source_counts = Counter(
        r["review_status"] for r in provenance
    )

    need(
        source_counts == {
            "PENDING_FULL_CHEMISTRY_QC": 942,
            "STRUCTURE_REVIEW": 38,
            "CONTACT_REVIEW": 41,
            "TERMINAL_OXT_REVIEW": 1,
        },
        "Frozen source-category counts mismatch",
    )

    reports, assignments = load_qc_reports()
    result = []
    counts = Counter()
    review_ids = set()
    hold_ids = set()
    visited = set()

    for task, (row, prov) in enumerate(
        zip(manifest, provenance)
    ):
        pid = row["peptide_id"].upper()
        sequence = row["sequence"].upper()

        need(
            int(prov["task_id"]) == task
            and prov["peptide_id"].upper() == pid,
            f"Manifest/provenance alignment failed: {task}",
        )

        key = (task, pid)
        need(key not in visited, "Duplicate manifest entry")
        visited.add(key)

        source_group = assignments.get(key)
        origin = prov["review_status"]
        cif = Path(row["canonical_ibu_cif"])

        if source_group is None:
            need(
                pid in HOLD_IDS
                and origin == "STRUCTURE_REVIEW",
                f"Unexplained missing QC: {pid}",
            )

            hold_ids.add(pid)
            inventory = []
            chemistry = "HOLD"
            preparation = "HOLD"
            status = "HOLD_SEVERE_STRUCTURE"
            source_group = "SEVERE_UNRESOLVED"
            qc_name = ""
            qc_sha = ""
            note = "No validated torsion-grid recovery"

        else:
            records = reports[source_group][key]
            expected_origin = REPORTS[source_group][4]

            need(
                origin == expected_origin,
                f"QC/source category mismatch: {pid}",
            )

            inventory = candidate_inventory(
                source_group, task, pid, records, cif
            )

            chemistry = "PASS"

            prep_values = {
                r.get("preparation_qc_status", "PASS")
                for r in records
            }

            need(
                len(prep_values) == 1,
                f"Conflicting candidate prep statuses: {pid}",
            )

            detailed_prep = prep_values.pop()

            if detailed_prep == "PASS":
                preparation = "PASS"
                status = "FULL_PREPARATION_PASS"
                note = ""
            else:
                need(
                    detailed_prep in (
                        "REVIEW_DISPLACEMENT",
                        "REVIEW_SG_DISPLACEMENT",
                    ),
                    f"Unknown preparation review: {pid}",
                )
                preparation = detailed_prep
                status = "CHEMISTRY_PASS_PREP_REVIEW"
                review_ids.add(pid)
                note = detailed_prep

            qc_name = REPORTS[source_group][0]
            qc_sha = REPORTS[source_group][1]

        counts[status] += 1

        if len(inventory) == 3:
            selection = "NOT_SELECTED_THREE_VALIDATED"
            single_xyz = ""
        elif len(inventory) == 1:
            selection = "SINGLE_VALIDATED_STRUCTURE"
            single_xyz = inventory[0]["xyz"]
        else:
            selection = "NO_VALIDATED_STRUCTURE"
            single_xyz = ""

        result.append({
            "task_id": task,
            "peptide_id": pid,
            "sequence_length": len(sequence),
            "original_review_status": origin,
            "source_group": source_group,
            "chemistry_qc_status": chemistry,
            "preparation_qc_status": preparation,
            "consolidated_status": status,
            "validated_candidate_count": len(inventory),
            "candidate_selection_status": selection,
            "single_validated_xyz": single_xyz,
            "validated_candidates_json": json.dumps(
                inventory, separators=(",", ":")
            ),
            "qc_report": (
                f"artifacts/qm_full_msa/{qc_name}"
                if qc_name else ""
            ),
            "qc_report_sha256": qc_sha,
            "original_af3_cif": str(cif),
            "xtb_release": "NO",
            "note": note,
        })

    need(
        len(assignments) == 1017
        and len(visited) == 1022
        and len(result) == 1022,
        "Consolidated membership mismatch",
    )

    need(
        hold_ids == HOLD_IDS,
        f"Severe hold IDs mismatch: {hold_ids ^ HOLD_IDS}",
    )

    need(
        review_ids == REVIEW_IDS,
        f"Preparation review IDs mismatch: {review_ids ^ REVIEW_IDS}",
    )

    need(
        counts == {
            "FULL_PREPARATION_PASS": 1012,
            "CHEMISTRY_PASS_PREP_REVIEW": 5,
            "HOLD_SEVERE_STRUCTURE": 5,
        },
        f"Unexpected final counts: {counts}",
    )

    grouped_counts = Counter(
        r["source_group"] for r in result
    )

    need(
        grouped_counts == {
            "ORIGINAL_942": 942,
            "SEVERE_PILOT": 3,
            "SEVERE_SCREEN27": 27,
            "AF3_TERMINAL3": 3,
            "CONTACT41": 41,
            "OXT16574": 1,
            "SEVERE_UNRESOLVED": 5,
        },
        f"Unexpected source groups: {grouped_counts}",
    )

    return result, counts


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    rows, counts = consolidate()

    print("\n=== FULL-MSA UNMODIFIED CONSOLIDATION ===")
    print("COHORT:", len(rows))
    print("CHEMISTRY_PASS:", 1017)
    print(
        "FULL_PREPARATION_PASS:",
        counts["FULL_PREPARATION_PASS"]
    )
    print(
        "PREPARATION_REVIEW:",
        counts["CHEMISTRY_PASS_PREP_REVIEW"]
    )
    print(
        "SEVERE_HOLD:",
        counts["HOLD_SEVERE_STRUCTURE"]
    )

    if args.write:
        checksum = OUT.with_suffix(".sha256")

        need(
            not OUT.exists() and not checksum.exists(),
            "Consolidated report already exists",
        )

        OUT.parent.mkdir(parents=True, exist_ok=True)

        with tempfile.TemporaryDirectory(
            dir=OUT.parent, prefix=".fullmsa_cons_"
        ) as tmp:
            temp = Path(tmp)
            csv_tmp = temp / OUT.name
            sha_tmp = temp / checksum.name

            with csv_tmp.open(
                "x", newline="", encoding="utf-8"
            ) as f:
                writer = csv.DictWriter(
                    f, fieldnames=FIELDS, lineterminator="\n"
                )
                writer.writeheader()
                writer.writerows(rows)

            report_sha = digest(csv_tmp)

            sha_tmp.write_text(
                f"{report_sha}  {OUT.name}\n"
            )

            # Hard-link creation refuses to overwrite.
            os.link(csv_tmp, OUT)
            os.link(sha_tmp, checksum)

        print("REPORT:", OUT)
        print("SHA256:", digest(OUT))
    else:
        print("PREVIEW_ONLY")

    print("NO_CANDIDATE_AUTO_SELECTION")
    print("SOURCE_REPORTS_UNCHANGED")
    print("ORIGINAL_STRUCTURES_UNCHANGED")
    print("XTB_RELEASE_NO")
    print("FULL_MSA_UNMODIFIED_CONSOLIDATION_PASS")


if __name__ == "__main__":
    main()
