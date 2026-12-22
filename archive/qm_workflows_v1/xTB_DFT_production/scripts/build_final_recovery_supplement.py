#!/usr/bin/env python3

"""Build the final xTB recovery documentation and provenance registers.

Historical recovery manifests and frozen audits remain unchanged.
Local calculation results are read for documentation only.
"""

import csv
import hashlib
import json
import tempfile

from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]

FULL = ROOT / "artifacts/qm_full_msa"
MSA = ROOT / "artifacts/qm_xtb_recovery_20261009"
GLOBAL = ROOT / "artifacts/qm_global"

QM = ROOT / "data/qm/full_msa"

DEST = (
    ROOT
    / "docs/supplements/qm_full_msa_recovery_20261208"
)

SOURCE_HASHES = {}


# ============================================================
# General utilities
# ============================================================

def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()

    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)

    return h.hexdigest()


def rel(path):
    return str(path.relative_to(ROOT))


def register_source(path):
    need(path.is_file(), f"Missing source: {path}")

    digest = sha(path)
    SOURCE_HASHES[rel(path)] = digest

    return digest


def read_csv(path):
    register_source(path)

    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read_json(path):
    register_source(path)

    return json.loads(path.read_text(encoding="utf-8"))


def pid(row):
    return row["peptide_id"].strip().upper()


def truth(value):
    return str(value).strip().lower() in {
        "true", "yes", "1"
    }


def compact(value):
    return json.dumps(
        value,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
    )


def index(rows):
    result = {pid(row): row for row in rows}

    need(
        len(result) == len(rows),
        "Duplicate peptide identifiers in unique-peptide manifest",
    )

    return result


def group(rows, key):
    result = defaultdict(list)

    for row in rows:
        result[key(row)].append(row)

    return result


def write_csv(path, rows):
    need(bool(rows), f"Empty output: {path}")

    fields = list(
        dict.fromkeys(
            key
            for row in rows
            for key in row
        )
    )

    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def verify_manifest(path):
    checksum = path.with_suffix(".sha256")

    if checksum.is_file():
        register_source(checksum)

        expected = checksum.read_text().split()[0]

        need(
            sha(path) == expected,
            f"Manifest checksum mismatch: {path}",
        )


def verify_checksum_directory(folder):
    checksum = folder / "SHA256SUMS"

    register_source(checksum)

    for line in checksum.read_text().splitlines():

        if not line.strip():
            continue

        expected, filename = line.split(maxsplit=1)

        path = folder / filename.lstrip("*")

        need(
            register_source(path) == expected,
            f"Frozen audit checksum mismatch: {path}",
        )


# ============================================================
# Frozen source records
# ============================================================

for name in (
    "global_audit_v1",
    "opened_cycle_audit_v1",
    "global_qc_v1",
    "final_xtb_release_v1",
):
    verify_checksum_directory(GLOBAL / name)


audit = read_json(
    GLOBAL / "global_audit_v1/summary.json"
)

population = index(
    read_csv(GLOBAL / "global_audit_v1/peptide_manifest.csv")
)

evidence = read_csv(
    GLOBAL / "global_audit_v1/production_evidence.csv"
)

opened = index(
    read_csv(
        GLOBAL / "opened_cycle_audit_v1/peptide_decisions.csv"
    )
)

peptide_qc = index(
    read_csv(GLOBAL / "global_qc_v1/peptide_qc.csv")
)

candidate_qc = read_csv(
    GLOBAL / "global_qc_v1/candidate_qc.csv"
)

release = index(
    read_csv(
        GLOBAL / "final_xtb_release_v1/manifest.csv"
    )
)

release_summary = read_json(
    GLOBAL / "final_xtb_release_v1/summary.json"
)

need(len(population) == 10354, "Original population changed")
need(len(peptide_qc) == 9512, "Global QC population changed")
need(len(candidate_qc) == 9533, "Global QC candidates changed")
need(len(release) == 8982, "Final release population changed")

evidence_by_pid = group(evidence, pid)

qc_by_case = group(
    [
        row for row in candidate_qc
        if row.get("case_id")
    ],
    lambda row: row["case_id"],
)


def final_decision(peptide):
    base = population[peptide]
    op = opened.get(peptide, {})
    qc = peptide_qc.get(peptide, {})
    final = release.get(peptide, {})

    return {
        "af3_screen_status": base["af3_screen_status"],
        "production_status": base["production_status"],
        "opened_cycle_decision": op.get(
            "opened_cycle_decision", ""
        ),
        "opened_cycle_reason": op.get(
            "decision_reason", ""
        ),
        "global_chemistry_qc": qc.get("status", ""),
        "global_passing_candidates": qc.get(
            "passing_candidates", ""
        ),
        "global_review_candidates": qc.get(
            "review_candidates", ""
        ),
        "final_xtb_release": (
            "YES" if final else "NO"
        ),
        "explicit_stereochemistry_hold": (
            peptide in release_summary[
                "unspecified_stereochemistry_hold"
            ]
        ),
        "final_case_id": final.get("case_id", ""),
        "final_geometry": final.get("dataset_geometry", ""),
        "final_geometry_sha256": final.get(
            "geometry_sha256", ""
        ),
        "final_selection_rule": final.get(
            "selection_rule", ""
        ),
        "final_provenance": final.get(
            "provenance_status", ""
        ),
        "final_dft_release": final.get(
            "dft_release", "NO"
        ),
    }


# ============================================================
# 1. MSA-free recovery completion
# ============================================================

remaining = read_csv(
    MSA / "msa_free_remaining_recovery_v1.csv"
)

need(
    len(remaining) == 141,
    "Historical remaining MSA-free population changed",
)

remaining_ids = {pid(row) for row in remaining}

need(len(remaining_ids) == 141, "Duplicate remaining MSA IDs")

msa_register = []

for row in remaining:

    peptide = pid(row)

    need(
        peptide in population,
        f"Missing MSA-free peptide: {peptide}",
    )

    base = population[peptide]

    need(
        base["qm_production_cohort"] == "MSA_FREE",
        f"Unexpected MSA-free cohort: {peptide}",
    )

    msa_register.append({
        "peptide_id": peptide,
        "historical_recovery_group": row["group"],
        "sequence": row["sequence"],
        "historical_chemistry_status": row["chemistry_status"],
        "historical_failure": row["original_xtb_failure"],
        "historical_geometry_issue": row["geometry_issue"],
        "historical_recovery_plan": row["planned_recovery"],
        "historical_recovery_status": row["recovery_status"],
        "historical_record_json": compact(row),
        "production_success_sources": base["success_sources"],
        **final_decision(peptide),
    })


msa_evidence = [
    row for row in evidence
    if pid(row) in remaining_ids
]

msa_success = sum(
    row["production_status"] == "DOCUMENTED_PRODUCTION_SUCCESS"
    for row in msa_register
)

need(
    msa_success == 101,
    f"Additional MSA-free successes changed: {msa_success}",
)

msa_groups = defaultdict(Counter)

for row in msa_register:

    counts = msa_groups[row["historical_recovery_group"]]

    counts["population"] += 1

    if row["production_status"] == "DOCUMENTED_PRODUCTION_SUCCESS":
        counts["production_success"] += 1
    else:
        counts["production_remaining"] += 1

    if row["final_xtb_release"] == "YES":
        counts["final_release"] += 1


# ============================================================
# 2. Exotic chemistry documentation
# ============================================================

exotic = read_json(
    MSA / "exotic41_xtb_final_qc_v1.json"
)

exotic43 = read_json(
    MSA / "exotic43_chemistry_audit_v1.json"
)

metals = read_csv(
    MSA / "exotic41_metal_exclusions_v1.csv"
)

exotic6 = read_json(
    MSA / "exotic6_terminal_independent_qc_v2.json"
)

rotation = read_json(
    MSA / "exotic6_obzl_rotation_audit_v1.json"
)

exotic_history = []

for section in (
    "original_audit",
    "recovery_audit",
    "selected",
):

    for row in exotic[section]:

        peptide = pid(row)
        final = release.get(peptide, {})

        exotic_history.append({
            "peptide_id": peptide,
            "audit_section": section,
            "variant": row.get("variant", ""),
            "source": row.get("source", ""),
            "historical_status": row.get("status", ""),
            "energy_Eh": row.get("energy_Eh", ""),
            "optimized_sha256": row.get("optimized_sha256", ""),
            "reference_family": row.get("reference_family", ""),
            "final_xtb_release": "YES" if final else "NO",
            "matches_final_geometry": bool(
                final
                and row.get("optimized_sha256")
                and row["optimized_sha256"]
                == final.get("geometry_sha256")
            ),
            "historical_record_json": compact(row),
        })


# ============================================================
# 3. Full-MSA preparation and candidate inventory
# ============================================================

inventory_path = (
    FULL / "full_msa_combined_input_inventory_v1.csv"
)

candidate_path = (
    FULL / "full_msa_xtb_candidate_manifest_v1.csv"
)

verify_manifest(inventory_path)
verify_manifest(candidate_path)

inventory = index(read_csv(inventory_path))

candidates = read_csv(candidate_path)

case_map = {
    row["xtb_case_id"]: row
    for row in candidates
}

need(len(inventory) == 1172, "Preparation inventory changed")
need(len(case_map) == 1225, "Production candidate count changed")

cases_by_pid = group(candidates, pid)

need(len(cases_by_pid) == 1161, "Full-MSA production population changed")

need(
    Counter(
        len(rows) for rows in cases_by_pid.values()
    ) == {1: 1129, 3: 32},
    "Multiconformer population changed",
)

full_ids = {
    peptide
    for peptide, row in population.items()
    if row["af3_group"] == "disulfide"
}

need(
    len(full_ids) == 1482,
    f"Original Full-MSA cohort mismatch: {len(full_ids)}",
)

need(
    set(inventory) <= full_ids,
    "Preparation inventory outside original Full-MSA scope",
)

need(
    set(cases_by_pid) <= set(inventory),
    "Candidate outside preparation inventory",
)


# ============================================================
# 4. Full-MSA recovery stages
# ============================================================

stages = [
    (
        "ORIGINAL_XTB",
        "xtb/gfn2_alpb_water_candidates_v1",
        None,
        "Standalone GFN2-xTB, ALPB water, tight optimization",
    ),
    (
        "ORIGINAL_ORCA",
        "orca_native/gfn2_alpb_water_candidates_v1",
        None,
        "ORCA Native-GFN2-xTB, ALPB water, TightOpt",
    ),
    (
        "V1",
        "orca_native/gfn2_alpb_water_recovery_v1",
        "full_msa_orca_native_recovery_v1.csv",
        "Restart from available optimized or trajectory geometry",
    ),
    (
        "V2",
        "orca_native/gfn2_alpb_water_recovery_v2",
        "full_msa_orca_native_recovery_v2.csv",
        "Continuation of interrupted TightOpt jobs",
    ),
    (
        "V3",
        "orca_native/gfn2_alpb_water_scf_recovery_v3",
        "full_msa_orca_scf_recovery_v3.csv",
        "VerySlowConv, modified xTB mixer and extended SCF",
    ),
    (
        "V4",
        "orca_native/gfn2_alpb_water_geometry_recovery_v4",
        "full_msa_orca_geometry_recovery_v4.csv",
        "Cartesian TightOpt recovery",
    ),
    (
        "V5",
        "xtb/gfn2_alpb_water_scf_recovery_v5",
        "full_msa_xtb_scf_recovery_v5.csv",
        "Standalone GFN2-xTB SCF recovery",
    ),
    (
        "V6.1",
        "orca_native/gfn2_alpb_water_recovery_v6_1",
        "full_msa_orca_recovery_v6_1.csv",
        "Targeted geometric restart",
    ),
    (
        "V6.2",
        "orca_native/gfn2_alpb_water_recovery_v6_2",
        "full_msa_orca_recovery_v6_2.csv",
        "ORCA SCF warmstart and targeted recovery",
    ),
    (
        "V6.3",
        "xtb/gfn0_gfn2_recovery_v6_3",
        "full_msa_xtb_gfn0_recovery_v6_3.csv",
        "GFN0 preoptimization followed by GFN2 recovery",
    ),
    (
        "V6.4",
        "xtb/gfnff_gfn2_recovery_v6_4",
        "full_msa_xtb_gfnff_recovery_v6_4.csv",
        "GFN-FF preoptimization followed by GFN2 recovery",
    ),
    (
        "V7.1",
        "orca_native/gfnff_native_gfn2_recovery_v7_1",
        "full_msa_orca_gfnff_recovery_v7_1.csv",
        "GFN-FF geometry, ORCA LooseOpt and TightOpt",
    ),
    (
        "V7.1.1",
        "orca_native/gfnff_fire_orca_looseopt_v7_1_1",
        "full_msa_orca_gfnff_recovery_v7_1_1.csv",
        "GFN-FF FIRE followed by ORCA LooseOpt",
    ),
    (
        "V7.2",
        "orca_native/gfn2_looseopt_recovery_v7_2",
        "full_msa_orca_recovery_v7_2.csv",
        "Direct LooseOpt, FIRE recovery and FIRE resume",
    ),
]

version_summary = {
    row["version"]: row
    for row in audit["full_msa_version_summary"]
}

need(
    set(version_summary) == {
        version for _, version, _, _ in stages
    },
    "Frozen production stages changed",
)

full_evidence = [
    row for row in evidence
    if row.get("case_id") in case_map
]

for row in full_evidence:
    need(
        pid(row) == pid(case_map[row["case_id"]]),
        f"Evidence identity mismatch: {row['case_id']}",
    )

success_evidence = group(
    [
        row for row in full_evidence
        if truth(row.get("counted_as_production_success"))
    ],
    lambda row: (row["source"], row["case_id"]),
)

history = []
stage_results = []
successful_cases = set()

for stage, version, manifest_name, method in stages:

    path = (
        FULL / manifest_name
        if manifest_name
        else candidate_path
    )

    verify_manifest(path)

    rows = (
        read_csv(path)
        if manifest_name
        else candidates
    )

    stage_cases = {}
    local_statuses = Counter()

    for row in rows:

        case = row.get("case_id") or row["xtb_case_id"]

        need(case in case_map, f"Unknown case: {case}")

        need(
            pid(row) == pid(case_map[case]),
            f"Manifest identity mismatch: {case}",
        )

        need(
            case not in stage_cases,
            f"Duplicate stage case: {stage}, {case}",
        )

        stage_cases[case] = row

    frozen_success = {
        case
        for source, case in success_evidence
        if source == version
    }

    frozen = version_summary[version]

    need(
        len(frozen_success) == frozen["successful_cases"],
        f"Frozen success count mismatch: {stage}",
    )

    new_success = frozen_success - successful_cases

    need(
        len(new_success) == frozen["new_successful_cases"],
        f"New success count mismatch: {stage}",
    )

    successful_cases.update(frozen_success)

    # Include recorded successes even if a historical
    # manifest membership cannot be reconstructed.

    for case in sorted(set(stage_cases) | frozen_success):

        row = stage_cases.get(case, {})

        peptide = pid(case_map[case])

        result_path = (
            QM / version / case / "result.json"
        )

        result = {}
        result_hash = ""

        if result_path.is_file():

            try:
                result = read_json(result_path)
                result_hash = SOURCE_HASHES[rel(result_path)]

                local_status = str(
                    result.get("status", "STATUS_NOT_RECORDED")
                )

                if result.get("peptide_id"):

                    need(
                        pid(result) == peptide,
                        f"Local result identity mismatch: {result_path}",
                    )

            except json.JSONDecodeError:
                local_status = "INVALID_RESULT_JSON"

        else:
            local_status = "NO_RESULT_JSON"

        local_statuses[local_status] += 1

        records = success_evidence.get((version, case), [])

        history.append({
            "peptide_id": peptide,
            "case_id": case,
            "stage": stage,
            "method": method,
            "stage_directory": version,
            "manifest": rel(path),
            "manifest_membership": (
                "YES" if row else "NOT_RECONSTRUCTED"
            ),
            "recovery_id": row.get("recovery_id", ""),
            "strategy": row.get(
                "strategy", row.get("start_kind", "")
            ),
            "prior_stage": row.get(
                "prior_stage", row.get("parent_version", "")
            ),
            "prior_status": row.get(
                "previous_status",
                row.get("prior_status", ""),
            ),
            "restart_geometry": row.get(
                "restart_xyz",
                row.get("input_xyz", row.get("xyz", "")),
            ),
            "restart_sha256": row.get(
                "restart_sha256",
                row.get("input_sha256", row.get("xyz_sha256", "")),
            ),
            "local_result_status": local_status,
            "local_result_json": (
                rel(result_path)
                if result_path.is_file()
                else ""
            ),
            "local_result_sha256": result_hash,
            "local_job_id": result.get(
                "job_id", result.get("slurm_job_id", "")
            ),
            "local_error": compact(
                result.get(
                    "error",
                    result.get(
                        "reason", result.get("message", "")
                    ),
                )
            ),
            "frozen_production_success": bool(records),
            "frozen_evidence_json": compact(records),
            "source_manifest_record_json": compact(row),
        })

    stage_results.append({
        "stage": stage,
        "method": method,
        "manifest": rel(path),
        "manifest_rows": len(rows),
        "successful_candidates": len(frozen_success),
        "new_successful_candidates": len(new_success),
        "successful_peptides": frozen["successful_peptides"],
        "successes_outside_stage_manifest": len(
            frozen_success - set(stage_cases)
        ),
        "local_result_statuses": dict(local_statuses),
    })


need(
    len(successful_cases) == 1099,
    "Final successful Full-MSA candidate count changed",
)

successful_peptides = {
    pid(case_map[case])
    for case in successful_cases
}

need(
    len(successful_peptides) == 1035,
    "Final successful Full-MSA peptide count changed",
)


# ============================================================
# 5. Final candidate-level register
# ============================================================

history_by_case = group(
    history,
    lambda row: row["case_id"],
)

candidate_register = []

for case, row in sorted(case_map.items()):

    peptide = pid(row)

    final = release.get(peptide, {})

    case_qc = qc_by_case.get(case, [])

    for qc in case_qc:
        need(
            pid(qc) == peptide,
            f"Candidate QC identity mismatch: {case}",
        )

    attempts = history_by_case[case]

    candidate_register.append({
        "peptide_id": peptide,
        "case_id": case,
        "cohort": row["cohort"],
        "source_group": row["source_group"],
        "conformer": row["candidate"],
        "conformer_policy": row["conformer_policy"],
        "original_xyz": row["xyz"],
        "original_xyz_sha256": row["xyz_sha256"],
        "charge": row["charge"],
        "multiplicity": row["multiplicity"],
        "atom_count": row["atom_count"],
        "disulfide_count": row["disulfide_count"],
        "n_terminus": row["n_terminus"],
        "c_terminus": row["c_terminus"],
        "planned_stages": ";".join(
            item["stage"]
            for item in attempts
            if item["manifest_membership"] == "YES"
        ),
        "documented_successful_stages": ";".join(
            item["stage"]
            for item in attempts
            if item["frozen_production_success"]
        ),
        "documented_production_success": (
            case in successful_cases
        ),
        "global_qc_records": len(case_qc),
        "global_qc_statuses": ";".join(
            sorted({item["status"] for item in case_qc})
        ),
        "global_qc_records_json": compact(case_qc),
        "final_case_selected": bool(
            final and final.get("case_id") == case
        ),
        "final_peptide_released": bool(final),
        "final_selected_case": final.get("case_id", ""),
        "final_selected_geometry": final.get(
            "dataset_geometry", ""
        ),
    })


# ============================================================
# 6. Original Full-MSA peptide-level register
# ============================================================

peptide_register = []

for peptide in sorted(full_ids):

    original = population[peptide]
    prepared = inventory.get(peptide, {})

    peptide_cases = [
        row["xtb_case_id"]
        for row in cases_by_pid.get(peptide, [])
    ]

    passing_cases = [
        case
        for case in peptide_cases
        if case in successful_cases
    ]

    peptide_register.append({
        "peptide_id": peptide,
        "sequence": original["sequence"],
        "preparation_cohort": prepared.get("cohort", ""),
        "preparation_inventory_member": bool(prepared),
        "preparation_source": prepared.get("source_group", ""),
        "preparation_chemistry_qc": prepared.get(
            "chemistry_qc", ""
        ),
        "preparation_qc": prepared.get("preparation_qc", ""),
        "preparation_notes": prepared.get("notes", ""),
        "validated_preparation_candidates": prepared.get(
            "validated_candidate_count", ""
        ),
        "production_candidate_count": len(peptide_cases),
        "production_case_ids": ";".join(peptide_cases),
        "successful_candidate_count": len(passing_cases),
        "successful_case_ids": ";".join(passing_cases),
        "production_success_sources": original["success_sources"],
        **final_decision(peptide),
    })


# ============================================================
# 7. Scientific supplementary documentation
# ============================================================

msa_group_table = [
    "| Recovery group | Historical remaining | Production success |",
    "|---|---:|---:|",
]

for name, counts in sorted(msa_groups.items()):

    msa_group_table.append(
        f"| {name} | {counts['population']} "
        f"| {counts['production_success']} |"
    )


msa_document = """# Supplement: Final MSA-free Recovery

Evidence cutoff: frozen global production audit, December 2026.

## Historical starting point

The detailed recovery supplement dated 31 October 2026
contained 1,051 unique historical recovery peptide identifiers.

The original MSA-free production population comprised 8,623
peptides. The historical inventory recorded 8,482 successes,
leaving 141 unresolved peptides.

Subsequent recovery and production reconciliation established
101 additional documented production successes.

The final MSA-free production inventory therefore comprised
8,583 documented successes and 40 unresolved production cases.

Production success is distinct from final chemistry acceptance.

## Remaining recovery groups

""" + "\n".join(msa_group_table) + """

The peptide-level register preserves the original recovery
category, planned recovery strategy, documented production
sources and subsequent final-release decision.

## Rare terminal chemistry

The original exotic recovery inventory contained 57 peptides.

A chemistry-scope audit retained 43 peptides that were part
of the historical GNN cohort and excluded 14.

The retained cohort contained 23 terminal modification
patterns.

Two additional metal-containing peptides were excluded from
the metal-free atomistic QM preparation scope:

- DBAASPS_17344: ruthenium-containing RuC(O).
- DBAASPS_19265: zinc-containing PcC(O)Zn.

This defined the Exotic41 metal-free cohort.

The preparation of rare terminal modifications required
explicit molecular composition, connectivity, stereochemistry
and protonation definitions rather than treating the chemical
caps as unmodified amino-acid backbone atoms.

## Exotic6 terminal chemistry preparation

Six terminally modified structures were investigated using
chemically explicit preparation and independent QC.

The investigated terminal modifications included benzyl
ester, methyl ester and N-methylamide chemistry.

The independent v2 preparation audit recorded:

- Five independent preparation-QC passes.
- One geometry-review structure permitted for preoptimization.
- No automatic quantum-chemical release.

For DBAASPS_12462, a benzyl-group rotation of 100 degrees
resolved the original cap-related steric contacts.

The resulting minimum cap-related heavy-atom distance was
approximately 2.158 angstrom.

The independently checked methyl-ester structure
DBAASPS_12464 had a minimum nonbonded heavy-atom distance
of approximately 2.511 angstrom.

DBAASPS_3344 retained a nonbonded contact of approximately
1.606 angstrom. The structure was permitted for
preoptimization only, not for final chemistry release.

The original preparation geometries and unsuccessful
intermediate configurations were retained.

## Exotic41 post-optimization chemistry audit

The frozen Exotic41 audit contains 36 original candidate
records, five recovery candidate records and 36 selected
candidate records.

These are candidate-level counts, not necessarily counts
of distinct peptide identifiers.

The audit evaluated molecular connectivity, heavy-atom
bonds, declared stereocenters, optimized geometries and
calculation provenance.

The historical Exotic41 selection was subsequently subjected
to the global dataset-release criteria.

In particular, DBAASPS_24572 was withheld from the final
release because the available source annotation did not
unambiguously specify the rimantadine stereochemistry.

A small computed energy difference between alternative
stereoisomers does not resolve the chemical identity
of the experimentally reported peptide.

## Reproducibility

Primary records are retained under:

- artifacts/qm_xtb_recovery_20261009/
- artifacts/qm_global/global_audit_v1/
- artifacts/qm_global/global_qc_v1/
- artifacts/qm_global/final_xtb_release_v1/

The supplementary CSV files provide the individual
remaining-peptide decisions and exotic candidate histories.

The frozen global production inventory is used for
production-success accounting. It is not an exhaustive
attempt-level log of every historical HPC execution.
"""


prep_document = """# Supplement: Full-MSA Molecular Preparation

## Cohort definition

The original Full-MSA structural group comprised 1,482
peptides.

The chemically restricted preparation inventory contained
1,172 peptides:

- 1,022 unmodified peptides.
- 150 terminally modified peptides.

Preparation inventory membership, technical preparation
success and final quantum-chemical release are treated
as distinct classifications.

## Unmodified peptide preparation

The initial preparation cohort contained 1,022 peptides.

The initial geometry screen identified:

- 942 clash-screen-clean structures.
- 41 contact-review structures.
- 38 severe-structure-review cases.
- One isolated terminal OXT defect.

The initial nonbonded heavy-atom screening thresholds
were 1.6 angstrom for severe clashes and 2.0 angstrom
for contact review.

These thresholds belong to the historical preparation
screen, not to the later global post-xTB chemistry QC.

All 942 clash-screen-clean structures passed the
independent chemistry-QC workflow.

## Disulfide-aware torsional recovery

Severe-clash recovery employed torsional rotations around
graph-bridge bonds to avoid breaking covalently closed
disulfide-connected cycles.

Alternative conformers were screened for covalent
geometry, nonbonded contacts, stereochemistry and
annotated disulfide connectivity.

The screened conformers underwent two-stage restrained
OpenMM minimization using AMBER14-all and implicit
GBN2 solvent.

The documented positional restraint strengths were
2,000 and 300 kJ/mol/nm^2.

A three-peptide pilot produced nine independently
validated recovered conformers.

The first independent QC implementation identified
force discrepancies resulting from rounded PDB
coordinates. The subsequent independent audit used
high-precision XYZ coordinates and resolved the
precision discrepancy.

The original QC failure record was retained.

A further 27 peptides yielded 81 independently
validated recovered conformers.

## Additional unmodified recovery

Three initially unprepared AF3-terminal cases were
reconstructed using disulfide-aware torsions, hydrogen
completion and restrained OpenMM relaxation.

All nine generated conformers passed independent
chemistry QC.

All 41 contact-review peptides passed independent
chemistry QC after restrained relaxation.

Four of these contact-recovery structures retained
preparation-displacement reviews.

Together with DBAASPR_1669, five peptides therefore
had chemistry-valid conformers but unresolved
preparation-displacement reviews.

For DBAASPS_16574, an isolated terminal OXT defect
was reconstructed.

The original C-OXT distance of 0.766 angstrom was
corrected to approximately 1.25 angstrom.

After restrained relaxation, the final C-OXT distance
was 1.2485 angstrom, and the structure passed the
independent chemistry and preparation QC.

## Consolidated unmodified cohort

| Source | Peptides |
|---|---:|
| Original clash-screen-clean | 942 |
| Severe-clash recovery | 30 |
| AF3-terminal recovery | 3 |
| Contact41 recovery | 41 |
| Isolated OXT recovery | 1 |
| Unresolved severe-structure cases | 5 |
| Total | 1,022 |

Independent chemistry QC: 1,017 peptides passed.

Preparation QC: 1,012 peptides passed.

Five chemistry-valid preparation-displacement reviews
and five unresolved severe-structure cases were withheld.

## Terminally modified Full-MSA peptides

The separate terminal-modification cohort contained
150 peptides.

| N-terminus | C-terminus | Peptides |
|---|---|---:|
| NONE | AMD | 130 |
| ACT | AMD | 9 |
| C16 | AMD | 6 |
| FMOC | AMD | 2 |
| PEG 5000 | AMD | 1 |
| ACT | NONE | 1 |
| C14 | NONE | 1 |

DBAASPR_16474 was withheld because the PEG 5000
annotation did not uniquely define an atomistic polymer
structure.

The initial independent preparation QC identified
132 passing structures, 17 geometry reviews and
one chemistry hold.

The Terminal17 recovery combined disulfide-aware
torsions, alternative conformers, restrained OpenMM
minimization and terminal-group reconstruction.

The initial recovery implementation revealed an
OpenMM coordinate-interface issue and excessive
backbone deformation in selected candidates.

Version 2 corrected the coordinate interface without
loosening the established geometry acceptance criteria.

The pilot recovered DBAASPS_16899, and the subsequent
production array recovered the remaining 16 peptides.

All 149 atomistically defined terminal peptides
subsequently passed independent preparation chemistry QC.

The PEG 5000 peptide remained withheld.

## Frozen xTB input population

The released production manifest included:

| Input group | Candidates |
|---|---:|
| Unmodified single-conformer inputs | 980 |
| Unmodified multiconformer inputs | 96 |
| Original terminal-modified QC passes | 132 |
| Recovered terminal-modified QC passes | 17 |
| Total | 1,225 |

Thirty-two unmodified peptides contributed three
candidate conformers each.

The final production-input population therefore
comprised 1,161 unique peptides and 1,225 candidates.

These preparation-level decisions did not constitute
final post-optimization chemistry acceptance.

## Primary preparation documentation

- docs/qm/full_msa_unmodified_qc_2026-11-01.md
- docs/qm/full_msa_terminal150_2026-11-23.md
- docs/qm/full_msa_gfn2_xtb_launch_2026-11-24.md
- artifacts/qm_full_msa/

Original preparation records and their checksums remain
the primary evidence for individual molecular structures.
"""


stage_table = [
    "| Stage | Manifest cases | Successful cases | New successful cases |",
    "|---|---:|---:|---:|",
]

for row in stage_results:

    stage_table.append(
        f"| {row['stage']} "
        f"| {row['manifest_rows']} "
        f"| {row['successful_candidates']} "
        f"| {row['new_successful_candidates']} |"
    )


recovery_document = """# Supplement: Full-MSA xTB Production and Recovery

## Original production

The frozen production population comprised 1,225
candidate conformers from 1,161 unique peptides.

The original standalone workflow used GFN2-xTB with
ALPB water and tight geometry optimization.

The subsequent ORCA-native workflow used ORCA 6.1.1,
Native-GFN2-xTB, ALPB(Water) and TightOpt.

The original ORCA production inventory documented
320 technically converged candidates, 882 interrupted
STARTED records, 14 NOT_RUN records and nine
ORCA_FAIL_OR_REVIEW records.

Technical calculation success remained separate from
independent post-optimization chemistry QC.

## Recovery v1 and v2: interrupted calculations

Recovery v1 targeted 896 interrupted or unstarted
candidate calculations.

Restart geometries were obtained from:

- 878 available orca.xyz geometries.
- Four orca_trj.xyz trajectories.
- Fourteen original preparation inputs.

The documented v1 configuration used four MPI ranks,
64 GB requested memory, TightOpt and a 24-hour
SLURM walltime.

Recovery v2 continued interrupted v1 calculations
from available geometries.

## Recovery v3: electronic convergence

The v3 workflow targeted 84 audited SCF-related
cases using ORCA Native-GFN2-xTB.

The documented input configuration included
VerySlowConv, UseXTBMixer=false, SCF MaxIter 500
and geometry MaxIter 1800.

No additional successful final geometries were
established by this stage in the frozen production audit.

## Recovery v4: Cartesian geometry optimization

Three geometry-related cases were investigated using
Cartesian TightOpt recovery.

Two additional candidate geometries achieved documented
production success.

## Recovery v5: standalone SCF recovery

The standalone GFN2-xTB implementation was investigated
for the 84-case electronic-convergence recovery cohort.

The method included modified Broyden mixing.

No additional final production successes were
recorded for this stage.

## Recovery v6.1 and v6.2

Version 6.1 investigated targeted geometric restarts
from previously interrupted optimization trajectories.

Version 6.2 investigated targeted SCF warmstart and
recovery strategies.

The frozen global inventory recorded 11 additional
successful candidates for v6.1 and one for v6.2.

## Recovery v6.3: GFN0-assisted recovery

The v6.3 workflow investigated GFN0 gas-phase
preoptimization followed by GFN2 electronic recovery.

The documented strategy used a GFN2 electronic
temperature of 1,500 K for the intermediate recovery
stage, followed by a 300 K GFN2 tight optimization
with ALPB water.

No final production successes were recorded.

## Recovery v6.4: GFN-FF-assisted recovery

GFN-FF preoptimization was investigated as an
alternative to GFN0.

The workflow subsequently applied a GFN2
1,500 K single-point stage and a 300 K
GFN2 tight optimization.

No additional successful final candidate geometries
were established by the frozen production audit.

GFN0 and GFN-FF intermediates were not treated as
interchangeable with accepted final GFN2-xTB geometries.

## Recovery v7.1

The v7.1 workflow targeted 131 remaining candidates.

The strategy combined new or previously available
GFN-FF geometries with ORCA Native-GFN2-xTB
LooseOpt and TightOpt stages.

The intended intermediate LooseOpt success was not
automatically accepted as final chemistry release.

The frozen production inventory recorded no final
successes for this version.

## Recovery v7.1.1: FIRE and LooseOpt

The subsequent workflow introduced GFN-FF/FIRE
relaxation, independent geometry checks and ORCA
Native-GFN2-xTB LooseOpt.

TightOpt was deliberately omitted from this recovery
version.

Twenty-three additional candidates achieved documented
production success.

## Recovery v7.2: targeted final recovery

The last targeted recovery workflow differentiated
three strategies:

- Direct ORCA LooseOpt.
- GFN-FF/FIRE recovery followed by ORCA LooseOpt.
- FIRE resume followed by ORCA LooseOpt.

The source manifest preserved the original prepared
geometry, original structure hashes, parent recovery
version, parent results, restart geometries and
recovery implementation hashes.

Forty-three additional successful candidate geometries
were recorded.

LooseOpt production success was subsequently assessed
by the same final chemistry and provenance workflow.

## Frozen production results

""" + "\n".join(stage_table) + """

The successful-candidate counts are not additive across
all versions because individual cases could succeed in
more than one implementation or recovery stage.

After deduplication, the final technical inventory
contained 1,099 successful candidates, representing
1,035 unique peptides.

The remaining 126 candidate cases and 126 peptides
had no documented production success in the frozen
global inventory.

## Global chemistry QC and final release

The final dataset release was determined by the global
AF3 screening, opened-cycle exclusion, chemistry-QC,
conformer-selection and provenance procedures.

Production successes alone did not establish inclusion
in the final xTB dataset.

The complete peptide-level register contains all
1,482 original Full-MSA peptide identifiers, including
peptides outside the final preparation or production
population.

The candidate register contains all 1,225 original
production candidates.

The candidate history records membership in each
historical recovery manifest, any locally available
result.json record and the frozen production-success
evidence.

An absent local result.json file is not interpreted
as proof that a calculation was never executed.

The frozen success columns are based on the global
production audit. Locally observed result statuses
are additional execution evidence and do not override
the frozen audit.

Individual repeated SLURM submissions within the same
recovery version are not necessarily recoverable from
the surviving result.json files.

## Scientific limitations

The workflow establishes computationally screened
molecular geometries, not experimental conformations,
global minimum-energy structures or membrane-bound
structures.

The final release includes geometries obtained using
different documented optimization and recovery
protocols, including accepted LooseOpt recovery
geometries.

The effect of these protocol differences on downstream
electronic descriptors and predictive modelling remains
a separate analysis question.
"""


# ============================================================
# 8. Supplement summary
# ============================================================

summary = {
    "supplement_version": "v1",
    "frozen_evidence_cutoff": "2026-12-08",
    "previous_recovery_supplement": "2026-10-31",
    "msa_free": {
        "original_population": 8623,
        "historical_success": 8482,
        "historical_remaining": 141,
        "additional_success": msa_success,
        "total_production_success": 8583,
        "remaining_without_production_success": 40,
        "remaining_group_counts": {
            key: dict(value)
            for key, value in sorted(msa_groups.items())
        },
        "remaining_register_final_release": sum(
            row["final_xtb_release"] == "YES"
            for row in msa_register
        ),
    },
    "exotic": {
        "original_exotic_population": exotic43["total_exotic"],
        "historical_gnn_cohort": exotic43["gnn_included"],
        "metal_exclusions": len(metals),
        "exotic6_preparation_pass": exotic6["passed"],
        "exotic6_preoptimization_review": (
            exotic6["preoptimization_reviewed"]
        ),
        "original_candidate_records": len(
            exotic["original_audit"]
        ),
        "recovery_candidate_records": len(
            exotic["recovery_audit"]
        ),
        "historical_selected_candidate_records": len(
            exotic["selected"]
        ),
        "historical_selected_unique_peptides": len({
            pid(row) for row in exotic["selected"]
        }),
    },
    "full_msa": {
        "original_population": len(full_ids),
        "preparation_population": len(inventory),
        "production_peptides": len(cases_by_pid),
        "production_candidates": len(case_map),
        "successful_candidates": len(successful_cases),
        "successful_peptides": len(successful_peptides),
        "candidate_history_rows": len(history),
        "production_evidence_rows": len(full_evidence),
        "final_release_peptides": sum(
            row["final_xtb_release"] == "YES"
            for row in peptide_register
        ),
        "stages": stage_results,
    },
    "global_release": {
        "selected_peptides": len(release),
        "version": release_summary["dataset_version"],
    },
    "limitations": [
        "Frozen production evidence is not an exhaustive scheduler history.",
        "Manifest membership does not prove execution.",
        "Local result files may represent the latest surviving attempt.",
        "Local result statuses do not change frozen production decisions.",
        "Missing historical files do not establish calculation failure.",
    ],
}


# ============================================================
# 9. Export and checksum validation
# ============================================================

def main():

    need(
        not DEST.exists(),
        f"Destination already exists; refusing overwrite: {DEST}",
    )

    DEST.parent.mkdir(parents=True, exist_ok=True)

    # Preserve hashes of the existing scientific documents.

    for name in (
        "full_msa_unmodified_qc_2026-11-01.md",
        "full_msa_terminal150_2026-11-23.md",
        "full_msa_gfn2_xtb_launch_2026-11-24.md",
        "full_msa_orca_native_recovery_v1.md",
    ):
        register_source(ROOT / "docs/qm" / name)

    register_source(Path(__file__).resolve())

    with tempfile.TemporaryDirectory(
        dir=DEST.parent,
        prefix=".recovery_supplement_",
    ) as tmp:

        stage = Path(tmp) / "supplement"
        stage.mkdir()

        outputs = {
            "MSA_FREE_REMAINING_REGISTER.csv": msa_register,
            "MSA_FREE_RECOVERY_EVIDENCE.csv": msa_evidence,
            "EXOTIC_CANDIDATE_HISTORY.csv": exotic_history,
            "FULL_MSA_PEPTIDE_REGISTER.csv": peptide_register,
            "FULL_MSA_CANDIDATE_REGISTER.csv": candidate_register,
            "FULL_MSA_CANDIDATE_HISTORY.csv": history,
            "FULL_MSA_PRODUCTION_EVIDENCE.csv": full_evidence,
        }

        for name, rows in outputs.items():
            write_csv(stage / name, rows)

        documents = {
            "SUPPLEMENT_MSA_FREE_COMPLETION.md": msa_document,
            "SUPPLEMENT_FULL_MSA_PREPARATION.md": prep_document,
            "SUPPLEMENT_FULL_MSA_RECOVERY.md": recovery_document,
        }

        for name, content in documents.items():
            (stage / name).write_text(
                content.strip() + "\n",
                encoding="utf-8",
            )

        (stage / "summary.json").write_text(
            json.dumps(
                summary,
                indent=2,
                ensure_ascii=False,
                sort_keys=True,
            ) + "\n",
            encoding="utf-8",
        )

        (stage / "SOURCE_SHA256SUMS").write_text(
            "".join(
                f"{digest}  {path}\n"
                for path, digest in sorted(SOURCE_HASHES.items())
            ),
            encoding="utf-8",
        )

        checksums = {
            file.name: sha(file)
            for file in sorted(stage.iterdir())
            if file.is_file()
        }

        (stage / "SHA256SUMS").write_text(
            "".join(
                f"{digest}  {name}\n"
                for name, digest in checksums.items()
            ),
            encoding="utf-8",
        )

        for name, digest in checksums.items():

            need(
                sha(stage / name) == digest,
                f"Supplement output checksum mismatch: {name}",
            )

        stage.rename(DEST)

    print("\n===== FINAL RECOVERY SUPPLEMENT =====")

    print("MSA-free remaining register:", len(msa_register))
    print("Additional MSA-free successes:", msa_success)

    print("Full-MSA original register:", len(peptide_register))
    print("Full-MSA production candidates:", len(candidate_register))
    print("Full-MSA history rows:", len(history))
    print("Full-MSA successful candidates:", len(successful_cases))
    print("Full-MSA successful peptides:", len(successful_peptides))

    print(
        "Full-MSA final release:",
        summary["full_msa"]["final_release_peptides"],
    )

    print("Source files recorded:", len(SOURCE_HASHES))

    print("\n===== STAGE RESULTS =====")

    for row in stage_results:

        print(
            f"{row['stage']:15s} "
            f"planned={row['manifest_rows']:4d} "
            f"success={row['successful_candidates']:4d} "
            f"new={row['new_successful_candidates']:4d}"
        )

        print("   ", row["local_result_statuses"])

    print("\nOUTPUT:", DEST)
    print("SUPPLEMENT_CHECKSUMS_PASS")
    print("NO_QM_DATA_MODIFIED")


if __name__ == "__main__":
    main()
