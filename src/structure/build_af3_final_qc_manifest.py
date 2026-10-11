#!/usr/bin/env python3
"""
Combine AlphaFold 3 confidence, geometry and disulfide QC.

Preserves all original structure-manifest entries.
Defines a chemistry-scope cohort and a conservative
GNN geometry/topology screening subset.

Does not modify experimental MIC or toxicity datasets.
"""

import csv
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/processed"
ART = ROOT / "artifacts/alphafold3"

MANIFEST = DATA / "af3_structure_manifest.csv"
CONFIDENCE = ART / "af3_quality_report.csv"
GEOMETRY = ART / "af3_geometry_report.csv"
DISULFIDE = ART / "af3_disulfide_topology_report.csv"

OUTPUT = ART / "af3_final_qc_manifest.csv"
SUMMARY = ART / "af3_final_qc_summary.txt"


def read_index(path):
    with path.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    index = {}
    for row in rows:
        pid = row["dbaasp_id"].upper()

        if pid in index:
            raise ValueError(f"Duplicate ID in {path}: {pid}")

        index[pid] = row

    return index


def is_true(value):
    return str(value).strip().lower() in {
        "true", "1", "yes"
    }


def verify(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    manifest = read_index(MANIFEST)
    confidence = read_index(CONFIDENCE)
    geometry = read_index(GEOMETRY)
    disulfide = read_index(DISULFIDE)

    generated_ids = {
        pid for pid, row in manifest.items()
        if row["af3_mode"] != "special_review"
    }

    disulfide_ids = {
        pid for pid, row in manifest.items()
        if row["af3_group"] == "disulfide"
    }

    verify(len(manifest) == 10354, "Manifest count mismatch")
    verify(len(generated_ids) == 10105, "AF3 cohort mismatch")
    verify(len(disulfide_ids) == 1482, "DSB cohort mismatch")

    verify(
        set(confidence) == generated_ids,
        "Confidence report ID mismatch"
    )
    verify(
        set(geometry) == generated_ids,
        "Geometry report ID mismatch"
    )
    verify(
        set(disulfide) == disulfide_ids,
        "Disulfide report ID mismatch"
    )

    mixed_ids = {
        pid for pid, row in disulfide.items()
        if is_true(row["chemistry_mixed"])
    }

    verify(len(mixed_ids) == 76, "Mixed chemistry count mismatch")

    extra_fields = [
        "af3_confidence_status",
        "af3_geometry_status",
        "af3_geometry_issues",
        "af3_disulfide_topology_status",
        "af3_disulfide_topology_issues",
        "af3_additional_intrachain_chemistry",
        "af3_backbone_approximation",
        "af3_model_cif",
        "main_structure_cohort",
        "main_exclusion_reason",
        "gnn_screen_status",
        "gnn_screen_reasons",
    ]

    output_rows = []

    for pid, original in sorted(manifest.items()):
        row = original.copy()

        conf = confidence.get(pid, {})
        geom = geometry.get(pid, {})
        topo = disulfide.get(pid, {})

        generated = pid in generated_ids
        mixed = pid in mixed_ids

        backbone_approx = (
            original["af3_group"]
            == "simple_backbone_terminal_modified"
        )

        if not generated:
            exclusion = "special_review"
        elif mixed:
            exclusion = "additional_intrachain_chemistry"
        else:
            exclusion = ""

        main = exclusion == ""

        confidence_status = (
            conf.get("qc_status", "NOT_RUN")
        )
        geometry_status = (
            geom.get("status", "NOT_RUN")
        )

        topology_status = (
            topo.get("topology_status", "NOT_APPLICABLE")
        )

        reasons = []

        if not main:
            reasons.append("outside_main_structure_scope")

        if generated and confidence_status != "PASS":
            reasons.append("confidence_qc_not_pass")

        if generated and geometry_status != "PASS":
            reasons.append("geometry_qc_not_pass")

        if (
            original["af3_group"] == "disulfide"
            and topology_status != "DISTANCE_MATCH"
        ):
            reasons.append("disulfide_topology_not_matched")

        if not main:
            gnn_status = "OUT_OF_SCOPE"
        elif reasons:
            gnn_status = "REVIEW"
        else:
            gnn_status = "SCREEN_PASS"

        row.update({
            "af3_confidence_status": confidence_status,
            "af3_geometry_status": geometry_status,
            "af3_geometry_issues": geom.get("issues", ""),
            "af3_disulfide_topology_status": topology_status,
            "af3_disulfide_topology_issues": topo.get("issues", ""),
            "af3_additional_intrachain_chemistry": mixed,
            "af3_backbone_approximation": backbone_approx,
            "af3_model_cif": conf.get("model_cif", ""),
            "main_structure_cohort": main,
            "main_exclusion_reason": exclusion,
            "gnn_screen_status": gnn_status,
            "gnn_screen_reasons": ";".join(reasons),
        })

        output_rows.append(row)

    main_rows = [
        r for r in output_rows
        if r["main_structure_cohort"]
    ]

    verify(len(main_rows) == 10029, "Final cohort count mismatch")

    geometry_counts = Counter(
        r["af3_geometry_status"]
        for r in main_rows
    )

    verify(
        geometry_counts == {"PASS": 9626, "REVIEW": 403},
        "Final geometry counts mismatch"
    )

    screen_counts = Counter(
        r["gnn_screen_status"]
        for r in output_rows
    )

    screen_by_group = Counter(
        r["af3_group"]
        for r in output_rows
        if r["gnn_screen_status"] == "SCREEN_PASS"
    )

    fieldnames = list(
        next(iter(manifest.values())).keys()
    ) + extra_fields

    with OUTPUT.open(
        "w", newline="", encoding="utf-8"
    ) as f:
        writer = csv.DictWriter(
            f, fieldnames=fieldnames
        )
        writer.writeheader()
        writer.writerows(output_rows)

    lines = [
        "===== FINAL AF3 QC / COHORT MANIFEST =====",
        f"Original structure-manifest entries: {len(manifest)}",
        f"AF3 structures: {len(generated_ids)}",
        f"Special review exclusions: {len(manifest) - len(generated_ids)}",
        f"Additional mixed-chemistry exclusions: {len(mixed_ids)}",
        f"Main structure cohort: {len(main_rows)}",
        "",
        "Main-cohort geometry QC:",
        *(
            f"  {status}: {count}"
            for status, count in sorted(geometry_counts.items())
        ),
        "",
        "GNN structure screening:",
        *(
            f"  {status}: {count}"
            for status, count in sorted(screen_counts.items())
        ),
        "",
        "GNN SCREEN_PASS by group:",
        *(
            f"  {group}: {count}"
            for group, count in sorted(screen_by_group.items())
        ),
        "",
        "Interpretation:",
        "SCREEN_PASS is preliminary geometry/topology screening.",
        "It is NOT experimental structure validation.",
        "Terminal modifications are backbone approximations.",
        "Disulfide DISTANCE_MATCH is geometric, not experimental proof.",
        "Experimental activity/toxicity labels are not filtered here.",
    ]

    SUMMARY.write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8"
    )

    print("\n".join(lines))
    print(f"\nManifest: {OUTPUT}")
    print(f"Summary:  {SUMMARY}")


if __name__ == "__main__":
    main()
