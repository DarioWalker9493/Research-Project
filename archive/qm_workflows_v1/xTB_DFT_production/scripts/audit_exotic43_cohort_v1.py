#!/usr/bin/env python3
"""Frozen inventory of 43 GNN-relevant exotic MSA-free peptides.

Read-only source analysis. No chemical structures are inferred.
No QM calculations are performed.
"""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

SOURCES = {
    "exotic": ROOT / (
        "src/qm/xTB_DFT_production/manifests/"
        "terminal_remaining_exotic_manifest.csv"
    ),
    "recovery": ART / "msa_free_remaining_recovery_v1.csv",
    "inventory": ART / "msa_free_supported_fallback_inventory_v1.csv",
    "gnn": ROOT / "artifacts/gnn/af3_ca/af3_ca_unique_structures.csv",
    "labels": ROOT / "artifacts/gnn/af3_ca/af3_ca_mic_screen_pass.csv",
}

COHORT = ART / "exotic43_chemistry_cohort_v1.csv"
GROUPS = ART / "exotic43_chemistry_groups_v1.csv"
REPORT = ART / "exotic43_chemistry_audit_v1.json"


def read(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def save_csv(path, rows, fields):
    with path.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main():
    for path in (*SOURCES.values(),):
        require(path.is_file(), f"Missing source: {path}")

    for path in (COHORT, GROUPS, REPORT):
        require(not path.exists(), f"Output already exists: {path}")

    exotic = read(SOURCES["exotic"])
    recovery = read(SOURCES["recovery"])
    inventory = read(SOURCES["inventory"])
    gnn = read(SOURCES["gnn"])
    labels = read(SOURCES["labels"])

    ids = [r["peptide_id"].lower() for r in exotic]
    require(len(ids) == 57 and len(set(ids)) == 57,
            "Expected 57 unique exotic IDs")

    frozen = {
        r["peptide_id"].lower()
        for r in inventory
        if r["status"] == "EXOTIC_CHEMISTRY_HOLD"
    }
    require(set(ids) == frozen, "Exotic inventory mismatch")

    previous = {
        r["peptide_id"].lower(): r
        for r in recovery if r["group"] == "exotic"
    }
    require(set(ids) == set(previous),
            "Recovery manifest mismatch")

    for pid in ids:
        old = previous[pid]
        require(
            old["original_xtb_failure"] == "NO_XTB_DIRECTORY"
            and not old["original_xtb_input_xyz"],
            f"Unexpected original xTB state: {pid}"
        )

    gnn_ids = {
        r["dbaasp_id"].lower()
        for r in gnn
    }

    selected = sorted(set(ids) & gnn_ids)
    excluded = sorted(set(ids) - gnn_ids)

    require(len(selected) == 43, "Expected 43 GNN IDs")
    require(len(excluded) == 14, "Expected 14 exclusions")

    splits = defaultdict(set)
    for row in labels:
        pid = row["dbaasp_id"].lower()
        if pid in selected:
            split = row["split"].lower()
            if split == "val":
                split = "validation"
            splits[pid].add(split)

    require(set(splits) == set(selected),
            "Missing MIC observations")
    require(
        all(len(v) == 1 for v in splits.values()),
        "Inconsistent GNN split assignments"
    )

    by_id = {r["peptide_id"].lower(): r for r in exotic}
    cohort = []
    grouped = defaultdict(list)

    for pid in selected:
        row = by_id[pid]

        require(
            row["chemistry_exact"].lower() == "false"
            and row["qm_eligible"].lower() == "false"
            and not row["charge"].strip(),
            f"Unexpected chemistry eligibility: {pid}"
        )

        n = row["n_terminus"] or "NONE"
        c = row["c_terminus"] or "NONE"
        split = next(iter(splits[pid]))

        item = {
            "peptide_id": pid,
            "sequence": row["sequence"],
            "gnn_split": split,
            "n_terminus": n,
            "c_terminus": c,
            "af3_model_cif": row["af3_model_cif"],
            "chemistry_exact": row["chemistry_exact"],
            "qm_eligible": row["qm_eligible"],
            "charge": row["charge"],
            "chemistry_review_status":
                "EXACT_CONNECTIVITY_REQUIRED",
        }

        cohort.append(item)
        grouped[(n, c)].append(item)

    require(len(grouped) == 23,
            f"Expected 23 patterns, got {len(grouped)}")

    split_counts = Counter(r["gnn_split"] for r in cohort)
    require(
        dict(split_counts) == {
            "train": 33,
            "validation": 4,
            "test": 6,
        },
        f"Unexpected splits: {dict(split_counts)}"
    )

    group_rows = []
    for (n, c), members in grouped.items():
        group_rows.append({
            "n_terminus": n,
            "c_terminus": c,
            "peptides": len(members),
            "peptide_ids": ";".join(
                sorted(r["peptide_id"] for r in members)
            ),
            "chemistry_review_status":
                "EXACT_CONNECTIVITY_REQUIRED",
        })

    group_rows.sort(
        key=lambda r: (
            -r["peptides"],
            r["n_terminus"],
            r["c_terminus"],
        )
    )

    cohort.sort(key=lambda r: r["peptide_id"])

    save_csv(COHORT, cohort, list(cohort[0]))
    save_csv(GROUPS, group_rows, list(group_rows[0]))

    report = {
        "version": 1,
        "total_exotic": 57,
        "gnn_included": 43,
        "gnn_excluded": 14,
        "terminal_patterns": 23,
        "gnn_split_counts": dict(split_counts),
        "excluded_ids": excluded,
        "source_sha256": {
            k: sha(v) for k, v in SOURCES.items()
        },
        "runner_sha256": sha(Path(__file__).resolve()),
        "cohort_sha256": sha(COHORT),
        "groups_sha256": sha(GROUPS),
        "status": "CHEMISTRY_DEFINITION_PENDING",
        "notes": [
            "Terminal codes are retained verbatim.",
            "No charge, connectivity or protonation is inferred.",
            "No xTB job has been launched by this audit.",
            "The 14 excluded IDs are not part of this QM cohort.",
            "Validation/test splits must remain unchanged.",
        ],
    }

    with REPORT.open("x") as f:
        json.dump(report, f, indent=2)
        f.write("\n")

    print("EXOTIC43_COHORT_AUDIT_PASS")
    print("Selected:", len(cohort))
    print("Excluded:", len(excluded))
    print("Terminal patterns:", len(group_rows))
    print("Splits:", dict(split_counts))

    print("\nMODIFICATION GROUPS")
    for r in group_rows:
        print(
            f"{r['peptides']:2d}  "
            f"N={r['n_terminus']}  "
            f"C={r['c_terminus']}"
        )

    print("\nOUTPUTS")
    for p in (COHORT, GROUPS, REPORT):
        print(p)


if __name__ == "__main__":
    main()
