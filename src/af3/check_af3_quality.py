#!/usr/bin/env python3
"""AlphaFold 3 confidence QC of the 10,105-peptide main AMP cohort.

Reads the existing UBELIX output inventory and automatically adds the 349
transferred IBU predictions without rescanning all AF3 output directories.
This checks *confidence-file consistency*, not chemical or structural validity.
"""

import argparse
import csv
import json
import math
import os
import statistics
from collections import Counter, defaultdict
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[2]
DEFAULT_ROOT = Path.home() / "alphafold3/output"
DEFAULT_MANIFEST = PROJECT / "data/processed/af3_structure_manifest.csv"
DEFAULT_INVENTORY = PROJECT / "artifacts/alphafold3/af3_output_inventory.csv"
DEFAULT_REPORT = PROJECT / "artifacts/alphafold3/af3_quality_report.csv"

COLUMNS = [
    "dbaasp_id", "af3_group", "af3_mode", "sequence_length",
    "source_group", "qc_status", "qc_error",
    "model_cif", "confidence_json", "summary_json",
    "n_atoms", "n_tokens", "mean_atom_plddt", "min_atom_plddt",
    "p10_atom_plddt", "fraction_atoms_plddt_below_70",
    "mean_pae_offdiagonal", "ptm", "iptm", "fraction_disordered",
    "has_clash", "ranking_score", "n_samples", "sample_ranking_range",
]


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def expected_group(manifest_row):
    return "full_msa" if manifest_row["af3_mode"] == "full_msa" else "msa_free"


def allowed_source(manifest_row, group):
    mode = expected_group(manifest_row)
    if mode == "msa_free":
        return group == "msa_free_batches"
    return group in {
        "full_msa_batches", "full_msa_retries",
        "no_template_retries", "full_msa_ibu",
    }


def transferred_ibu_entries(ibu_root):
    """Yield model files from the new IBU directory; only a small subtree."""
    if not ibu_root.is_dir():
        return
    for directory, _, files in os.walk(ibu_root):
        for name in files:
            if not name.endswith("_model.cif"):
                continue
            path = Path(directory) / name
            pid = name.removesuffix("_model.cif").upper()
            yield {
                "group": "full_msa_ibu",
                "peptide_id": pid,
                "status": "complete",
                "model": str(path),
                "confidence": str(path.parent / (name.removesuffix("_model.cif") + "_summary_confidences.json")),
            }


def nonempty_file(path):
    return path.is_file() and path.stat().st_size > 0


def finite_number(value, lower=None, upper=None):
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"non-finite number: {value}")
    if lower is not None and number < lower:
        raise ValueError(f"number {number} below {lower}")
    if upper is not None and number > upper:
        raise ValueError(f"number {number} above {upper}")
    return number


def round_or_blank(value, digits=3):
    return "" if value is None else round(value, digits)


def evaluate(pid, source, manifest_row):
    """Evaluate one chosen top-ranked AF3 prediction."""
    model = Path(source["model"])
    summary = Path(source["confidence"])
    stem = model.name.removesuffix("_model.cif")
    full = model.with_name(stem + "_confidences.json")
    row = {key: "" for key in COLUMNS}
    row.update({
        "dbaasp_id": pid,
        "af3_group": manifest_row["af3_group"],
        "af3_mode": manifest_row["af3_mode"],
        "sequence_length": manifest_row["sequence_length"],
        "source_group": source["group"],
        "model_cif": str(model),
        "confidence_json": str(full),
        "summary_json": str(summary),
        "qc_status": "PASS",
    })

    try:
        for label, path in [("CIF", model), ("full JSON", full), ("summary JSON", summary)]:
            if not nonempty_file(path):
                raise ValueError(f"missing/empty {label}: {path}")

        with full.open(encoding="utf-8") as fh:
            confidence = json.load(fh)
        with summary.open(encoding="utf-8") as fh:
            summary_data = json.load(fh)

        atom_values = [finite_number(x, 0, 100) for x in confidence["atom_plddts"]]
        tokens = confidence["token_res_ids"]
        pae = confidence["pae"]
        if not atom_values or not tokens:
            raise ValueError("empty pLDDT or token array")
        n = len(tokens)
        if len(pae) != n or any(not isinstance(line, list) or len(line) != n for line in pae):
            raise ValueError("PAE is not a square n_tokens-by-n_tokens matrix")
        if len(confidence.get("atom_chain_ids", [])) != len(atom_values):
            raise ValueError("atom_chain_ids length differs from atom_plddts")
        if len(confidence.get("token_chain_ids", [])) != n:
            raise ValueError("token_chain_ids length differs from token_res_ids")
        if n != int(manifest_row["sequence_length"]):
            raise ValueError(f"token count {n} != sequence length {manifest_row['sequence_length']}")

        pae_values = []
        for i, line in enumerate(pae):
            for j, val in enumerate(line):
                num = finite_number(val, 0)
                if i != j:
                    pae_values.append(num)

        sorted_plddt = sorted(atom_values)
        p10_index = max(0, math.ceil(0.1 * len(sorted_plddt)) - 1)
        row.update({
            "n_atoms": len(atom_values),
            "n_tokens": n,
            "mean_atom_plddt": round_or_blank(statistics.mean(atom_values)),
            "min_atom_plddt": round_or_blank(min(atom_values)),
            "p10_atom_plddt": round_or_blank(sorted_plddt[p10_index]),
            "fraction_atoms_plddt_below_70": round_or_blank(
                sum(v < 70 for v in atom_values) / len(atom_values), 4
            ),
            "mean_pae_offdiagonal": round_or_blank(statistics.mean(pae_values) if pae_values else None),
            "ptm": round_or_blank(finite_number(summary_data["ptm"], 0, 1)),
            "fraction_disordered": round_or_blank(
                finite_number(summary_data["fraction_disordered"], 0, 1)
            ),
            "has_clash": summary_data.get("has_clash", ""),
            "ranking_score": round_or_blank(finite_number(summary_data["ranking_score"])),
        })
        if summary_data.get("iptm") is not None:
            row["iptm"] = round_or_blank(finite_number(summary_data["iptm"], 0, 1))

        # Optional sample score inspection (no loading of five extra structures).
        ranking = model.parent / "ranking_scores.csv"
        if not ranking.exists():
            ranking = model.parent / (stem + "_ranking_scores.csv")
        if ranking.is_file():
            with ranking.open(newline="", encoding="utf-8") as fh:
                scores = [finite_number(r["ranking_score"]) for r in csv.DictReader(fh)]
            row["n_samples"] = len(scores)
            if scores:
                row["sample_ranking_range"] = round_or_blank(max(scores) - min(scores), 6)
                # AF3 summary scores are rounded to 2 decimal places,
                # while ranking_scores.csv preserves full precision.
                best_score = max(scores)
                summary_score = float(summary_data["ranking_score"])

                if abs(best_score - summary_score) > 0.00501:
                    raise ValueError(
                        f"ranking score mismatch after rounding: "
                        f"best={best_score:.6f}, summary={summary_score:.2f}"
                    )

    except (OSError, ValueError, TypeError, KeyError, IndexError, json.JSONDecodeError) as exc:
        row["qc_status"] = "REVIEW"
        row["qc_error"] = str(exc)

    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()

    manifest_rows = read_csv(args.manifest)
    main_cohort = {
        r["dbaasp_id"].strip().upper(): r
        for r in manifest_rows if r["af3_mode"] != "special_review"
    }
    if len(main_cohort) != 10105:
        raise SystemExit(f"Expected 10,105 main-cohort IDs, got {len(main_cohort)}")

    selected = defaultdict(dict)
    inventory_rows = read_csv(args.inventory)
    all_sources = inventory_rows + list(transferred_ibu_entries(args.root / "full_msa_ibu"))
    for item in all_sources:
        pid = item["peptide_id"].strip().upper()
        group = item["group"]
        if pid not in main_cohort or not allowed_source(main_cohort[pid], group):
            continue
        # A repeated inventory entry for the same file is harmless.
        selected[pid][item["model"]] = item

    rows = []
    for idx, (pid, manifest_row) in enumerate(sorted(main_cohort.items()), 1):
        candidates = list(selected.get(pid, {}).values())
        if len(candidates) == 1:
            row = evaluate(pid, candidates[0], manifest_row)
        else:
            row = {key: "" for key in COLUMNS}
            row.update({
                "dbaasp_id": pid,
                "af3_group": manifest_row["af3_group"],
                "af3_mode": manifest_row["af3_mode"],
                "sequence_length": manifest_row["sequence_length"],
                "qc_status": "REVIEW",
                "qc_error": (
                    "prediction missing from inventory/IBU directory" if not candidates
                    else f"multiple prediction locations ({len(candidates)})"
                ),
            })
        rows.append(row)
        if idx % 1000 == 0:
            print(f"Processed {idx:,}/{len(main_cohort):,}", flush=True)

    args.report.parent.mkdir(parents=True, exist_ok=True)
    with args.report.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    print("\n========== AF3 CONFIDENCE QC ==========")
    print(f"Main-cohort peptides: {len(main_cohort):,}")
    print(f"Output sources identified: {sum(bool(v) for v in selected.values()):,}")
    for group in sorted(set(r["af3_group"] for r in rows)):
        part = [r for r in rows if r["af3_group"] == group]
        passed = [r for r in part if r["qc_status"] == "PASS"]
        print(f"{group}: {len(passed):,}/{len(part):,} parsed and consistent")
        if passed:
            print(f"  Median mean atom-pLDDT: {statistics.median(float(r['mean_atom_plddt']) for r in passed):.1f}")
    status = Counter(r["qc_status"] for r in rows)
    print(f"TOTAL: {status['PASS']:,} PASS / {status['REVIEW']:,} REVIEW")
    if status["REVIEW"]:
        print("First flagged entries:")
        for r in [r for r in rows if r["qc_status"] != "PASS"][:12]:
            print(f"  {r['dbaasp_id']}: {r['qc_error']}")
    print(f"CSV report: {args.report}")
    print("PASS means confidence data parsed consistently; it is NOT biological QC.")


if __name__ == "__main__":
    main()
