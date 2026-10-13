#!/usr/bin/env python3
"""Paired peptide-cluster bootstrap for fixed GNN ensemble predictions.

Validation only. No training and no held-out test evaluation.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "artifacts/gnn/af3_ca"

DEFAULT_AF3 = BASE / "spatial_sweep_v2/final_five_seeds/G0172"
DEFAULT_SEQ = BASE / "sequence_only_v1"
DEFAULT_OUT = BASE / "paired_cluster_bootstrap_v1"

KEYS = [
    "dbaasp_id",
    "sequence",
    "ncbi_species_taxid",
    "peptide_group_id",
]


def read_predictions(folder: Path):
    p = folder / "validation_deep_ensemble_predictions.csv"
    summary_file = folder / "validation_summary.json"

    if not p.is_file() or not summary_file.is_file():
        raise FileNotFoundError(
            f"Missing ensemble results in: {folder}"
        )

    df = pd.read_csv(
        p,
        keep_default_na=False,
        dtype={key: "string" for key in KEYS},
    )
    summary = json.loads(summary_file.read_text())

    required = set(
        KEYS + ["log10_mic_ug_ml", "prediction_mean"]
    )
    if missing := required.difference(df.columns):
        raise ValueError(
            f"Missing prediction columns: {sorted(missing)}"
        )

    if summary.get("pilot") or summary.get("test_evaluated") is not False:
        raise ValueError("Expected validation-only production predictions")

    if int(summary["validation_observations"]) != len(df):
        raise ValueError("Validation row count mismatch")

    if df[KEYS].isna().any().any() or df[KEYS].eq("").any().any():
        raise ValueError("Missing peptide/observation identity")

    for col in ("log10_mic_ug_ml", "prediction_mean"):
        df[col] = pd.to_numeric(df[col], errors="raise")
        if not np.isfinite(df[col].to_numpy(dtype=float)).all():
            raise ValueError(f"Nonfinite values in {col}")

    return df, summary


def run(args):
    af3, af3_meta = read_predictions(args.af3)
    seq, seq_meta = read_predictions(args.sequence_edge)

    if len(af3) != len(seq):
        raise ValueError("Different validation row counts")

    for name in ("labels_sha256", "graph_sha256"):
        if (
            af3_meta["metadata"][name]
            != seq_meta["metadata"][name]
        ):
            raise ValueError(
                f"Source hash mismatch: {name}"
            )

    # Paired comparison requires exactly matching observations.
    for key in KEYS:
        if not af3[key].reset_index(drop=True).equals(
            seq[key].reset_index(drop=True)
        ):
            raise ValueError(
                f"Validation observation alignment failed: {key}"
            )

    y = af3["log10_mic_ug_ml"].to_numpy(dtype=float)
    y_seq = seq["log10_mic_ug_ml"].to_numpy(dtype=float)

    if not np.allclose(y, y_seq, rtol=0, atol=1e-7):
        raise ValueError("MIC targets differ")

    # All observations belonging to one peptide group
    # must remain together when sampling.
    cluster, unique_groups = pd.factorize(
        af3["peptide_group_id"],
        sort=False,
    )

    n_groups = len(unique_groups)

    if n_groups < 2:
        raise ValueError("Too few peptide clusters")

    errors_af3 = np.abs(
        af3["prediction_mean"].to_numpy(dtype=float) - y
    )
    errors_seq = np.abs(
        seq["prediction_mean"].to_numpy(dtype=float) - y
    )

    counts = np.bincount(
        cluster,
        minlength=n_groups,
    )
    sums_af3 = np.bincount(
        cluster,
        weights=errors_af3,
        minlength=n_groups,
    )
    sums_seq = np.bincount(
        cluster,
        weights=errors_seq,
        minlength=n_groups,
    )

    rng = np.random.default_rng(args.seed)

    boot_af3 = np.empty(args.replicates)
    boot_seq = np.empty(args.replicates)

    # Identical resampled peptide groups for both models.
    for start in range(0, args.replicates, 200):
        end = min(start + 200, args.replicates)

        sampled = rng.integers(
            0,
            n_groups,
            size=(end - start, n_groups),
        )

        denominator = counts[sampled].sum(axis=1)

        boot_af3[start:end] = (
            sums_af3[sampled].sum(axis=1) / denominator
        )
        boot_seq[start:end] = (
            sums_seq[sampled].sum(axis=1) / denominator
        )

    boot_delta = boot_af3 - boot_seq

    observed_af3 = float(errors_af3.mean())
    observed_seq = float(errors_seq.mean())

    def summarise(estimate, samples):
        return {
            "estimate": float(estimate),
            "bootstrap_sd": float(
                samples.std(ddof=1)
            ),
            "percentile_95_ci": [
                float(x)
                for x in np.quantile(
                    samples, [0.025, 0.975]
                )
            ],
        }

    results = {
        "analysis": "Paired peptide-cluster bootstrap",
        "validation_observations": len(y),
        "peptide_clusters": n_groups,
        "bootstrap_replicates": args.replicates,
        "bootstrap_seed": args.seed,
        "af3_ca_contact_gnn": summarise(
            observed_af3, boot_af3
        ),
        "sequence_edge_gnn": summarise(
            observed_seq, boot_seq
        ),
        "difference_af3_minus_sequence": summarise(
            observed_af3 - observed_seq,
            boot_delta,
        ),
        "bootstrap_fraction_af3_better": float(
            np.mean(boot_delta < 0)
        ),
        "test_evaluated": False,
        "note": (
            "Confidence intervals are conditional on the "
            "fixed trained ensembles and validation-selected "
            "hyperparameters. They do not correct for "
            "hyperparameter-selection optimism."
        ),
    }

    args.output.mkdir(parents=True, exist_ok=True)

    (
        args.output / "paired_bootstrap_summary.json"
    ).write_text(json.dumps(results, indent=2) + "\n")

    pd.DataFrame({
        "af3_contact_mae": boot_af3,
        "sequence_edge_mae": boot_seq,
        "difference_af3_minus_sequence": boot_delta,
    }).to_csv(
        args.output / "paired_bootstrap_replicates.csv",
        index=False,
    )

    print(json.dumps(results, indent=2))
    print("Saved to:", args.output)


def main():
    p = argparse.ArgumentParser(description=__doc__)

    p.add_argument(
        "--af3",
        type=Path,
        default=DEFAULT_AF3,
    )
    p.add_argument(
        "--sequence-edge",
        type=Path,
        default=DEFAULT_SEQ,
    )
    p.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUT,
    )
    p.add_argument(
        "--replicates",
        type=int,
        default=5000,
    )
    p.add_argument(
        "--seed",
        type=int,
        default=2026,
    )

    args = p.parse_args()

    if args.replicates < 100 or args.seed < 0:
        p.error("Invalid bootstrap parameters")

    run(args)


if __name__ == "__main__":
    main()
