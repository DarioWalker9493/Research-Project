#!/usr/bin/env python3

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path("dataset/split/homology_split")

DATASET = ROOT / "mic_observations.csv"
PEPTIDES = ROOT / "peptide_split_manifest.csv"

BASELINE = Path(
    "figures/baseline/validation/data/selection_manifest.json"
)

CONFIG = Path("configs/model_selection")

SEQUENCE = CONFIG / "homology60_sequence_base_models.json"

EQUAL = (
    CONFIG / "homology60_sequence_equal_weight_ensembles.json"
)

STACK = (
    CONFIG / "homology60_sequence_ridge_stacking_refined.json"
)

EXPECTED_SHA = (
    "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970"
    "bfcd081fd5931f766311d7cbb27db35"
)

KEYS = [
    "dbaasp_id",
    "sequence",
    "ncbi_species_taxid",
    "peptide_group_id",
]

TARGET = "log10_mic_ug_ml"
GROUP = "homology_cluster_id"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    return json.loads(path.read_text())


assert sha(DATASET) == EXPECTED_SHA

df = pd.read_csv(DATASET, dtype=str)

val = df.loc[
    df["split"].isin(["val", "validation"])
].reset_index(drop=True)

assert len(val) == 3467
assert val["sequence"].nunique() == 898
assert val[GROUP].nunique() == 336

assert df.groupby(GROUP)["split"].nunique().max() == 1

print("\n===== VALIDATION POPULATION =====")

print("MIC observations:", len(val))
print("Unique sequences:", val["sequence"].nunique())
print("Homology clusters:", val[GROUP].nunique())
print("Species:", val["ncbi_species_taxid"].nunique())

print("\n===== DATASET COLUMNS =====")

for column in df.columns:
    print(column)

print("\n===== PEPTIDE MANIFEST COLUMNS =====")

peptides = pd.read_csv(
    PEPTIDES,
    dtype=str,
)

for column in peptides.columns:
    print(column)

print("\n===== VALIDATION SUBGROUPS =====")

for column in [
    "gram_stain",
    "af3_group",
    "n_terminal_modified",
    "c_terminal_modified",
    "disulfide_bond_count",
]:

    if column in val.columns:
        print(f"\n--- {column} ---")
        print(val[column].value_counts(dropna=False))
    else:
        print(f"\n{column}: NOT IN OBSERVATION TABLE")

print("\n===== SPECIES COVERAGE =====")

coverage = val.groupby("ncbi_species").agg(
    observations=("dbaasp_id", "size"),
    peptides=("sequence", "nunique"),
    clusters=(GROUP, "nunique"),
)

print(
    coverage.sort_values(
        "observations",
        ascending=False,
    ).head(20).to_string()
)

print("\n===== POTENTIAL CHARGE COLUMNS =====")

for column in list(df.columns) + list(peptides.columns):
    if "charge" in column.lower():
        print(column)

print("\n===== BASELINE PREDICTIONS =====")

baseline = read_json(BASELINE)

assert baseline["dataset_sha256"] == EXPECTED_SHA
assert baseline["test_evaluated"] is False

issues = []


def check_predictions(path):

    path = Path(path)

    if not path.is_file():
        issues.append(f"MISSING: {path}")
        print("MISSING:", path)
        return

    pred = pd.read_csv(path, dtype=str)

    assert len(pred) == len(val), path

    for key in KEYS:
        assert pred[key].equals(val[key]), (path, key)

    np.testing.assert_allclose(
        pred[TARGET].astype(float),
        val[TARGET].astype(float),
        atol=1e-8,
        rtol=0,
    )

    print("PASS:", path)
    print("Columns:", pred.columns.tolist())


for row in baseline["selected_models"]:

    directory = Path(row["artifact_directory"])

    print(f"\n{row['model']} | {row['context']}")

    if row["model"] == "mean":

        metrics_path = directory / "metrics.json"

        assert sha(metrics_path) == row["metrics_sha256"]

        metrics = read_json(metrics_path)

        assert metrics["model"]["training_split"] == "train"

        print(
            "Training mean:",
            metrics["model"]["prediction_log10_mic_ug_ml"],
        )

        continue

    summary = directory / "validation_summary.json"

    assert sha(summary) == row["summary_sha256"]

    check_predictions(
        directory / "validation_deep_ensemble_predictions.csv"
    )

    print(
        "Available prediction files:",
        sorted(
            str(p.relative_to(directory))
            for p in directory.rglob("*prediction*.csv")
        ),
    )

print("\n===== SEQUENCE PREDICTIONS =====")

sequence = read_json(SEQUENCE)
equal = read_json(EQUAL)
stack = read_json(STACK)

for manifest in (sequence, equal, stack):
    assert manifest["dataset_sha256"] == EXPECTED_SHA
    assert manifest["test_evaluated"] is False

for path, checksum in [
    (
        sequence["prediction_matrix"],
        sequence["prediction_matrix_sha256"],
    ),
    (
        equal["prediction_path"],
        equal["prediction_sha256"],
    ),
    (
        stack["prediction_path"],
        stack["prediction_sha256"],
    ),
]:

    if Path(path).is_file():
        assert sha(Path(path)) == checksum

    check_predictions(path)

print("\n===== PAIRWISE IDENTITY =====")

pairwise = ROOT / "pairwise_identity"

for path in sorted(pairwise.glob("*")):

    if path.is_file():

        print(path.name, path.stat().st_size)

        if path.suffix == ".csv":
            print(
                "Columns:",
                pd.read_csv(path, nrows=0).columns.tolist(),
            )

print("\n===== PREFLIGHT SUMMARY =====")

if issues:
    print("\n".join(issues))
    raise SystemExit("SUBGROUP_PREFLIGHT: REVIEW")

print("DATASET_INTEGRITY: PASS")
print("PREDICTION_ALIGNMENT: PASS")
print("TEST_NOT_EVALUATED: PASS")
print("SUBGROUP_PREFLIGHT: PASS")
