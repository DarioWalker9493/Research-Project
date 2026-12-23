#!/usr/bin/env python3

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


DATASET = Path(
    "dataset/split/homology_split/mic_observations.csv"
)

BASELINE_MANIFEST = Path(
    "figures/baseline/validation/data/selection_manifest.json"
)

BASE = Path("artifacts/sequence/homology60_v1")

OUT = BASE / "ensembles/species"

MANIFEST = Path(
    "configs/model_selection/homology60_sequence_base_models.json"
)

MATRIX_PATH = OUT / "base_validation_predictions.csv"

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

SEEDS = [42, 123, 456, 789, 2026]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


assert not MATRIX_PATH.exists()
assert not MANIFEST.exists()
assert sha(DATASET) == EXPECTED_SHA

df = pd.read_csv(DATASET, dtype=str)

reference = df.loc[
    df["split"].isin(["val", "validation"]),
    KEYS + [TARGET],
].reset_index(drop=True)

assert len(reference) == 3467
assert reference["sequence"].nunique() == 898
assert not reference.duplicated().any()

y = reference[TARGET].astype(float).to_numpy()

assert np.isfinite(y).all()

baseline = json.loads(BASELINE_MANIFEST.read_text())

assert baseline["dataset_sha256"] == EXPECTED_SHA
assert baseline["test_evaluated"] is False

baseline_ids = {
    "ridge": "S1",
    "kmer": "S2",
    "random_forest": "S3",
    "xgboost": "S4",
}

paths = {}

baseline_hashes = {}

for row in baseline["selected_models"]:

    if row["context"] != "species":
        continue

    if row["model"] not in baseline_ids:
        continue

    model_id = baseline_ids[row["model"]]

    paths[model_id] = Path(row["artifact_directory"])

    baseline_hashes[model_id] = row["summary_sha256"]

paths.update({
    "S5": BASE / "refine/esm_ridge/species",
    "S6": BASE / "refine/esm_rf/species/rank_2",
    "S7": BASE / "refine/esm_xgb/species/rank_1",
    "S8": BASE / "refine/esm_mlp/species/config_3",
    "S9": BASE / "refine/esm_kmer_ridge/species",
    "S10": BASE / "refine/esm_kmer_rf/species/rank_1",
    "S11": BASE / "refine/esm_kmer_xgb/species/rank_2",
    "S12": BASE / "refine/esm_kmer_mlp/species/config_3",
})

assert set(paths) == {
    f"S{i}" for i in range(1, 13)
}

names = {
    "S1": "Ridge",
    "S2": "k-mer Ridge",
    "S3": "Random Forest",
    "S4": "XGBoost",
    "S5": "ESM Ridge",
    "S6": "ESM Random Forest",
    "S7": "ESM XGBoost",
    "S8": "ESM MLP",
    "S9": "ESM + k-mer Ridge",
    "S10": "ESM + k-mer Random Forest",
    "S11": "ESM + k-mer XGBoost",
    "S12": "ESM + k-mer MLP",
}

deterministic = {"S1", "S2", "S5", "S9"}

matrix = reference.copy()
matrix[TARGET] = y

selected = []

print(
    f"{'ID':<5} {'Model':<28} "
    f"{'Mean MAE':>10} {'SD':>9} {'Ens. MAE':>10}"
)

for i in range(1, 13):

    model_id = f"S{i}"
    directory = paths[model_id]

    summary_path = directory / "validation_summary.json"

    prediction_path = (
        directory / "validation_deep_ensemble_predictions.csv"
    )

    assert summary_path.is_file(), summary_path
    assert prediction_path.is_file(), prediction_path

    if model_id in baseline_hashes:

        assert sha(summary_path) == baseline_hashes[model_id]

    r = json.loads(summary_path.read_text())

    assert r["train_observations"] == 27805
    assert r["validation_observations"] == 3467
    assert r["test_evaluated"] is False

    expected_fits = 1 if model_id in deterministic else 5

    fit_key = {
        "S1": "unique_fits_at_selected_alpha",
        "S2": "unique_fits_at_selected_configuration",
    }.get(model_id, "unique_fits")

    assert r[fit_key] == expected_fits, (
        model_id, fit_key, r[fit_key]
    )

    pred = pd.read_csv(prediction_path, dtype=str)

    assert len(pred) == len(reference)

    for key in KEYS:

        assert reference[key].equals(pred[key]), (
            model_id, key
        )

    assert np.allclose(
        y,
        pred[TARGET].astype(float),
        atol=1e-8,
        rtol=0,
    )

    p = pred["prediction_mean"].astype(float).to_numpy()

    assert np.isfinite(p).all()

    mae = float(np.mean(np.abs(y - p)))

    assert np.isclose(
        mae,
        r["ensemble_validation_metrics"]["mae"],
        atol=1e-6,
        rtol=0,
    )

    matrix[model_id] = p

    selected.append({
        "model_id": model_id,
        "model_name": names[model_id],
        "context": "species",
        "artifact_directory": str(directory),
        "prediction_path": str(prediction_path),
        "prediction_sha256": sha(prediction_path),
        "summary_sha256": sha(summary_path),
        "unique_fits": expected_fits,
        "mean_validation_mae": r["mean_validation_mae"],
        "sd_validation_mae": r["sd_validation_mae_across_seeds"],
        "ensemble_validation_mae": mae,
    })

    print(
        f"{model_id:<5} {names[model_id]:<28} "
        f"{r['mean_validation_mae']:>10.4f} "
        f"{r['sd_validation_mae_across_seeds']:>9.4f} "
        f"{mae:>10.4f}"
    )

OUT.mkdir(parents=True, exist_ok=True)

matrix.to_csv(MATRIX_PATH, index=False)

manifest = {
    "dataset_sha256": EXPECTED_SHA,
    "dataset": str(DATASET),
    "context": "species",
    "selection_metric": "mean_validation_mae",
    "reference_seeds": SEEDS,
    "validation_observations": 3467,
    "validation_peptides": 898,
    "prediction_matrix": str(MATRIX_PATH),
    "prediction_matrix_sha256": sha(MATRIX_PATH),
    "test_evaluated": False,
    "selected_models": selected,
}

MANIFEST.write_text(
    json.dumps(manifest, indent=2) + "\n"
)

print("\nSaved:", MATRIX_PATH)
print("Saved:", MANIFEST)

print("\nDataset columns:")
print(df.columns.tolist())

split_manifest = DATASET.parent / "peptide_split_manifest.csv"

if split_manifest.is_file():

    print("\nPeptide split manifest columns:")

    print(
        pd.read_csv(
            split_manifest,
            nrows=0,
        ).columns.tolist()
    )

print("\nPREDICTION_ALIGNMENT: PASS")
print("ALL_12_SEQUENCE_BASE_MODELS: PASS")
print("TEST_NOT_EVALUATED: PASS")
