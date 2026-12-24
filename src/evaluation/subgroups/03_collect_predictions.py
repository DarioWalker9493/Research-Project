#!/usr/bin/env python3

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


OUT = Path("figures/subgroups/validation/data")

CONFIG = Path("configs/model_selection")

BASELINE_MANIFEST = Path(
    "figures/baseline/validation/data/selection_manifest.json"
)

SEQUENCE_SELECTION = Path(
    "figures/sequence/validation/data/selection_manifest.json"
)

SEQUENCE_BASE = (
    CONFIG / "homology60_sequence_base_models.json"
)

SEQUENCE_EQUAL = (
    CONFIG / "homology60_sequence_equal_weight_ensembles.json"
)

SEQUENCE_STACK = (
    CONFIG / "homology60_sequence_ridge_stacking_refined.json"
)

SEQUENCE_METRICS = Path(
    "figures/sequence/validation/data/sequence_validation_metrics.csv"
)

KEYS = [
    "dbaasp_id",
    "sequence",
    "ncbi_species_taxid",
    "peptide_group_id",
]

TARGET = "log10_mic_ug_ml"
GROUP = "homology_cluster_id"

SEEDS = [42, 123, 456, 789, 2026]

sources = {}


def sha(path):
    return hashlib.sha256(
        Path(path).read_bytes()
    ).hexdigest()


def verify(path, expected=None):

    path = Path(path)

    digest = sha(path)

    if expected is not None:
        assert digest == expected, path

    sources[str(path)] = digest

    return path


def read_json(path):

    return json.loads(
        Path(path).read_text()
    )


# ==================================================
# Frozen subgroup population
# ==================================================

subgroup_manifest = read_json(
    verify(OUT / "subgroup_manifest.json")
)

assert subgroup_manifest["status"] == "PASS"
assert subgroup_manifest["split"] == "validation"
assert subgroup_manifest["test_evaluated"] is False

for path, checksum in subgroup_manifest[
    "output_sha256"
].items():

    verify(path, checksum)

reference = pd.read_csv(
    OUT / "validation_subgroups.csv",
    dtype=str,
)

assert len(reference) == 3467

assert reference["sequence"].nunique() == 898
assert reference[GROUP].nunique() == 336

assert np.array_equal(
    reference["observation_index"].astype(int),
    np.arange(len(reference)),
)

assert not reference[
    KEYS + [TARGET]
].duplicated().any()

y = reference[TARGET].astype(float).to_numpy()

assert np.isfinite(y).all()

columns = {}

registry = []


# ==================================================
# Prediction alignment
# ==================================================

def load_predictions(path, checksum=None):

    pred = pd.read_csv(
        verify(path, checksum),
        dtype=str,
    )

    assert len(pred) == len(reference), path

    for key in KEYS:

        assert pred[key].equals(
            reference[key]
        ), (path, key)

    np.testing.assert_allclose(
        pred[TARGET].astype(float),
        y,
        atol=1e-8,
        rtol=0,
    )

    if GROUP in pred.columns:

        assert pred[GROUP].equals(
            reference[GROUP]
        ), path

    return pred


def register(
    model_id,
    name,
    family,
    model_group,
    context,
    evaluation,
    prediction,
    unique_fits=None,
    seed_frame=None,
):

    prediction = np.asarray(
        prediction,
        dtype=float,
    )

    assert model_id not in columns
    assert prediction.shape == y.shape
    assert np.isfinite(prediction).all()

    columns[model_id] = prediction

    seed_columns = []

    expected_seed_columns = [
        f"prediction_seed_{seed}"
        for seed in SEEDS
    ]

    if seed_frame is not None:

        available = [
            c for c in expected_seed_columns
            if c in seed_frame.columns
        ]

        if available:

            assert len(available) == len(SEEDS), model_id
            assert unique_fits == len(SEEDS), model_id

            seed_matrix = (
                seed_frame[available]
                .astype(float)
                .to_numpy()
            )

            assert np.isfinite(seed_matrix).all()

            np.testing.assert_allclose(
                seed_matrix.mean(axis=1),
                prediction,
                atol=2e-6,
                rtol=0,
            )

            for j, seed in enumerate(SEEDS):

                column = f"{model_id}_seed_{seed}"

                columns[column] = seed_matrix[:, j]

                seed_columns.append(column)

    mae = float(
        np.mean(np.abs(y - prediction))
    )

    registry.append({
        "model_id": model_id,
        "model_name": name,
        "family": family,
        "model_group": model_group,
        "context": context,
        "evaluation": evaluation,
        "unique_fits": unique_fits,
        "available_seed_predictions": len(seed_columns),
        "seed_columns": json.dumps(seed_columns),
        "validation_mae": mae,
    })

    print(
        f"{model_id:4s} | "
        f"{name:35s} | "
        f"MAE={mae:.6f} | "
        f"Seeds={len(seed_columns)}"
    )

    return mae


# ==================================================
# Baseline models
# ==================================================

selection = read_json(
    verify(SEQUENCE_SELECTION)
)

assert selection["status"] == "PASS"
assert selection["test_evaluated"] is False

baseline = read_json(
    verify(
        BASELINE_MANIFEST,
        selection["source_sha256"][str(BASELINE_MANIFEST)],
    )
)

assert baseline["test_evaluated"] is False

assert baseline["dataset_sha256"] == (
    subgroup_manifest["dataset_sha256"]
)

baseline_names = {
    "mean": "Global Mean",
    "ridge": "Ridge",
    "kmer": "k-mer Ridge",
    "random_forest": "Random Forest",
    "xgboost": "XGBoost",
}

context_names = {
    "none": "No context",
    "gram": "Gram",
    "species": "Species",
}

baseline_lookup = {}

print("\n===== BASELINE MODELS =====")

for i, row in enumerate(
    baseline["selected_models"]
):

    model_id = f"B{i}"

    model = row["model"]
    context = row["context"]

    directory = Path(
        row["artifact_directory"]
    )

    summary = read_json(
        verify(
            directory / "validation_summary.json",
            row["summary_sha256"],
        )
    )

    assert summary["test_evaluated"] is False

    if model == "mean":

        metrics = read_json(
            verify(
                directory / "metrics.json",
                row["metrics_sha256"],
            )
        )

        assert metrics["model"]["training_split"] == "train"

        constant = metrics["model"][
            "prediction_log10_mic_ug_ml"
        ]

        prediction = np.full(
            len(y),
            constant,
        )

        pred = None

        name = "Global Mean"

        evaluation = "constant_prediction"

    else:

        pred = load_predictions(
            directory / "validation_deep_ensemble_predictions.csv"
        )

        prediction = pred[
            "prediction_mean"
        ].astype(float).to_numpy()

        name = (
            baseline_names[model]
            + " ("
            + context_names[context]
            + ")"
        )

        evaluation = "seed_averaged_prediction"

    mae = register(
        model_id=model_id,
        name=name,
        family="baseline",
        model_group=baseline_names[model],
        context=context,
        evaluation=evaluation,
        prediction=prediction,
        unique_fits=int(row["unique_fits"]),
        seed_frame=pred,
    )

    np.testing.assert_allclose(
        mae,
        summary["ensemble_validation_metrics"]["mae"],
        atol=2e-6,
        rtol=0,
    )

    baseline_lookup[(model, context)] = model_id

assert len(baseline_lookup) == 13


# ==================================================
# Sequence source manifests
# ==================================================

def sequence_manifest(path):

    manifest = read_json(
        verify(
            path,
            selection["source_sha256"][str(path)],
        )
    )

    assert manifest["test_evaluated"] is False

    assert manifest["dataset_sha256"] == (
        subgroup_manifest["dataset_sha256"]
    )

    return manifest


base = sequence_manifest(SEQUENCE_BASE)
equal = sequence_manifest(SEQUENCE_EQUAL)
stack = sequence_manifest(SEQUENCE_STACK)

base_predictions = load_predictions(
    base["prediction_matrix"],
    base["prediction_matrix_sha256"],
)

equal_predictions = load_predictions(
    equal["prediction_path"],
    equal["prediction_sha256"],
)

stack_predictions = load_predictions(
    stack["prediction_path"],
    stack["prediction_sha256"],
)

published_metrics = pd.read_csv(
    verify(SEQUENCE_METRICS)
).set_index("model_id")

print("\n===== SEQUENCE MODELS =====")


def sequence_register(
    model_id,
    prediction,
    unique_fits=None,
    seed_frame=None,
):

    row = published_metrics.loc[model_id]

    mae = register(
        model_id=model_id,
        name=row["model_name"],
        family="sequence",
        model_group=row["model_group"],
        context=(
            "none" if model_id == "S0"
            else "species"
        ),
        evaluation=row["evaluation"],
        prediction=prediction,
        unique_fits=unique_fits,
        seed_frame=seed_frame,
    )

    np.testing.assert_allclose(
        mae,
        float(row["mae"]),
        atol=2e-6,
        rtol=0,
    )


# S0: constant baseline

mean_id = baseline_lookup[("mean", "none")]

sequence_register(
    "S0",
    columns[mean_id],
    unique_fits=1,
)


# S1-S12: base models

for row in base["selected_models"]:

    model_id = row["model_id"]

    pred = load_predictions(
        row["prediction_path"],
        row["prediction_sha256"],
    )

    prediction = base_predictions[
        model_id
    ].astype(float).to_numpy()

    np.testing.assert_allclose(
        prediction,
        pred["prediction_mean"].astype(float),
        atol=2e-6,
        rtol=0,
    )

    sequence_register(
        model_id,
        prediction,
        unique_fits=int(row["unique_fits"]),
        seed_frame=pred,
    )


# S13-S15: fixed equal-weight ensembles

for model_id in ["S13", "S14", "S15"]:

    sequence_register(
        model_id,
        equal_predictions[
            model_id
        ].astype(float).to_numpy(),
    )


# S16: grouped out-of-fold selection

sequence_register(
    "S16",
    equal_predictions[
        "S16_grouped_oof"
    ].astype(float).to_numpy(),
)


# S17: nested grouped out-of-fold stacking

sequence_register(
    "S17",
    stack_predictions[
        "S17_nested_oof"
    ].astype(float).to_numpy(),
)


# ==================================================
# Cross-family consistency
# ==================================================

for model_id, model in [
    ("S1", "ridge"),
    ("S2", "kmer"),
    ("S3", "random_forest"),
    ("S4", "xgboost"),
]:

    baseline_id = baseline_lookup[
        (model, "species")
    ]

    np.testing.assert_allclose(
        columns[model_id],
        columns[baseline_id],
        atol=2e-6,
        rtol=0,
    )

print("\nBASELINE_SEQUENCE_CONSISTENCY: PASS")


# ==================================================
# Write prediction matrix
# ==================================================

models = pd.DataFrame(registry)

assert models["model_id"].is_unique
assert len(models) == 31

assert models["family"].value_counts().to_dict() == {
    "sequence": 18,
    "baseline": 13,
}

predictions = pd.concat(
    [
        reference[
            ["observation_index"] + KEYS + [TARGET, GROUP]
        ],
        pd.DataFrame(columns),
    ],
    axis=1,
)

pred_path = OUT / "validation_predictions.csv"
models_path = OUT / "model_registry.csv"
manifest_path = OUT / "prediction_manifest.json"

for path in [
    pred_path,
    models_path,
    manifest_path,
]:

    assert not path.exists(), path

predictions.to_csv(
    pred_path,
    index=False,
)

models.to_csv(
    models_path,
    index=False,
)

manifest = {
    "status": "PASS",
    "split": "validation",
    "test_evaluated": False,
    "n_observations": len(reference),
    "n_model_variants": len(models),
    "reference_seeds": SEEDS,
    "baseline_global_mean": mean_id,
    "baseline_species_ridge": baseline_lookup[
        ("ridge", "species")
    ],
    "source_sha256": sources,
    "output_sha256": {
        str(pred_path): sha(pred_path),
        str(models_path): sha(models_path),
    },
}

manifest_path.write_text(
    json.dumps(
        manifest,
        indent=2,
    ) + "\n"
)

print("\n===== COLLECTION SUMMARY =====")

print(
    models.groupby("family")[
        "model_id"
    ].count()
)

print("\nPREDICTION_ALIGNMENT: PASS")
print("PUBLISHED_VALIDATION_MAE: PASS")
print("PREDICTION_COLLECTION: PASS")
print("TEST_NOT_EVALUATED: PASS")
