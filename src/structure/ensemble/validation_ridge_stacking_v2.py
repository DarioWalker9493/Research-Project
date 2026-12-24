#!/usr/bin/env python3

import argparse
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from src.structure.ensemble.validation_ensemble_v2 import (
    BASE_MANIFEST,
    IDS,
    KEYS,
    TARGET,
    GROUP,
    load_inputs,
    metrics,
    sha,
)


OUT = Path(
    "artifacts/gnn/homology60_v1/"
    "ensembles/species/v2/ridge_stacking"
)

MANIFEST = Path(
    "configs/model_selection/"
    "homology60_structure_ridge_stacking_v2.json"
)

ALPHAS = [
    0.0001,
    0.001,
    0.01,
    0.1,
    1.0,
    10.0,
    100.0,
    1000.0,
]

N_FOLDS = 5


def build_model(alpha):

    return Pipeline([
        ("scaler", StandardScaler()),
        ("ridge", Ridge(alpha=alpha)),
    ])


def grouped_predictions(X, y, groups, alpha):

    splitter = GroupKFold(n_splits=N_FOLDS)

    predictions = np.full(len(y), np.nan)

    for train_idx, val_idx in splitter.split(
        X, y, groups
    ):

        assert not (
            set(groups[train_idx]) &
            set(groups[val_idx])
        )

        model = build_model(alpha)

        model.fit(
            X[train_idx],
            y[train_idx],
        )

        predictions[val_idx] = model.predict(
            X[val_idx]
        )

    assert np.isfinite(predictions).all()

    return predictions


def select_alpha(X, y, groups):

    results = []

    for alpha in ALPHAS:

        p = grouped_predictions(
            X, y, groups, alpha
        )

        results.append({
            "alpha": alpha,
            **metrics(y, p),
        })

    results.sort(
        key=lambda row: (
            row["mae"],
            row["rmse"],
            row["alpha"],
        )
    )

    return results[0]["alpha"], results


def main():

    global OUT, MANIFEST, ALPHAS

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--grid",
        choices=["initial", "refined"],
        default="initial",
    )

    args = parser.parse_args()

    if args.grid == "refined":

        ALPHAS = sorted(set(
            ALPHAS + [30.0, 300.0, 3000.0, 10000.0]
        ))

        OUT = OUT.with_name("ridge_stacking_refined")

        MANIFEST = MANIFEST.with_name(
            "homology60_structure_ridge_stacking_refined_v2.json"
        )

    assert not OUT.exists()
    assert not MANIFEST.exists()

    matrix, X, y, groups, base_manifest = load_inputs()

    print("Validation observations:", len(y))
    print("Base models:", len(IDS))
    print("Homology clusters:", len(np.unique(groups)))

    outer_cv = GroupKFold(n_splits=N_FOLDS)

    oof = np.full(len(y), np.nan)

    assignments = np.full(
        len(y),
        -1,
        dtype=int,
    )

    folds = []

    print("\n===== NESTED GROUPED CROSS-VALIDATION =====")

    for fold, (train_idx, val_idx) in enumerate(
        outer_cv.split(X, y, groups),
        start=1,
    ):

        assert not (
            set(groups[train_idx]) &
            set(groups[val_idx])
        )

        # Alpha selection only on outer-training groups.

        alpha, inner_results = select_alpha(
            X[train_idx],
            y[train_idx],
            groups[train_idx],
        )

        model = build_model(alpha)

        model.fit(
            X[train_idx],
            y[train_idx],
        )

        p = model.predict(X[val_idx])

        oof[val_idx] = p
        assignments[val_idx] = fold

        fold_metrics = metrics(y[val_idx], p)

        folds.append({
            "fold": fold,
            "selected_alpha": alpha,
            "train_observations": len(train_idx),
            "validation_observations": len(val_idx),
            "train_groups": len(np.unique(groups[train_idx])),
            "validation_groups": len(np.unique(groups[val_idx])),
            "inner_search": inner_results,
            "metrics": fold_metrics,
        })

        print(
            f"Fold {fold} | "
            f"alpha={alpha:g} | "
            f"MAE={fold_metrics['mae']:.6f}"
        )

    assert np.isfinite(oof).all()
    assert (assignments > 0).all()

    nested_metrics = metrics(y, oof)

    # Select hyperparameter for the final stacking model
    # using all validation groups.

    final_alpha, alpha_search = select_alpha(
        X,
        y,
        groups,
    )

    final_model = build_model(final_alpha)

    final_model.fit(X, y)

    # Convert standardized Ridge coefficients into
    # coefficients on the original prediction scale.

    scaler = final_model.named_steps["scaler"]
    ridge = final_model.named_steps["ridge"]

    coefficients = ridge.coef_ / scaler.scale_

    intercept = float(
        ridge.intercept_
        - np.dot(coefficients, scaler.mean_)
    )

    reconstructed = (
        intercept + X @ coefficients
    )

    assert np.allclose(
        reconstructed,
        final_model.predict(X),
        atol=1e-10,
        rtol=1e-10,
    )

    OUT.mkdir(parents=True, exist_ok=False)

    model_path = OUT / "stacking_model.joblib"

    joblib.dump(final_model, model_path)

    output = matrix[
        KEYS + [GROUP, TARGET]
    ].copy()

    output["G12_nested_oof"] = oof
    output["outer_fold"] = assignments

    prediction_path = OUT / "validation_predictions.csv"

    output.to_csv(
        prediction_path,
        index=False,
    )

    pd.DataFrame(alpha_search).to_csv(
        OUT / "alpha_search.csv",
        index=False,
    )

    weights = {
        model_id: float(coef)
        for model_id, coef in zip(
            IDS,
            coefficients,
        )
    }

    manifest = {
        "model_id": "G12",
        "search_stage": args.grid,
        "model_type": "ridge_stacking",
        "context": "species",
        "base_manifest": str(BASE_MANIFEST),
        "base_manifest_sha256": sha(BASE_MANIFEST),
        "dataset_sha256": base_manifest["dataset_sha256"],
        "members": IDS,
        "group_column": GROUP,
        "homology_clusters": len(np.unique(groups)),
        "outer_folds": N_FOLDS,
        "inner_folds": N_FOLDS,
        "alpha_grid": ALPHAS,
        "selected_final_alpha": final_alpha,
        "coefficients": weights,
        "intercept": intercept,
        "nested_grouped_oof_metrics": nested_metrics,
        "final_alpha_search": alpha_search,
        "fold_results": folds,
        "model_path": str(model_path),
        "model_sha256": sha(model_path),
        "prediction_path": str(prediction_path),
        "prediction_sha256": sha(prediction_path),
        "test_evaluated": False,
        "note": (
            "Nested grouped CV evaluates meta-model fitting "
            "and alpha selection conditional on base models "
            "previously selected on the same validation set."
        ),
    }

    MANIFEST.write_text(
        json.dumps(manifest, indent=2) + "\n"
    )

    print("\n===== G12 NESTED OOF RESULTS =====")

    for key, value in nested_metrics.items():

        print(f"{key:<12}: {value:.6f}")

    print("\nFinal selected alpha:", final_alpha)

    print("\n===== FINAL STACKING COEFFICIENTS =====")

    for model_id, coef in weights.items():

        print(f"{model_id:<5} {coef:>10.6f}")

    print(f"Intercept: {intercept:.6f}")

    print("\nRIDGE_STACKING: PASS")
    print("NESTED_HOMOLOGY_GROUPED_CV: PASS")
    print("TEST_NOT_EVALUATED: PASS")


if __name__ == "__main__":

    main()
