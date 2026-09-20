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

from validation_ensemble_sweep import (
    CANDIDATE_ORDER,
    IDENTIFIER_COLUMNS,
    MODEL_DEFINITIONS,
    TARGET_COLUMN,
    add_amino_acid_composition,
    calculate_metrics,
    load_esm_mlp_predictions,
    load_pipeline_predictions,
    load_saved_predictions,
)


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/ridge_stacking_species"
)

RANDOM_STATE = 42

ALPHAS = [
    1e-4,
    1e-3,
    1e-2,
    1e-1,
    1.0,
    10.0,
    100.0,
    1000.0,
]

N_FOLDS = 5


def build_ridge(
    alpha: float,
) -> Pipeline:
    """
    Standardize the six base-model predictions and
    fit a regularized linear meta-model.
    """

    return Pipeline(
        steps=[
            (
                "scaler",
                StandardScaler(),
            ),
            (
                "ridge",
                Ridge(
                    alpha=alpha,
                ),
            ),
        ]
    )


def load_base_predictions(
    validation_df: pd.DataFrame,
    mlp_batch_size: int,
) -> dict[str, np.ndarray]:
    """
    Reconstruct/load predictions for the exact same
    six species-aware models used in the equal-weight
    ensemble sweep.
    """

    classical_df = (
        add_amino_acid_composition(
            validation_df
        )
    )

    predictions = {}

    for model_name in CANDIDATE_ORDER:
        definition = (
            MODEL_DEFINITIONS[
                model_name
            ]
        )

        source_type = (
            definition[
                "source_type"
            ]
        )

        if source_type == "sklearn_pipeline":
            print(
                f"Predicting: {model_name}"
            )

            predictions[
                model_name
            ] = load_pipeline_predictions(
                model_path=Path(
                    definition[
                        "model_path"
                    ]
                ),
                validation_features=(
                    classical_df
                ),
                model_name=model_name,
            )

        elif source_type == "saved_predictions":
            print(
                f"Loading:    {model_name}"
            )

            predictions[
                model_name
            ] = load_saved_predictions(
                prediction_path=Path(
                    definition[
                        "prediction_path"
                    ]
                ),
                validation_df=(
                    validation_df
                ),
                model_name=model_name,
            )

        elif source_type == "esm_mlp_artifact":
            print(
                f"Rebuilding: {model_name}"
            )

            predictions[
                model_name
            ] = load_esm_mlp_predictions(
                model_path=Path(
                    definition[
                        "model_path"
                    ]
                ),
                preprocessing_path=Path(
                    definition[
                        "preprocessing_path"
                    ]
                ),
                validation_df=(
                    validation_df
                ),
                batch_size=(
                    mlp_batch_size
                ),
            )

        else:
            raise ValueError(
                f"Unsupported source type for "
                f"{model_name}: "
                f"{source_type}"
            )

    return predictions


def grouped_oof_predictions(
    X: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    alpha: float,
    n_folds: int,
) -> np.ndarray:
    """
    Generate group-separated OOF predictions for one
    fixed Ridge alpha.
    """

    splitter = GroupKFold(
        n_splits=n_folds
    )

    predictions = np.full(
        len(y),
        np.nan,
        dtype=float,
    )

    for train_indices, validation_indices in (
        splitter.split(
            X,
            y,
            groups,
        )
    ):
        model = build_ridge(
            alpha=alpha
        )

        model.fit(
            X[train_indices],
            y[train_indices],
        )

        predictions[
            validation_indices
        ] = model.predict(
            X[
                validation_indices
            ]
        )

    if not np.isfinite(
        predictions
    ).all():
        raise RuntimeError(
            "OOF predictions contain "
            "non-finite values."
        )

    return predictions


def choose_alpha(
    X: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    n_folds: int,
) -> tuple[
    float,
    list[dict],
]:
    """
    Select alpha by grouped OOF validation.

    Deterministic tie breaking:
      1. lowest MAE
      2. lowest RMSE
      3. highest Spearman
      4. lowest alpha
    """

    results = []

    for alpha in ALPHAS:
        predictions = (
            grouped_oof_predictions(
                X=X,
                y=y,
                groups=groups,
                alpha=alpha,
                n_folds=n_folds,
            )
        )

        metrics = calculate_metrics(
            y_true=y,
            y_pred=predictions,
        )

        results.append(
            {
                "alpha": float(
                    alpha
                ),
                **metrics,
            }
        )

    results = sorted(
        results,
        key=lambda row: (
            row["mae"],
            row["rmse"],
            -row["spearman"],
            row["alpha"],
        ),
    )

    return (
        float(
            results[0]["alpha"]
        ),
        results,
    )


def nested_grouped_cv(
    X: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    n_folds: int,
) -> tuple[
    np.ndarray,
    list[dict],
]:
    """
    Nested grouped CV.

    The inner CV selects Ridge alpha.
    The outer fold supplies predictions never used
    for that fold's alpha selection.
    """

    outer_splitter = GroupKFold(
        n_splits=n_folds
    )

    outer_predictions = np.full(
        len(y),
        np.nan,
        dtype=float,
    )

    fold_results = []

    for fold_index, (
        train_indices,
        validation_indices,
    ) in enumerate(
        outer_splitter.split(
            X,
            y,
            groups,
        ),
        start=1,
    ):
        X_train = X[
            train_indices
        ]

        y_train = y[
            train_indices
        ]

        groups_train = groups[
            train_indices
        ]

        unique_train_groups = (
            np.unique(
                groups_train
            )
        )

        inner_folds = min(
            n_folds,
            len(
                unique_train_groups
            ),
        )

        if inner_folds < 2:
            raise RuntimeError(
                "Not enough sequence groups "
                "for inner cross-validation."
            )

        best_alpha, inner_results = (
            choose_alpha(
                X=X_train,
                y=y_train,
                groups=groups_train,
                n_folds=inner_folds,
            )
        )

        model = build_ridge(
            alpha=best_alpha
        )

        model.fit(
            X_train,
            y_train,
        )

        fold_predictions = (
            model.predict(
                X[
                    validation_indices
                ]
            )
        )

        outer_predictions[
            validation_indices
        ] = fold_predictions

        fold_metrics = (
            calculate_metrics(
                y_true=y[
                    validation_indices
                ],
                y_pred=(
                    fold_predictions
                ),
            )
        )

        fold_results.append(
            {
                "fold": int(
                    fold_index
                ),
                "selected_alpha": (
                    float(
                        best_alpha
                    )
                ),
                "n_train": int(
                    len(
                        train_indices
                    )
                ),
                "n_validation": int(
                    len(
                        validation_indices
                    )
                ),
                "n_train_sequences": int(
                    len(
                        np.unique(
                            groups[
                                train_indices
                            ]
                        )
                    )
                ),
                "n_validation_sequences": int(
                    len(
                        np.unique(
                            groups[
                                validation_indices
                            ]
                        )
                    )
                ),
                **fold_metrics,
                "inner_alpha_results": (
                    inner_results
                ),
            }
        )

        print(
            f"Outer fold {fold_index}: "
            f"alpha={best_alpha:g}  "
            f"MAE={fold_metrics['mae']:.6f}"
        )

    if not np.isfinite(
        outer_predictions
    ).all():
        raise RuntimeError(
            "Nested-CV predictions contain "
            "non-finite values."
        )

    return (
        outer_predictions,
        fold_results,
    )


def get_original_scale_coefficients(
    model: Pipeline,
) -> tuple[
    float,
    np.ndarray,
]:
    """
    Convert standardized-space Ridge coefficients
    back to coefficients operating directly on the
    original base-model predictions.
    """

    scaler = model.named_steps[
        "scaler"
    ]

    ridge = model.named_steps[
        "ridge"
    ]

    coefficients = (
        ridge.coef_
        / scaler.scale_
    )

    intercept = (
        ridge.intercept_
        - np.sum(
            ridge.coef_
            * scaler.mean_
            / scaler.scale_
        )
    )

    return (
        float(
            intercept
        ),
        np.asarray(
            coefficients,
            dtype=float,
        ),
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Grouped cross-validated Ridge "
            "stacking of the six predefined "
            "species-aware AMP MIC models."
        )
    )

    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
    )

    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
    )

    parser.add_argument(
        "--mlp-batch-size",
        type=int,
        default=1024,
    )

    args = parser.parse_args()

    # --------------------------------------------------
    # Validation split only
    # --------------------------------------------------

    df = pd.read_csv(
        args.input,
        low_memory=False,
    )

    validation_df = (
        df.loc[
            df["split"]
            == "validation"
        ]
        .copy()
        .reset_index(
            drop=True
        )
    )

    if validation_df.empty:
        raise ValueError(
            "Validation split is empty."
        )

    if "sequence" not in (
        validation_df.columns
    ):
        raise ValueError(
            "Sequence column is required "
            "for grouped CV."
        )

    y = (
        validation_df[
            TARGET_COLUMN
        ]
        .to_numpy(
            dtype=float
        )
    )

    groups = (
        validation_df[
            "sequence"
        ]
        .astype(str)
        .to_numpy()
    )

    print(
        "\nValidation Ridge Stacking"
    )
    print(
        "========================="
    )
    print(
        f"Validation rows: "
        f"{len(validation_df):,}"
    )
    print(
        "Unique validation sequences: "
        f"{len(np.unique(groups)):,}"
    )
    print(
        f"Base models: "
        f"{len(CANDIDATE_ORDER)}"
    )
    print(
        f"Alphas: {ALPHAS}"
    )
    print(
        f"Grouped folds: {N_FOLDS}"
    )

    # --------------------------------------------------
    # Base-model predictions
    # --------------------------------------------------

    prediction_dict = (
        load_base_predictions(
            validation_df=(
                validation_df
            ),
            mlp_batch_size=(
                args.mlp_batch_size
            ),
        )
    )

    X = np.column_stack(
        [
            prediction_dict[
                model_name
            ]
            for model_name
            in CANDIDATE_ORDER
        ]
    ).astype(
        np.float64,
        copy=False,
    )

    print(
        f"Meta-feature matrix: "
        f"{X.shape}"
    )

    # --------------------------------------------------
    # Nested grouped CV estimate
    # --------------------------------------------------

    print(
        "\nNested grouped CV"
    )
    print(
        "-----------------"
    )

    (
        nested_predictions,
        nested_fold_results,
    ) = nested_grouped_cv(
        X=X,
        y=y,
        groups=groups,
        n_folds=N_FOLDS,
    )

    nested_metrics = (
        calculate_metrics(
            y_true=y,
            y_pred=(
                nested_predictions
            ),
        )
    )

    # --------------------------------------------------
    # Alpha selection on full validation set
    # --------------------------------------------------

    print(
        "\nFinal alpha selection "
        "on validation"
    )
    print(
        "-----------------------------"
    )

    (
        final_alpha,
        alpha_results,
    ) = choose_alpha(
        X=X,
        y=y,
        groups=groups,
        n_folds=N_FOLDS,
    )

    alpha_results_df = pd.DataFrame(
        alpha_results
    )

    print(
        alpha_results_df.to_string(
            index=False,
            float_format=lambda value: (
                f"{value:.6f}"
            ),
        )
    )

    # --------------------------------------------------
    # Fit final meta-model
    # --------------------------------------------------

    final_model = build_ridge(
        alpha=final_alpha
    )

    final_model.fit(
        X,
        y,
    )

    (
        original_intercept,
        original_coefficients,
    ) = (
        get_original_scale_coefficients(
            final_model
        )
    )

    coefficient_df = pd.DataFrame(
        {
            "model": (
                CANDIDATE_ORDER
            ),
            "coefficient": (
                original_coefficients
            ),
        }
    )

    # --------------------------------------------------
    # Save artifacts
    # --------------------------------------------------

    args.output_root.mkdir(
        parents=True,
        exist_ok=True,
    )

    model_path = (
        args.output_root
        / "model.joblib"
    )

    definition_path = (
        args.output_root
        / "model.json"
    )

    metrics_path = (
        args.output_root
        / "metrics.json"
    )

    alpha_search_path = (
        args.output_root
        / "alpha_search.csv"
    )

    coefficients_path = (
        args.output_root
        / "coefficients.csv"
    )

    nested_predictions_path = (
        args.output_root
        / "nested_cv_predictions.csv"
    )

    joblib.dump(
        {
            "model": final_model,
            "meta_feature_names": (
                CANDIDATE_ORDER
            ),
            "selected_alpha": (
                final_alpha
            ),
            "context": "species",
            "target": TARGET_COLUMN,
        },
        model_path,
    )

    alpha_results_df.to_csv(
        alpha_search_path,
        index=False,
    )

    coefficient_df.to_csv(
        coefficients_path,
        index=False,
    )

    output_columns = [
        column
        for column
        in (
            IDENTIFIER_COLUMNS
            + [TARGET_COLUMN]
        )
        if column
        in validation_df.columns
    ]

    nested_output = (
        validation_df[
            output_columns
        ]
        .copy()
    )

    nested_output[
        "prediction"
    ] = nested_predictions

    nested_output[
        "residual"
    ] = (
        y
        - nested_predictions
    )

    nested_output.to_csv(
        nested_predictions_path,
        index=False,
    )

    model_definition = {
        "model_type": (
            "ridge_stacking"
        ),
        "context": "species",
        "target": TARGET_COLUMN,
        "selection_split": (
            "validation"
        ),
        "test_accessed": False,
        "base_models": (
            CANDIDATE_ORDER
        ),
        "base_model_definitions": (
            MODEL_DEFINITIONS
        ),
        "meta_features": (
            "base_model_predictions"
        ),
        "meta_feature_scaling": (
            "StandardScaler"
        ),
        "ridge_alpha_candidates": (
            ALPHAS
        ),
        "selected_alpha": (
            final_alpha
        ),
        "cross_validation": {
            "type": (
                "GroupKFold"
            ),
            "group": (
                "sequence"
            ),
            "n_splits": (
                N_FOLDS
            ),
        },
        "nested_cv_metrics": (
            nested_metrics
        ),
        "original_scale_intercept": (
            original_intercept
        ),
        "original_scale_coefficients": {
            model_name: float(
                coefficient
            )
            for (
                model_name,
                coefficient,
            ) in zip(
                CANDIDATE_ORDER,
                original_coefficients,
            )
        },
    }

    with definition_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            model_definition,
            file,
            indent=2,
            allow_nan=False,
        )

    metrics_document = {
        "model_type": (
            "ridge_stacking"
        ),
        "context": "species",
        "target": TARGET_COLUMN,
        "selected_alpha": (
            final_alpha
        ),
        "nested_grouped_cv": (
            nested_metrics
        ),
        "outer_fold_results": (
            nested_fold_results
        ),
        "full_validation_alpha_search": (
            alpha_results
        ),
    }

    with metrics_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            metrics_document,
            file,
            indent=2,
            allow_nan=False,
        )

    # --------------------------------------------------
    # Report
    # --------------------------------------------------

    print(
        "\nNested grouped-CV performance"
    )
    print(
        "============================="
    )

    print(
        f"MAE:      "
        f"{nested_metrics['mae']:.6f}"
    )
    print(
        f"RMSE:     "
        f"{nested_metrics['rmse']:.6f}"
    )
    print(
        f"R2:       "
        f"{nested_metrics['r2']:.6f}"
    )
    print(
        f"Spearman: "
        f"{nested_metrics['spearman']:.6f}"
    )

    print(
        "\nFinal Ridge stack"
    )
    print(
        "================="
    )

    print(
        f"Selected alpha: "
        f"{final_alpha:g}"
    )

    print(
        f"Intercept: "
        f"{original_intercept:.6f}"
    )

    print(
        "\nOriginal-scale coefficients:"
    )

    print(
        coefficient_df.to_string(
            index=False,
            float_format=lambda value: (
                f"{value:.6f}"
            ),
        )
    )

    print(
        "\nSaved:"
    )
    print(
        f"  {model_path}"
    )
    print(
        f"  {definition_path}"
    )
    print(
        f"  {metrics_path}"
    )
    print(
        f"  {alpha_search_path}"
    )
    print(
        f"  {coefficients_path}"
    )
    print(
        f"  {nested_predictions_path}"
    )

    print(
        "\nThe held-out test split "
        "was not accessed."
    )
    print(
        "E043 remains the predefined "
        "primary equal-weight ensemble."
    )


if __name__ == "__main__":
    main()
