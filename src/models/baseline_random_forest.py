import argparse
import json
import os
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import (
    mean_absolute_error,
    r2_score,
    root_mean_squared_error,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/baseline_random_forest"
)

TARGET_COLUMN = "log10_mic_ug_ml"

RANDOM_STATE = 42

AMINO_ACIDS = list(
    "ACDEFGHIKLMNPQRSTVWY"
)

NUMERIC_PEPTIDE_FEATURES = [
    "sequence_length",
    "n_terminal_modified",
    "c_terminal_modified",
    "c_terminal_amidated",
    "c_terminal_other",
    "intrachain_bond_count",
    "disulfide_bond_count",
    "other_intrachain_bond_count",
    "has_disulfide",
    "has_other_intrachain_bond",
    "coordination_bond_count",
    "plain_linear",
]

CATEGORICAL_PEPTIDE_FEATURES = [
    "n_terminus_name",
    "c_terminus_name",
    "cycle_types",
]

PARAMETER_GRID = [
    {
        "max_depth": None,
        "min_samples_leaf": 1,
        "max_features": "sqrt",
    },
    {
        "max_depth": None,
        "min_samples_leaf": 2,
        "max_features": "sqrt",
    },
    {
        "max_depth": None,
        "min_samples_leaf": 5,
        "max_features": "sqrt",
    },
    {
        "max_depth": 20,
        "min_samples_leaf": 2,
        "max_features": "sqrt",
    },
    {
        "max_depth": None,
        "min_samples_leaf": 2,
        "max_features": 0.3,
    },
    {
        "max_depth": 20,
        "min_samples_leaf": 2,
        "max_features": 0.3,
    },
]


def detect_n_jobs() -> int:
    """
    Use the number of CPUs assigned by SLURM.

    Outside a SLURM allocation, default to one CPU so that
    the script does not accidentally consume an entire node.
    """

    slurm_cpus = os.environ.get(
        "SLURM_CPUS_PER_TASK"
    )

    if slurm_cpus is not None:
        return int(
            slurm_cpus
        )

    return 1


def add_amino_acid_composition(
    df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Add relative amino-acid composition features for
    the 20 canonical amino acids.
    """

    df = df.copy()

    sequences = (
        df["sequence"]
        .astype(str)
    )

    lengths = sequences.str.len()

    for aa in AMINO_ACIDS:
        df[f"aa_frac_{aa}"] = (
            sequences.str.count(aa)
            / lengths
        )

    return df


def build_feature_columns(
    context: str,
) -> tuple[list[str], list[str]]:
    """
    Define peptide and contextual features.
    """

    numeric_features = (
        NUMERIC_PEPTIDE_FEATURES
        + [
            f"aa_frac_{aa}"
            for aa in AMINO_ACIDS
        ]
    )

    categorical_features = (
        CATEGORICAL_PEPTIDE_FEATURES.copy()
    )

    if context == "gram":
        categorical_features.append(
            "gram_stain"
        )

    elif context == "species":
        categorical_features.append(
            "ncbi_species_taxid"
        )

    return (
        numeric_features,
        categorical_features,
    )


def build_preprocessor(
    numeric_features: list[str],
    categorical_features: list[str],
) -> ColumnTransformer:
    """
    Keep numeric features unchanged and one-hot encode
    categorical features.

    The encoder is fitted on training data only.
    """

    return ColumnTransformer(
        transformers=[
            (
                "numeric",
                "passthrough",
                numeric_features,
            ),
            (
                "categorical",
                OneHotEncoder(
                    handle_unknown="ignore",
                    sparse_output=True,
                ),
                categorical_features,
            ),
        ]
    )


def calculate_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
) -> dict:
    """
    Calculate regression performance metrics.
    """

    correlation = spearmanr(
        y_true,
        y_pred,
    ).statistic

    return {
        "n": int(
            len(y_true)
        ),
        "mae": float(
            mean_absolute_error(
                y_true,
                y_pred,
            )
        ),
        "rmse": float(
            root_mean_squared_error(
                y_true,
                y_pred,
            )
        ),
        "r2": float(
            r2_score(
                y_true,
                y_pred,
            )
        ),
        "spearman": float(
            correlation
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Random Forest baseline for AMP MIC prediction."
        )
    )

    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
    )

    parser.add_argument(
        "--context",
        choices=[
            "none",
            "gram",
            "species",
        ],
        default="none",
    )

    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
    )

    parser.add_argument(
        "--n-estimators",
        type=int,
        default=300,
    )

    parser.add_argument(
        "--n-jobs",
        type=int,
        default=None,
        help=(
            "Number of parallel CPU workers. "
            "Defaults to SLURM_CPUS_PER_TASK or 1."
        ),
    )

    parser.add_argument(
        "--include-test",
        action="store_true",
        help=(
            "Also evaluate the held-out test split. "
            "Do not use during routine development."
        ),
    )

    args = parser.parse_args()

    n_jobs = (
        args.n_jobs
        if args.n_jobs is not None
        else detect_n_jobs()
    )

    # --------------------------------------------------
    # Load dataset
    # --------------------------------------------------

    df = pd.read_csv(
        args.input,
        low_memory=False,
    )

    df = add_amino_acid_composition(
        df
    )

    (
        numeric_features,
        categorical_features,
    ) = build_feature_columns(
        context=args.context
    )

    required_columns = {
        TARGET_COLUMN,
        "sequence",
        "split",
        *numeric_features,
        *categorical_features,
    }

    missing_columns = (
        required_columns
        - set(df.columns)
    )

    if missing_columns:
        raise ValueError(
            "Missing required columns: "
            f"{sorted(missing_columns)}"
        )

    train_df = df.loc[
        df["split"] == "train"
    ].copy()

    validation_df = df.loc[
        df["split"] == "validation"
    ].copy()

    test_df = df.loc[
        df["split"] == "test"
    ].copy()

    y_train = (
        train_df[TARGET_COLUMN]
        .to_numpy(
            dtype=float
        )
    )

    y_validation = (
        validation_df[TARGET_COLUMN]
        .to_numpy(
            dtype=float
        )
    )

    print(
        "\nRandom Forest Baseline"
    )
    print(
        "----------------------"
    )
    print(
        f"Context: {args.context}"
    )
    print(
        f"Train rows: {len(train_df):,}"
    )
    print(
        f"Validation rows: {len(validation_df):,}"
    )
    print(
        f"Numeric features: "
        f"{len(numeric_features)}"
    )
    print(
        f"Categorical features: "
        f"{len(categorical_features)}"
    )
    print(
        f"Trees per model: "
        f"{args.n_estimators}"
    )
    print(
        f"CPU workers: "
        f"{n_jobs}"
    )

    # --------------------------------------------------
    # Fit preprocessing using TRAIN ONLY
    # --------------------------------------------------

    preprocessor = build_preprocessor(
        numeric_features=numeric_features,
        categorical_features=categorical_features,
    )

    X_train = (
        preprocessor.fit_transform(
            train_df
        )
    )

    X_validation = (
        preprocessor.transform(
            validation_df
        )
    )

    print(
        f"Transformed feature count: "
        f"{X_train.shape[1]}"
    )

    # --------------------------------------------------
    # Hyperparameter selection using validation only
    # --------------------------------------------------

    search_results = []

    best_model = None
    best_parameters = None
    best_validation_mae = np.inf

    for index, parameters in enumerate(
        PARAMETER_GRID,
        start=1,
    ):
        print(
            f"\nConfiguration "
            f"{index}/{len(PARAMETER_GRID)}"
        )

        print(
            f"  max_depth: "
            f"{parameters['max_depth']}"
        )
        print(
            f"  min_samples_leaf: "
            f"{parameters['min_samples_leaf']}"
        )
        print(
            f"  max_features: "
            f"{parameters['max_features']}"
        )

        model = RandomForestRegressor(
            n_estimators=args.n_estimators,
            max_depth=parameters[
                "max_depth"
            ],
            min_samples_leaf=parameters[
                "min_samples_leaf"
            ],
            max_features=parameters[
                "max_features"
            ],
            random_state=RANDOM_STATE,
            n_jobs=n_jobs,
        )

        model.fit(
            X_train,
            y_train,
        )

        validation_predictions = (
            model.predict(
                X_validation
            )
        )

        validation_metrics = (
            calculate_metrics(
                y_true=y_validation,
                y_pred=validation_predictions,
            )
        )

        result = {
            **parameters,
            **validation_metrics,
        }

        search_results.append(
            result
        )

        print(
            f"  Validation MAE: "
            f"{validation_metrics['mae']:.4f}"
        )
        print(
            f"  Validation RMSE: "
            f"{validation_metrics['rmse']:.4f}"
        )
        print(
            f"  Validation R2: "
            f"{validation_metrics['r2']:.4f}"
        )
        print(
            f"  Validation Spearman: "
            f"{validation_metrics['spearman']:.4f}"
        )

        if (
            validation_metrics["mae"]
            < best_validation_mae
        ):
            best_validation_mae = (
                validation_metrics["mae"]
            )

            best_parameters = (
                parameters.copy()
            )

            best_model = model

    if best_model is None:
        raise RuntimeError(
            "No Random Forest model was fitted."
        )

    # --------------------------------------------------
    # Development metrics for selected model
    # --------------------------------------------------

    train_predictions = (
        best_model.predict(
            X_train
        )
    )

    validation_predictions = (
        best_model.predict(
            X_validation
        )
    )

    metrics = {
        "train": calculate_metrics(
            y_true=y_train,
            y_pred=train_predictions,
        ),
        "validation": calculate_metrics(
            y_true=y_validation,
            y_pred=validation_predictions,
        ),
    }

    if args.include_test:
        X_test = (
            preprocessor.transform(
                test_df
            )
        )

        y_test = (
            test_df[TARGET_COLUMN]
            .to_numpy(
                dtype=float
            )
        )

        test_predictions = (
            best_model.predict(
                X_test
            )
        )

        metrics["test"] = (
            calculate_metrics(
                y_true=y_test,
                y_pred=test_predictions,
            )
        )

    print(
        "\nBEST MODEL"
    )

    for key, value in (
        best_parameters.items()
    ):
        print(
            f"  {key}: {value}"
        )

    for split_name, split_metrics in (
        metrics.items()
    ):
        print(
            f"\n{split_name.upper()}"
        )
        print(
            f"  MAE:      "
            f"{split_metrics['mae']:.4f}"
        )
        print(
            f"  RMSE:     "
            f"{split_metrics['rmse']:.4f}"
        )
        print(
            f"  R2:       "
            f"{split_metrics['r2']:.4f}"
        )
        print(
            f"  Spearman: "
            f"{split_metrics['spearman']:.4f}"
        )

    # --------------------------------------------------
    # Save fitted preprocessing + selected model
    # --------------------------------------------------

    output_dir = (
        args.output_root
        / args.context
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    model_path = (
        output_dir
        / "model.joblib"
    )

    metrics_path = (
        output_dir
        / "metrics.json"
    )

    fitted_pipeline = Pipeline(
        steps=[
            (
                "preprocessor",
                preprocessor,
            ),
            (
                "model",
                best_model,
            ),
        ]
    )

    joblib.dump(
        fitted_pipeline,
        model_path,
    )

    results = {
        "model_type": "random_forest",
        "context": args.context,
        "target": TARGET_COLUMN,
        "input_dataset": str(
            args.input
        ),
        "random_state": RANDOM_STATE,
        "n_estimators": args.n_estimators,
        "n_jobs": n_jobs,
        "numeric_features": numeric_features,
        "categorical_features": categorical_features,
        "transformed_feature_count": int(
            X_train.shape[1]
        ),
        "parameter_search": search_results,
        "best_parameters": best_parameters,
        "metrics": metrics,
    }

    with metrics_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            results,
            file,
            indent=2,
        )

    print(
        "\nSaved:"
    )
    print(
        f"  {model_path}"
    )
    print(
        f"  {metrics_path}"
    )


if __name__ == "__main__":
    main()