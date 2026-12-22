import argparse
import hashlib
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.compose import ColumnTransformer
from sklearn.linear_model import Ridge
from sklearn.metrics import (
    mean_absolute_error,
    r2_score,
    root_mean_squared_error,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler


DEFAULT_INPUT = Path(
    "dataset/split/homology_split/mic_observations.csv"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/baseline/homology60_v1"
)

TARGET_COLUMN = "log10_mic_ug_ml"

REFERENCE_SEEDS = [42, 123, 456, 789, 2026]

AMINO_ACIDS = list(
    "ACDEFGHIKLMNPQRSTVWY"
)

ALPHAS = [
    0.01,
    0.1,
    1.0,
    10.0,
    100.0,
    1000.0,
]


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


def calculate_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
) -> dict:
    """
    Calculate regression metrics.
    """

    correlation = spearmanr(
        y_true,
        y_pred,
    ).statistic

    return {
        "n": int(len(y_true)),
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


def build_feature_columns(
    context: str,
) -> tuple[list[str], list[str]]:
    """
    Define numeric and categorical features for the
    requested biological context.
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


def build_pipeline(
    numeric_features: list[str],
    categorical_features: list[str],
    alpha: float,
) -> Pipeline:
    """
    Build preprocessing and Ridge regression pipeline.
    """

    numeric_transformer = Pipeline(
        steps=[
            (
                "scale",
                StandardScaler(),
            ),
        ]
    )

    categorical_transformer = Pipeline(
        steps=[
            (
                "onehot",
                OneHotEncoder(
                    handle_unknown="ignore",
                    sparse_output=True,
                ),
            ),
        ]
    )

    preprocessor = ColumnTransformer(
        transformers=[
            (
                "numeric",
                numeric_transformer,
                numeric_features,
            ),
            (
                "categorical",
                categorical_transformer,
                categorical_features,
            ),
        ]
    )

    model = Ridge(
        alpha=alpha,
    )

    pipeline = Pipeline(
        steps=[
            (
                "preprocessor",
                preprocessor,
            ),
            (
                "model",
                model,
            ),
        ]
    )

    return pipeline


def evaluate(
    model: Pipeline,
    df: pd.DataFrame,
) -> dict:
    """
    Predict and calculate regression metrics.
    """

    y_true = (
        df[TARGET_COLUMN]
        .to_numpy(
            dtype=float
        )
    )

    y_pred = model.predict(
        df
    )

    return calculate_metrics(
        y_true=y_true,
        y_pred=y_pred,
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Ridge regression baseline for AMP MIC prediction."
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
        help=(
            "Biological context supplied to the model."
        ),
    )

    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
    )

    parser.add_argument(
        "--include-test",
        action="store_true",
        help=(
            "Also evaluate the held-out test split. "
            "Do not use during routine model development."
        ),
    )

    parser.add_argument(
        "--mode",
        choices=["standard", "sweep", "refine"],
        default="standard",
    )

    parser.add_argument(
        "--alpha",
        type=float,
        default=1.0,
    )

    args = parser.parse_args()

    if not np.isfinite(args.alpha) or args.alpha <= 0:
        parser.error("Alpha must be finite and positive.")

    if args.include_test:
        parser.error(
            "Test evaluation is reserved for the final benchmark."
        )

    # --------------------------------------------------
    # Load dataset
    # --------------------------------------------------

    df = pd.read_csv(
        args.input,
        low_memory=False,
    )

    df["split"] = df["split"].replace(
        {"val": "validation"}
    )

    expected_counts = {
        "train": 27805,
        "validation": 3467,
        "test": 3474,
    }

    actual_counts = df["split"].value_counts().to_dict()

    if actual_counts != expected_counts:
        raise ValueError(
            f"Unexpected Homology60 population: {actual_counts}"
        )

    df = add_amino_acid_composition(
        df
    )

    numeric_features, categorical_features = (
        build_feature_columns(
            context=args.context
        )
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

    print(
        "\nRidge Regression Baseline"
    )
    print(
        "-------------------------"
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

    # --------------------------------------------------
    # Hyperparameter selection using validation only
    # --------------------------------------------------

    alpha_results = []

    best_model = None
    best_alpha = None
    best_validation_mae = np.inf

    candidate_alphas = (
        [args.alpha]
        if args.mode == "standard"
        else [0.0001, 0.001, 0.01]
        if args.mode == "refine"
        else ALPHAS
    )

    for alpha in candidate_alphas:

        model = build_pipeline(
            numeric_features=numeric_features,
            categorical_features=categorical_features,
            alpha=alpha,
        )

        model.fit(
            train_df,
            train_df[TARGET_COLUMN],
        )

        validation_metrics = evaluate(
            model=model,
            df=validation_df,
        )

        alpha_results.append(
            {
                "alpha": alpha,
                **validation_metrics,
            }
        )

        print(
            f"\nalpha={alpha:g}"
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
            best_alpha = alpha
            best_model = model

    # --------------------------------------------------
    # Final development metrics
    # --------------------------------------------------

    if best_model is None:
        raise RuntimeError(
            "No Ridge model was fitted."
        )

    train_metrics = evaluate(
        model=best_model,
        df=train_df,
    )

    validation_metrics = evaluate(
        model=best_model,
        df=validation_df,
    )

    metrics = {
        "train": train_metrics,
        "validation": validation_metrics,
    }

    if args.include_test:
        metrics["test"] = evaluate(
            model=best_model,
            df=test_df,
        )

    print(
        "\nBEST MODEL"
    )
    print(
        f"  alpha: {best_alpha:g}"
    )

    for split_name, split_metrics in metrics.items():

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
    # Save artifacts
    # --------------------------------------------------

    solver = best_model.named_steps["model"].solver_

    deterministic_solvers = {
        "svd",
        "cholesky",
        "lsqr",
        "sparse_cg",
        "lbfgs",
    }

    if solver not in deterministic_solvers:
        raise RuntimeError(
            f"Unexpected non-deterministic solver: {solver}"
        )

    output_dir = (
        args.output_root
        / args.mode
        / "ridge"
        / args.context
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=False,
    )

    model_path = (
        output_dir
        / "model.joblib"
    )

    metrics_path = (
        output_dir
        / "metrics.json"
    )

    joblib.dump(
        best_model,
        model_path,
    )

    results = {
        "model_type": "ridge",
        "context": args.context,
        "target": TARGET_COLUMN,
        "input_dataset": str(
            args.input
        ),
        "best_alpha": best_alpha,
        "mode": args.mode,
        "solver": solver,
        "deterministic": True,
        "input_sha256": hashlib.sha256(
            args.input.read_bytes()
        ).hexdigest(),
        "numeric_features": numeric_features,
        "categorical_features": categorical_features,
        "alpha_search": alpha_results,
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

    # Deterministic model: one fit at the selected alpha.
    # Reference seed rows are identical, not independent runs.

    validation_predictions = best_model.predict(
        validation_df
    )

    prediction_columns = [
        "dbaasp_id",
        "sequence",
        "ncbi_species_taxid",
        "peptide_group_id",
        TARGET_COLUMN,
    ]

    prediction_rows = validation_df[
        prediction_columns
    ].copy()

    prediction_rows["prediction_mean"] = (
        validation_predictions
    )

    prediction_rows["prediction_sd_across_seeds"] = 0.0

    prediction_rows.to_csv(
        output_dir / "validation_deep_ensemble_predictions.csv",
        index=False,
    )

    pd.DataFrame([
        {"seed": seed, **validation_metrics}
        for seed in REFERENCE_SEEDS
    ]).to_csv(
        output_dir / "validation_metrics_by_seed.csv",
        index=False,
    )

    metric_names = ("mae", "rmse", "r2", "spearman")

    summary = {
        "model_type": "ridge",
        "context": args.context,
        "mode": args.mode,
        "alpha": best_alpha,
        "solver": solver,
        "deterministic": True,
        "seeds": REFERENCE_SEEDS,
        "num_seeds": len(REFERENCE_SEEDS),
        "unique_fits_at_selected_alpha": 1,
        "total_model_fits": len(alpha_results),
        "train_observations": len(train_df),
        "validation_observations": len(validation_df),
        "mean_validation_metrics": {
            k: validation_metrics[k]
            for k in metric_names
        },
        "sd_validation_metrics": {
            k: 0.0
            for k in metric_names
        },
        "mean_validation_mae": validation_metrics["mae"],
        "sd_validation_mae_across_seeds": 0.0,
        "ensemble_validation_metrics": validation_metrics,
        "test_evaluated": False,
        "note": (
            "Deterministic Ridge regression. "
            "Reference seed rows represent the same fitted model. "
            "Zero seed variability does not imply zero "
            "population uncertainty."
        ),
    }

    (output_dir / "validation_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print("\nDeterministic solver:", solver)
    print("Total model fits:", len(alpha_results))
    print("Seed variability: 0.0")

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