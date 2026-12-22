import argparse
import hashlib
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, hstack
from scipy.stats import spearmanr
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.linear_model import Ridge
from sklearn.metrics import (
    mean_absolute_error,
    r2_score,
    root_mean_squared_error,
)
from sklearn.preprocessing import OneHotEncoder, StandardScaler


DEFAULT_INPUT = Path(
    "dataset/split/homology_split/mic_observations.csv"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/baseline/homology60_v1"
)

TARGET_COLUMN = "log10_mic_ug_ml"

REFERENCE_SEEDS = [42, 123, 456, 789, 2026]

KMER_CONFIGURATIONS = [
    (2, 2),
    (3, 3),
    (4, 4),
    (2, 3),
]

ALPHAS = [
    0.1,
    1.0,
    10.0,
    100.0,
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


def calculate_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
) -> dict:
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


def get_context_columns(
    context: str,
) -> list[str]:
    categorical_columns = (
        CATEGORICAL_PEPTIDE_FEATURES.copy()
    )

    if context == "gram":
        categorical_columns.append(
            "gram_stain"
        )

    elif context == "species":
        categorical_columns.append(
            "ncbi_species_taxid"
        )

    return categorical_columns


def build_auxiliary_features(
    train_df: pd.DataFrame,
    validation_df: pd.DataFrame,
    categorical_columns: list[str],
):
    """
    Build peptide modification and biological-context
    features using training data only.
    """

    scaler = StandardScaler()

    train_numeric = scaler.fit_transform(
        train_df[NUMERIC_PEPTIDE_FEATURES]
    )

    validation_numeric = scaler.transform(
        validation_df[NUMERIC_PEPTIDE_FEATURES]
    )

    train_numeric = csr_matrix(
        train_numeric
    )

    validation_numeric = csr_matrix(
        validation_numeric
    )

    encoder = OneHotEncoder(
        handle_unknown="ignore",
        sparse_output=True,
    )

    train_categorical = encoder.fit_transform(
        train_df[categorical_columns]
    )

    validation_categorical = encoder.transform(
        validation_df[categorical_columns]
    )

    train_auxiliary = hstack(
        [
            train_numeric,
            train_categorical,
        ],
        format="csr",
    )

    validation_auxiliary = hstack(
        [
            validation_numeric,
            validation_categorical,
        ],
        format="csr",
    )

    return (
        train_auxiliary,
        validation_auxiliary,
        scaler,
        encoder,
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "k-mer TF-IDF + Ridge baseline for AMP MIC prediction."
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
        "--include-test",
        action="store_true",
    )

    parser.add_argument(
        "--mode",
        choices=["standard", "sweep", "refine"],
        default="standard",
    )

    parser.add_argument(
        "--ngram-range",
        type=int,
        nargs=2,
        default=[3, 3],
    )

    parser.add_argument(
        "--alpha",
        type=float,
        default=1.0,
    )

    args = parser.parse_args()

    if not np.isfinite(args.alpha) or args.alpha <= 0:
        parser.error("Alpha must be finite and positive.")

    if not 1 <= args.ngram_range[0] <= args.ngram_range[1]:
        parser.error("Invalid n-gram range.")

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

    categorical_columns = (
        get_context_columns(
            args.context
        )
    )

    required_columns = {
        TARGET_COLUMN,
        "sequence",
        "split",
        *NUMERIC_PEPTIDE_FEATURES,
        *categorical_columns,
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
        .to_numpy(dtype=float)
    )

    y_validation = (
        validation_df[TARGET_COLUMN]
        .to_numpy(dtype=float)
    )

    print(
        "\nk-mer Ridge Baseline"
    )
    print(
        "--------------------"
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

    # --------------------------------------------------
    # Modification/context features
    # --------------------------------------------------

    (
        train_auxiliary,
        validation_auxiliary,
        scaler,
        encoder,
    ) = build_auxiliary_features(
        train_df=train_df,
        validation_df=validation_df,
        categorical_columns=categorical_columns,
    )

    # --------------------------------------------------
    # Search k-mer representation + Ridge alpha
    # --------------------------------------------------

    search_results = []

    best_model = None
    best_vectorizer = None
    best_ngram_range = None
    best_alpha = None
    best_validation_mae = np.inf

    candidate_ngrams = (
        [tuple(args.ngram_range)]
        if args.mode == "standard"
        else KMER_CONFIGURATIONS
    )

    candidate_alphas = (
        [args.alpha]
        if args.mode == "standard"
        else [30.0, 300.0, 1000.0, 3000.0]
        if args.mode == "refine"
        else ALPHAS
    )

    for ngram_range in candidate_ngrams:

        print(
            "\n================================"
        )
        print(
            f"k-mer range: {ngram_range}"
        )

        vectorizer = TfidfVectorizer(
            analyzer="char",
            ngram_range=ngram_range,
            lowercase=False,
            norm="l2",
            sublinear_tf=True,
        )

        X_train_kmer = (
            vectorizer.fit_transform(
                train_df["sequence"]
            )
        )

        X_validation_kmer = (
            vectorizer.transform(
                validation_df["sequence"]
            )
        )

        X_train = hstack(
            [
                X_train_kmer,
                train_auxiliary,
            ],
            format="csr",
        )

        X_validation = hstack(
            [
                X_validation_kmer,
                validation_auxiliary,
            ],
            format="csr",
        )

        print(
            f"k-mer features: "
            f"{X_train_kmer.shape[1]:,}"
        )
        print(
            f"Total features: "
            f"{X_train.shape[1]:,}"
        )

        for alpha in candidate_alphas:

            model = Ridge(
                alpha=alpha,
            )

            model.fit(
                X_train,
                y_train,
            )

            predictions = model.predict(
                X_validation
            )

            metrics = calculate_metrics(
                y_true=y_validation,
                y_pred=predictions,
            )

            result = {
                "ngram_min": ngram_range[0],
                "ngram_max": ngram_range[1],
                "alpha": alpha,
                **metrics,
            }

            search_results.append(
                result
            )

            print(
                f"\nalpha={alpha:g}"
            )
            print(
                f"  Validation MAE: "
                f"{metrics['mae']:.4f}"
            )
            print(
                f"  Validation RMSE: "
                f"{metrics['rmse']:.4f}"
            )
            print(
                f"  Validation R2: "
                f"{metrics['r2']:.4f}"
            )
            print(
                f"  Validation Spearman: "
                f"{metrics['spearman']:.4f}"
            )

            if (
                metrics["mae"]
                < best_validation_mae
            ):
                best_validation_mae = (
                    metrics["mae"]
                )

                best_model = model
                best_vectorizer = vectorizer
                best_ngram_range = (
                    ngram_range
                )
                best_alpha = alpha

    if best_model is None:
        raise RuntimeError(
            "No k-mer model was fitted."
        )

    # --------------------------------------------------
    # Reconstruct selected feature representation
    # --------------------------------------------------

    X_train_kmer = (
        best_vectorizer.transform(
            train_df["sequence"]
        )
    )

    X_validation_kmer = (
        best_vectorizer.transform(
            validation_df["sequence"]
        )
    )

    X_train = hstack(
        [
            X_train_kmer,
            train_auxiliary,
        ],
        format="csr",
    )

    X_validation = hstack(
        [
            X_validation_kmer,
            validation_auxiliary,
        ],
        format="csr",
    )

    train_metrics = calculate_metrics(
        y_true=y_train,
        y_pred=best_model.predict(
            X_train
        ),
    )

    validation_metrics = calculate_metrics(
        y_true=y_validation,
        y_pred=best_model.predict(
            X_validation
        ),
    )

    metrics = {
        "train": train_metrics,
        "validation": validation_metrics,
    }

    # --------------------------------------------------
    # Optional held-out test evaluation
    # --------------------------------------------------

    if args.include_test:

        test_numeric = csr_matrix(
            scaler.transform(
                test_df[
                    NUMERIC_PEPTIDE_FEATURES
                ]
            )
        )

        test_categorical = (
            encoder.transform(
                test_df[
                    categorical_columns
                ]
            )
        )

        test_auxiliary = hstack(
            [
                test_numeric,
                test_categorical,
            ],
            format="csr",
        )

        test_kmer = (
            best_vectorizer.transform(
                test_df["sequence"]
            )
        )

        X_test = hstack(
            [
                test_kmer,
                test_auxiliary,
            ],
            format="csr",
        )

        y_test = (
            test_df[TARGET_COLUMN]
            .to_numpy(dtype=float)
        )

        metrics["test"] = (
            calculate_metrics(
                y_true=y_test,
                y_pred=best_model.predict(
                    X_test
                ),
            )
        )

    # --------------------------------------------------
    # Report
    # --------------------------------------------------

    print(
        "\nBEST MODEL"
    )
    print(
        f"  k-mer range: "
        f"{best_ngram_range}"
    )
    print(
        f"  alpha: {best_alpha:g}"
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
    # Save artifacts
    # --------------------------------------------------

    solver = best_model.solver_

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
        / "kmer"
        / args.context
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=False,
    )

    artifact_path = (
        output_dir
        / "model.joblib"
    )

    metrics_path = (
        output_dir
        / "metrics.json"
    )

    artifact = {
        "vectorizer": best_vectorizer,
        "scaler": scaler,
        "encoder": encoder,
        "model": best_model,
        "numeric_columns": (
            NUMERIC_PEPTIDE_FEATURES
        ),
        "categorical_columns": (
            categorical_columns
        ),
        "context": args.context,
        "ngram_range": (
            best_ngram_range
        ),
        "alpha": best_alpha,
    }

    joblib.dump(
        artifact,
        artifact_path,
    )

    results = {
        "model_type": "kmer_tfidf_ridge",
        "context": args.context,
        "target": TARGET_COLUMN,
        "input_dataset": str(
            args.input
        ),
        "best_ngram_range": list(
            best_ngram_range
        ),
        "best_alpha": best_alpha,
        "mode": args.mode,
        "solver": solver,
        "deterministic": True,
        "input_sha256": hashlib.sha256(
            args.input.read_bytes()
        ).hexdigest(),
        "search_results": search_results,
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

    # Deterministic model: one fit at the selected configuration.
    # Reference seed rows are not independent training runs.

    validation_predictions = best_model.predict(
        X_validation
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
        "model_type": "kmer_tfidf_ridge",
        "context": args.context,
        "mode": args.mode,
        "ngram_range": list(best_ngram_range),
        "alpha": best_alpha,
        "solver": solver,
        "deterministic": True,
        "seeds": REFERENCE_SEEDS,
        "num_seeds": len(REFERENCE_SEEDS),
        "unique_fits_at_selected_configuration": 1,
        "total_model_fits": len(search_results),
        "train_observations": len(train_df),
        "validation_observations": len(validation_df),
        "kmer_features": X_train_kmer.shape[1],
        "total_features": X_train.shape[1],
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
            "Deterministic TF-IDF Ridge regression. "
            "Reference seed rows represent the same fitted model. "
            "Zero seed variability does not imply zero "
            "population uncertainty."
        ),
    }

    (output_dir / "validation_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print("\nDeterministic solver:", solver)
    print("Total model fits:", len(search_results))
    print("Seed variability: 0.0")

    print(
        "\nSaved:"
    )
    print(
        f"  {artifact_path}"
    )
    print(
        f"  {metrics_path}"
    )


if __name__ == "__main__":
    main()