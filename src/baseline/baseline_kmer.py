import argparse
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
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/baseline_kmer"
)

TARGET_COLUMN = "log10_mic_ug_ml"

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

    args = parser.parse_args()

    # --------------------------------------------------
    # Load dataset
    # --------------------------------------------------

    df = pd.read_csv(
        args.input,
        low_memory=False,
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

    for ngram_range in KMER_CONFIGURATIONS:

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

        for alpha in ALPHAS:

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

    output_dir = (
        args.output_root
        / args.context
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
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