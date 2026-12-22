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
from sklearn.preprocessing import (
    OneHotEncoder,
    StandardScaler,
)


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_EMBEDDINGS = Path(
    "artifacts/embeddings/esm2_t30_150M_mean.npz"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/hybrid_esm_kmer_ridge"
)

TARGET_COLUMN = "log10_mic_ug_ml"


KMER_CONFIGURATIONS = [
    (2, 2),
    (3, 3),
    (4, 4),
    (2, 3),
]


ALPHAS = [
    0.01,
    0.1,
    1.0,
    10.0,
    100.0,
    1000.0,
    10000.0,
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
    """
    Calculate regression metrics.
    """

    correlation = spearmanr(
        y_true,
        y_pred,
    ).statistic

    mae = float(
        mean_absolute_error(
            y_true,
            y_pred,
        )
    )

    return {
        "n": int(len(y_true)),
        "mae": mae,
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
        "error_factor": float(
            10 ** mae
        ),
        "twofold_dilutions": float(
            mae / np.log10(2)
        ),
    }


def get_categorical_columns(
    context: str,
) -> list[str]:
    """
    Return peptide categorical features and optional
    biological-context features.
    """

    columns = (
        CATEGORICAL_PEPTIDE_FEATURES.copy()
    )

    if context == "gram":
        columns.append(
            "gram_stain"
        )

    elif context == "species":
        columns.append(
            "ncbi_species_taxid"
        )

    return columns


def prepare_categorical_frame(
    df: pd.DataFrame,
    columns: list[str],
) -> pd.DataFrame:
    """
    Prepare categorical features consistently.
    """

    categorical = (
        df[columns]
        .copy()
    )

    for column in columns:
        categorical[column] = (
            categorical[column]
            .fillna("MISSING")
            .astype(str)
        )

    return categorical


def get_embedding_rows(
    df: pd.DataFrame,
    embedding_matrix: np.ndarray,
    sequence_to_index: dict[str, int],
) -> np.ndarray:
    """
    Retrieve one frozen ESM embedding for every dataset row.
    """

    indices = (
        df["sequence"]
        .map(sequence_to_index)
    )

    if indices.isna().any():
        missing_sequences = (
            df.loc[
                indices.isna(),
                "sequence",
            ]
            .drop_duplicates()
            .tolist()
        )

        raise ValueError(
            "Missing ESM embeddings for "
            f"{len(missing_sequences)} sequences."
        )

    indices = indices.to_numpy(
        dtype=np.int64
    )

    return embedding_matrix[
        indices
    ]


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Frozen ESM-2 + k-mer TF-IDF + Ridge "
            "hybrid model for AMP MIC prediction."
        )
    )

    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
    )

    parser.add_argument(
        "--embeddings",
        type=Path,
        default=DEFAULT_EMBEDDINGS,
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
        help=(
            "Also evaluate the held-out test split. "
            "Do not use during routine development."
        ),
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
        get_categorical_columns(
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

    if df[TARGET_COLUMN].isna().any():
        raise ValueError(
            f"Missing values in {TARGET_COLUMN}."
        )

    # --------------------------------------------------
    # Load frozen ESM embeddings
    # --------------------------------------------------

    embedding_data = np.load(
        args.embeddings,
        allow_pickle=False,
    )

    embedding_sequences = (
        embedding_data["sequences"]
        .astype(str)
    )

    embedding_matrix = (
        embedding_data["embeddings"]
        .astype(
            np.float32,
            copy=False,
        )
    )

    if (
        len(embedding_sequences)
        != embedding_matrix.shape[0]
    ):
        raise ValueError(
            "Embedding sequence count does not match "
            "the embedding matrix."
        )

    if (
        len(set(embedding_sequences))
        != len(embedding_sequences)
    ):
        raise ValueError(
            "Duplicate sequences found in "
            "the embedding artifact."
        )

    if not np.isfinite(
        embedding_matrix
    ).all():
        raise ValueError(
            "Non-finite ESM embedding values detected."
        )

    sequence_to_index = {
        sequence: index
        for index, sequence
        in enumerate(
            embedding_sequences
        )
    }

    embedding_dimension = int(
        embedding_matrix.shape[1]
    )

    # --------------------------------------------------
    # Dataset splits
    # --------------------------------------------------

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
            dtype=np.float32
        )
    )

    y_validation = (
        validation_df[TARGET_COLUMN]
        .to_numpy(
            dtype=np.float32
        )
    )

    print(
        "\nFrozen ESM-2 + k-mer + Ridge"
    )

    print(
        "----------------------------"
    )

    print(
        f"Context: {args.context}"
    )

    print(
        f"Train rows: {len(train_df):,}"
    )

    print(
        f"Validation rows: "
        f"{len(validation_df):,}"
    )

    print(
        f"ESM dimension: "
        f"{embedding_dimension}"
    )

    # --------------------------------------------------
    # Frozen ESM features
    # --------------------------------------------------

    X_train_esm = get_embedding_rows(
        df=train_df,
        embedding_matrix=embedding_matrix,
        sequence_to_index=sequence_to_index,
    )

    X_validation_esm = get_embedding_rows(
        df=validation_df,
        embedding_matrix=embedding_matrix,
        sequence_to_index=sequence_to_index,
    )

    esm_scaler = StandardScaler()

    X_train_esm = (
        esm_scaler
        .fit_transform(
            X_train_esm
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_validation_esm = (
        esm_scaler
        .transform(
            X_validation_esm
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_train_esm = csr_matrix(
        X_train_esm
    )

    X_validation_esm = csr_matrix(
        X_validation_esm
    )

    # --------------------------------------------------
    # Numeric peptide / modification features
    # --------------------------------------------------

    numeric_scaler = StandardScaler()

    X_train_numeric = (
        numeric_scaler
        .fit_transform(
            train_df[
                NUMERIC_PEPTIDE_FEATURES
            ]
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_validation_numeric = (
        numeric_scaler
        .transform(
            validation_df[
                NUMERIC_PEPTIDE_FEATURES
            ]
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_train_numeric = csr_matrix(
        X_train_numeric
    )

    X_validation_numeric = csr_matrix(
        X_validation_numeric
    )

    # --------------------------------------------------
    # Categorical peptide + biological context
    # --------------------------------------------------

    encoder = OneHotEncoder(
        handle_unknown="ignore",
        sparse_output=True,
        dtype=np.float32,
    )

    train_categorical = (
        prepare_categorical_frame(
            train_df,
            categorical_columns,
        )
    )

    validation_categorical = (
        prepare_categorical_frame(
            validation_df,
            categorical_columns,
        )
    )

    X_train_categorical = (
        encoder.fit_transform(
            train_categorical
        )
    )

    X_validation_categorical = (
        encoder.transform(
            validation_categorical
        )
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

        print()
        print(
            "================================"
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
            .astype(
                np.float32
            )
        )

        X_validation_kmer = (
            vectorizer.transform(
                validation_df["sequence"]
            )
            .astype(
                np.float32
            )
        )

        X_train = hstack(
            [
                X_train_esm,
                X_train_kmer,
                X_train_numeric,
                X_train_categorical,
            ],
            format="csr",
        )

        X_validation = hstack(
            [
                X_validation_esm,
                X_validation_kmer,
                X_validation_numeric,
                X_validation_categorical,
            ],
            format="csr",
        )

        print(
            f"ESM features: "
            f"{X_train_esm.shape[1]:,}"
        )

        print(
            f"k-mer features: "
            f"{X_train_kmer.shape[1]:,}"
        )

        print(
            f"Numeric features: "
            f"{X_train_numeric.shape[1]:,}"
        )

        print(
            f"Categorical features: "
            f"{X_train_categorical.shape[1]:,}"
        )

        print(
            f"Total model features: "
            f"{X_train.shape[1]:,}"
        )

        for alpha in ALPHAS:

            model = Ridge(
                alpha=alpha,
                solver="lsqr",
                max_iter=10000,
                tol=1e-4,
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
            "No hybrid model was fitted."
        )

    # --------------------------------------------------
    # Reconstruct selected representation
    # --------------------------------------------------

    X_train_kmer = (
        best_vectorizer.transform(
            train_df["sequence"]
        )
        .astype(
            np.float32
        )
    )

    X_validation_kmer = (
        best_vectorizer.transform(
            validation_df["sequence"]
        )
        .astype(
            np.float32
        )
    )

    X_train = hstack(
        [
            X_train_esm,
            X_train_kmer,
            X_train_numeric,
            X_train_categorical,
        ],
        format="csr",
    )

    X_validation = hstack(
        [
            X_validation_esm,
            X_validation_kmer,
            X_validation_numeric,
            X_validation_categorical,
        ],
        format="csr",
    )

    # --------------------------------------------------
    # Selected model metrics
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

    train_metrics = calculate_metrics(
        y_true=y_train,
        y_pred=train_predictions,
    )

    validation_metrics = calculate_metrics(
        y_true=y_validation,
        y_pred=validation_predictions,
    )

    metrics = {
        "train": train_metrics,
        "validation": validation_metrics,
    }

    # --------------------------------------------------
    # Optional held-out test evaluation
    # --------------------------------------------------

    if args.include_test:

        y_test = (
            test_df[TARGET_COLUMN]
            .to_numpy(
                dtype=np.float32
            )
        )

        X_test_esm = get_embedding_rows(
            df=test_df,
            embedding_matrix=embedding_matrix,
            sequence_to_index=sequence_to_index,
        )

        X_test_esm = (
            esm_scaler
            .transform(
                X_test_esm
            )
            .astype(
                np.float32,
                copy=False,
            )
        )

        X_test_esm = csr_matrix(
            X_test_esm
        )

        X_test_numeric = (
            numeric_scaler
            .transform(
                test_df[
                    NUMERIC_PEPTIDE_FEATURES
                ]
            )
            .astype(
                np.float32,
                copy=False,
            )
        )

        X_test_numeric = csr_matrix(
            X_test_numeric
        )

        test_categorical = (
            prepare_categorical_frame(
                test_df,
                categorical_columns,
            )
        )

        X_test_categorical = (
            encoder.transform(
                test_categorical
            )
        )

        X_test_kmer = (
            best_vectorizer.transform(
                test_df["sequence"]
            )
            .astype(
                np.float32
            )
        )

        X_test = hstack(
            [
                X_test_esm,
                X_test_kmer,
                X_test_numeric,
                X_test_categorical,
            ],
            format="csr",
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

    # --------------------------------------------------
    # Report
    # --------------------------------------------------

    print(
        "\nBEST HYBRID MODEL"
    )

    print(
        "-----------------"
    )

    print(
        f"  k-mer range: "
        f"{best_ngram_range}"
    )

    print(
        f"  alpha: "
        f"{best_alpha:g}"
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

        print(
            f"  Error factor: "
            f"{split_metrics['error_factor']:.3f}x"
        )

        print(
            f"  Twofold dilutions: "
            f"{split_metrics['twofold_dilutions']:.3f}"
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

    model_path = (
        output_dir
        / "model.joblib"
    )

    metrics_path = (
        output_dir
        / "metrics.json"
    )

    search_results_path = (
        output_dir
        / "search_results.csv"
    )

    validation_predictions_path = (
        output_dir
        / "validation_predictions.csv"
    )

    artifact = {
        "model": best_model,
        "vectorizer": best_vectorizer,
        "esm_scaler": esm_scaler,
        "numeric_scaler": numeric_scaler,
        "categorical_encoder": encoder,
        "numeric_columns": (
            NUMERIC_PEPTIDE_FEATURES
        ),
        "categorical_columns": (
            categorical_columns
        ),
        "context": args.context,
        "embedding_dimension": (
            embedding_dimension
        ),
        "embedding_file": str(
            args.embeddings
        ),
        "ngram_range": (
            best_ngram_range
        ),
        "alpha": best_alpha,
    }

    joblib.dump(
        artifact,
        model_path,
    )

    results = {
        "model_type": (
            "frozen_esm2_mean_kmer_tfidf_ridge"
        ),
        "context": args.context,
        "target": TARGET_COLUMN,
        "input_dataset": str(
            args.input
        ),
        "embedding_file": str(
            args.embeddings
        ),
        "embedding_dimension": (
            embedding_dimension
        ),
        "numeric_features": (
            NUMERIC_PEPTIDE_FEATURES
        ),
        "categorical_features": (
            categorical_columns
        ),
        "best_ngram_range": list(
            best_ngram_range
        ),
        "best_alpha": best_alpha,
        "total_model_features": int(
            X_train.shape[1]
        ),
        "search_results": (
            search_results
        ),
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

    pd.DataFrame(
        search_results
    ).to_csv(
        search_results_path,
        index=False,
    )

    validation_predictions_df = (
        validation_df[
            [
                "dbaasp_id",
                "sequence",
                "ncbi_species",
                "gram_stain",
                TARGET_COLUMN,
            ]
        ]
        .copy()
    )

    validation_predictions_df[
        "prediction"
    ] = validation_predictions

    validation_predictions_df[
        "residual"
    ] = (
        validation_predictions_df[
            TARGET_COLUMN
        ]
        - validation_predictions_df[
            "prediction"
        ]
    )

    validation_predictions_df.to_csv(
        validation_predictions_path,
        index=False,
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

    print(
        f"  {search_results_path}"
    )

    print(
        f"  {validation_predictions_path}"
    )


if __name__ == "__main__":
    main()