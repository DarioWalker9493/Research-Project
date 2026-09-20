#!/usr/bin/env python3

import argparse
import json
import os
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, hstack
from scipy.stats import spearmanr
from sklearn.decomposition import TruncatedSVD
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics import (
    mean_absolute_error,
    r2_score,
    root_mean_squared_error,
)
from sklearn.preprocessing import OneHotEncoder
from xgboost import XGBRegressor


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_EMBEDDINGS = Path(
    "artifacts/embeddings/esm2_t30_150M_mean.npz"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/hybrid_esm_xgboost"
)

TARGET_COLUMN = "log10_mic_ug_ml"
RANDOM_STATE = 42

AMINO_ACIDS = list(
    "ACDEFGHIKLMNPQRSTVWY"
)

BASE_NUMERIC_FEATURES = [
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

BASE_CATEGORICAL_FEATURES = [
    "n_terminus_name",
    "c_terminus_name",
    "cycle_types",
]

PARAMETER_GRID = [
    {
        "max_depth": 3,
        "learning_rate": 0.05,
        "min_child_weight": 1,
        "subsample": 0.8,
        "colsample_bytree": 0.8,
    },
    {
        "max_depth": 6,
        "learning_rate": 0.05,
        "min_child_weight": 1,
        "subsample": 0.8,
        "colsample_bytree": 0.8,
    },
    {
        "max_depth": 10,
        "learning_rate": 0.05,
        "min_child_weight": 1,
        "subsample": 0.8,
        "colsample_bytree": 0.8,
    },
    {
        "max_depth": 6,
        "learning_rate": 0.05,
        "min_child_weight": 5,
        "subsample": 0.8,
        "colsample_bytree": 0.8,
    },
    {
        "max_depth": 6,
        "learning_rate": 0.1,
        "min_child_weight": 1,
        "subsample": 0.8,
        "colsample_bytree": 0.8,
    },
    {
        "max_depth": 6,
        "learning_rate": 0.05,
        "min_child_weight": 1,
        "subsample": 1.0,
        "colsample_bytree": 1.0,
    },
]


def detect_n_jobs() -> int:
    """
    Use CPUs allocated by Slurm.

    Outside Slurm, default to one CPU.
    """

    slurm_cpus = os.environ.get(
        "SLURM_CPUS_PER_TASK"
    )

    if slurm_cpus is not None:
        return int(slurm_cpus)

    return 1


def add_amino_acid_composition(
    df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Add relative composition of the 20 canonical
    amino acids.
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


def get_numeric_columns() -> list[str]:
    """
    Classical peptide features used by the tree
    baselines.
    """

    return (
        BASE_NUMERIC_FEATURES
        + [
            f"aa_frac_{aa}"
            for aa in AMINO_ACIDS
        ]
    )


def get_categorical_columns(
    context: str,
) -> list[str]:
    """
    Return peptide categorical features plus the
    requested biological context.
    """

    columns = (
        BASE_CATEGORICAL_FEATURES.copy()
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
    Convert categorical columns to stable strings and
    replace missing values.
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
    Retrieve one frozen ESM embedding for every row
    of a dataframe.
    """

    indices = (
        df["sequence"]
        .astype(str)
        .map(sequence_to_index)
    )

    if indices.isna().any():
        missing_sequences = (
            df.loc[
                indices.isna(),
                "sequence",
            ]
            .astype(str)
            .drop_duplicates()
            .tolist()
        )

        preview = missing_sequences[:10]

        raise ValueError(
            "Missing ESM embeddings for "
            f"{len(missing_sequences)} sequences. "
            f"Examples: {preview}"
        )

    indices = (
        indices
        .to_numpy(
            dtype=np.int64
        )
    )

    return embedding_matrix[
        indices
    ]


def calculate_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
) -> dict:
    """
    Calculate regression metrics used throughout the
    MIC benchmark.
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


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Frozen ESM-2 XGBoost hybrid model "
            "for quantitative AMP MIC prediction."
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
        "--feature-set",
        choices=[
            "esm",
            "esm_kmer",
        ],
        required=True,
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
        default=500,
    )

    parser.add_argument(
        "--n-jobs",
        type=int,
        default=None,
    )

    parser.add_argument(
        "--kmer-size",
        type=int,
        default=4,
    )

    parser.add_argument(
        "--kmer-components",
        type=int,
        default=256,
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

    numeric_columns = (
        get_numeric_columns()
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
        *numeric_columns,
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
    # ESM features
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

    X_train_esm = csr_matrix(
        X_train_esm
    )

    X_validation_esm = csr_matrix(
        X_validation_esm
    )

    # --------------------------------------------------
    # Classical numeric features
    # --------------------------------------------------

    X_train_numeric = csr_matrix(
        train_df[
            numeric_columns
        ]
        .to_numpy(
            dtype=np.float32
        )
    )

    X_validation_numeric = csr_matrix(
        validation_df[
            numeric_columns
        ]
        .to_numpy(
            dtype=np.float32
        )
    )

    if not np.isfinite(
        X_train_numeric.data
    ).all():
        raise ValueError(
            "Non-finite training numeric features."
        )

    if not np.isfinite(
        X_validation_numeric.data
    ).all():
        raise ValueError(
            "Non-finite validation numeric features."
        )

    # --------------------------------------------------
    # Categorical/context features
    # --------------------------------------------------

    encoder = OneHotEncoder(
        handle_unknown="ignore",
        sparse_output=True,
        dtype=np.float32,
    )

    X_train_categorical = (
        encoder.fit_transform(
            prepare_categorical_frame(
                train_df,
                categorical_columns,
            )
        )
    )

    X_validation_categorical = (
        encoder.transform(
            prepare_categorical_frame(
                validation_df,
                categorical_columns,
            )
        )
    )

    # --------------------------------------------------
    # Optional k-mer representation
    # --------------------------------------------------

    kmer_vectorizer = None
    kmer_svd = None
    kmer_explained_variance = None

    X_train_kmer = None
    X_validation_kmer = None

    if args.feature_set == "esm_kmer":
        kmer_vectorizer = TfidfVectorizer(
            analyzer="char",
            ngram_range=(
                args.kmer_size,
                args.kmer_size,
            ),
            lowercase=False,
            dtype=np.float32,
        )

        X_train_kmer_sparse = (
            kmer_vectorizer.fit_transform(
                train_df["sequence"]
                .astype(str)
            )
        )

        X_validation_kmer_sparse = (
            kmer_vectorizer.transform(
                validation_df["sequence"]
                .astype(str)
            )
        )

        if (
            X_train_kmer_sparse.shape[1]
            <= args.kmer_components
        ):
            raise ValueError(
                "k-mer vocabulary is too small for "
                f"{args.kmer_components} SVD components. "
                "Vocabulary size: "
                f"{X_train_kmer_sparse.shape[1]}"
            )

        kmer_svd = TruncatedSVD(
            n_components=args.kmer_components,
            random_state=RANDOM_STATE,
        )

        X_train_kmer = (
            kmer_svd
            .fit_transform(
                X_train_kmer_sparse
            )
            .astype(
                np.float32,
                copy=False,
            )
        )

        X_validation_kmer = (
            kmer_svd
            .transform(
                X_validation_kmer_sparse
            )
            .astype(
                np.float32,
                copy=False,
            )
        )

        kmer_explained_variance = float(
            kmer_svd
            .explained_variance_ratio_
            .sum()
        )

        X_train_kmer = csr_matrix(
            X_train_kmer
        )

        X_validation_kmer = csr_matrix(
            X_validation_kmer
        )

    # --------------------------------------------------
    # Assemble final model matrices
    # --------------------------------------------------

    train_blocks = [
        X_train_esm,
        X_train_numeric,
        X_train_categorical,
    ]

    validation_blocks = [
        X_validation_esm,
        X_validation_numeric,
        X_validation_categorical,
    ]

    if args.feature_set == "esm_kmer":
        train_blocks.append(
            X_train_kmer
        )

        validation_blocks.append(
            X_validation_kmer
        )

    X_train = hstack(
        train_blocks,
        format="csr",
        dtype=np.float32,
    )

    X_validation = hstack(
        validation_blocks,
        format="csr",
        dtype=np.float32,
    )

    print()
    print(
        "Frozen ESM-2 XGBoost Hybrid"
    )
    print(
        "---------------------------"
    )
    print(
        f"Feature set: {args.feature_set}"
    )
    print(
        f"Context: {args.context}"
    )
    print(
        f"Train rows: {len(train_df):,}"
    )
    print(
        "Validation rows: "
        f"{len(validation_df):,}"
    )
    print(
        f"ESM dimension: {embedding_dimension}"
    )
    print(
        "Classical numeric features: "
        f"{len(numeric_columns)}"
    )
    print(
        "Categorical encoded features: "
        f"{X_train_categorical.shape[1]}"
    )

    if args.feature_set == "esm_kmer":
        print(
            "k-mer size: "
            f"{args.kmer_size}"
        )
        print(
            "k-mer SVD dimensions: "
            f"{args.kmer_components}"
        )
        print(
            "k-mer explained variance: "
            f"{kmer_explained_variance:.4f}"
        )

    print(
        f"Total model features: "
        f"{X_train.shape[1]:,}"
    )
    print(
        f"Trees per model: "
        f"{args.n_estimators}"
    )
    print(
        f"CPU workers: {n_jobs}"
    )

    # --------------------------------------------------
    # Hyperparameter search
    # --------------------------------------------------

    search_results = []

    best_model = None
    best_parameters = None
    best_validation_mae = np.inf

    for index, parameters in enumerate(
        PARAMETER_GRID,
        start=1,
    ):
        print()
        print(
            f"Configuration "
            f"{index}/{len(PARAMETER_GRID)}"
        )

        for key, value in parameters.items():
            print(
                f"  {key}: {value}"
            )

        model = XGBRegressor(
            n_estimators=args.n_estimators,
            objective="reg:squarederror",
            eval_metric="mae",
            tree_method="hist",
            reg_alpha=0.0,
            reg_lambda=1.0,
            random_state=RANDOM_STATE,
            n_jobs=n_jobs,
            **parameters,
        )

        model.fit(
            X_train,
            y_train,
            verbose=False,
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

        search_results.append(
            {
                **parameters,
                **validation_metrics,
            }
        )

        print(
            "  Validation MAE: "
            f"{validation_metrics['mae']:.4f}"
        )
        print(
            "  Validation RMSE: "
            f"{validation_metrics['rmse']:.4f}"
        )
        print(
            "  Validation R2: "
            f"{validation_metrics['r2']:.4f}"
        )
        print(
            "  Validation Spearman: "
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
            "No XGBoost model was fitted."
        )

    # --------------------------------------------------
    # Development metrics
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

    # --------------------------------------------------
    # Optional held-out test evaluation
    # --------------------------------------------------

    X_test = None
    y_test = None

    if args.include_test:
        y_test = (
            test_df[TARGET_COLUMN]
            .to_numpy(
                dtype=np.float32
            )
        )

        X_test_esm = csr_matrix(
            get_embedding_rows(
                df=test_df,
                embedding_matrix=embedding_matrix,
                sequence_to_index=sequence_to_index,
            )
        )

        X_test_numeric = csr_matrix(
            test_df[
                numeric_columns
            ]
            .to_numpy(
                dtype=np.float32
            )
        )

        X_test_categorical = (
            encoder.transform(
                prepare_categorical_frame(
                    test_df,
                    categorical_columns,
                )
            )
        )

        test_blocks = [
            X_test_esm,
            X_test_numeric,
            X_test_categorical,
        ]

        if args.feature_set == "esm_kmer":
            X_test_kmer_sparse = (
                kmer_vectorizer.transform(
                    test_df["sequence"]
                    .astype(str)
                )
            )

            X_test_kmer = (
                kmer_svd
                .transform(
                    X_test_kmer_sparse
                )
                .astype(
                    np.float32,
                    copy=False,
                )
            )

            test_blocks.append(
                csr_matrix(
                    X_test_kmer
                )
            )

        X_test = hstack(
            test_blocks,
            format="csr",
            dtype=np.float32,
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
    # Print best result
    # --------------------------------------------------

    print()
    print(
        "BEST HYBRID MODEL"
    )
    print(
        "-----------------"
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
        print()
        print(
            split_name.upper()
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
        / args.feature_set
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

    native_model_path = (
        output_dir
        / "xgboost_model.json"
    )

    preprocessing_path = (
        output_dir
        / "preprocessing.joblib"
    )

    metrics_path = (
        output_dir
        / "metrics.json"
    )

    validation_predictions_path = (
        output_dir
        / "validation_predictions.csv"
    )

    joblib.dump(
        best_model,
        model_path,
    )

    best_model.save_model(
        native_model_path
    )

    preprocessing = {
        "feature_set": args.feature_set,
        "context": args.context,
        "numeric_columns": numeric_columns,
        "categorical_columns": categorical_columns,
        "encoder": encoder,
        "kmer_vectorizer": kmer_vectorizer,
        "kmer_svd": kmer_svd,
        "embedding_file": str(
            args.embeddings
        ),
        "embedding_dimension": (
            embedding_dimension
        ),
        "kmer_size": (
            args.kmer_size
            if args.feature_set == "esm_kmer"
            else None
        ),
        "kmer_components": (
            args.kmer_components
            if args.feature_set == "esm_kmer"
            else None
        ),
    }

    joblib.dump(
        preprocessing,
        preprocessing_path,
    )

    validation_output = pd.DataFrame(
        {
            "y_true": y_validation,
            "y_pred": validation_predictions,
        }
    )

    for column in [
        "dbaasp_id",
        "ncbi_species_taxid",
        "sequence",
    ]:
        if column in validation_df.columns:
            validation_output[column] = (
                validation_df[column]
                .to_numpy()
            )

    validation_output.to_csv(
        validation_predictions_path,
        index=False,
    )

    results = {
        "model_type": "xgboost",
        "feature_set": args.feature_set,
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
        "random_state": RANDOM_STATE,
        "n_estimators": (
            args.n_estimators
        ),
        "n_jobs": n_jobs,
        "numeric_features": (
            numeric_columns
        ),
        "categorical_features": (
            categorical_columns
        ),
        "categorical_encoded_features": int(
            X_train_categorical.shape[1]
        ),
        "kmer_size": (
            args.kmer_size
            if args.feature_set == "esm_kmer"
            else None
        ),
        "kmer_components": (
            args.kmer_components
            if args.feature_set == "esm_kmer"
            else None
        ),
        "kmer_explained_variance": (
            kmer_explained_variance
        ),
        "total_model_features": int(
            X_train.shape[1]
        ),
        "parameter_search": (
            search_results
        ),
        "best_parameters": (
            best_parameters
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

    print()
    print("Saved:")
    print(
        f"  {model_path}"
    )
    print(
        f"  {native_model_path}"
    )
    print(
        f"  {preprocessing_path}"
    )
    print(
        f"  {metrics_path}"
    )
    print(
        f"  {validation_predictions_path}"
    )


if __name__ == "__main__":
    main()
