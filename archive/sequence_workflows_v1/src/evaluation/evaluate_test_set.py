import argparse
import gc
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
from scipy.sparse import csr_matrix, hstack
from scipy.stats import spearmanr
from sklearn.metrics import (
    mean_absolute_error,
    r2_score,
    root_mean_squared_error,
)
from torch import nn


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_ARTIFACT_ROOT = Path(
    "artifacts"
)

DEFAULT_OUTPUT_DIR = Path(
    "artifacts/test_evaluation"
)

TARGET_COLUMN = "log10_mic_ug_ml"

AMINO_ACIDS = list(
    "ACDEFGHIKLMNPQRSTVWY"
)

CONTEXTS = [
    "none",
    "gram",
    "species",
]


class MLPRegressor(nn.Module):
    """
    Architecture used by the frozen ESM-2 MLP models.
    """

    def __init__(
        self,
        input_dimension: int,
        hidden_dims: list[int],
        dropout: float,
    ) -> None:
        super().__init__()

        layers = []
        previous_dimension = (
            input_dimension
        )

        for hidden_dimension in hidden_dims:
            layers.extend(
                [
                    nn.Linear(
                        previous_dimension,
                        hidden_dimension,
                    ),
                    nn.ReLU(),
                    nn.Dropout(
                        dropout
                    ),
                ]
            )

            previous_dimension = (
                hidden_dimension
            )

        layers.append(
            nn.Linear(
                previous_dimension,
                1,
            )
        )

        self.network = nn.Sequential(
            *layers
        )

    def forward(
        self,
        x: torch.Tensor,
    ) -> torch.Tensor:
        return (
            self.network(x)
            .squeeze(-1)
        )


def require_file(
    path: Path,
) -> None:
    """
    Fail clearly if a required trained artifact is missing.
    """

    if not path.exists():
        raise FileNotFoundError(
            f"Required artifact not found: {path}"
        )


def calculate_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
) -> dict:
    """
    Calculate final held-out test metrics.
    """

    mae = float(
        mean_absolute_error(
            y_true,
            y_pred,
        )
    )

    rmse = float(
        root_mean_squared_error(
            y_true,
            y_pred,
        )
    )

    r2 = float(
        r2_score(
            y_true,
            y_pred,
        )
    )

    if np.allclose(
        y_pred,
        y_pred[0],
    ):
        spearman = None

    else:
        spearman = float(
            spearmanr(
                y_true,
                y_pred,
            ).statistic
        )

    return {
        "n": int(
            len(y_true)
        ),
        "mae": mae,
        "rmse": rmse,
        "r2": r2,
        "spearman": spearman,
        "error_factor": float(
            10**mae
        ),
        "twofold_dilutions": float(
            mae
            / np.log10(2)
        ),
    }


def add_amino_acid_composition(
    df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Add the same amino-acid composition features that were
    used when fitting Ridge, Random Forest, and XGBoost.
    """

    df = df.copy()

    sequences = (
        df["sequence"]
        .astype(str)
    )

    lengths = sequences.str.len()

    if (lengths == 0).any():
        raise ValueError(
            "Empty peptide sequence detected."
        )

    for aa in AMINO_ACIDS:
        df[f"aa_frac_{aa}"] = (
            sequences.str.count(aa)
            / lengths
        )

    return df


def prepare_categorical_frame(
    df: pd.DataFrame,
    columns: list[str],
) -> pd.DataFrame:
    """
    Match the preprocessing used for ESM models.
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


def load_embeddings(
    path: Path,
    cache: dict,
) -> tuple[np.ndarray, dict[str, int]]:
    """
    Load an ESM embedding artifact once and cache it.
    """

    path = path.resolve()

    if path not in cache:
        require_file(
            path
        )

        data = np.load(
            path,
            allow_pickle=False,
        )

        sequences = (
            data["sequences"]
            .astype(str)
        )

        embeddings = (
            data["embeddings"]
            .astype(
                np.float32,
                copy=False,
            )
        )

        sequence_to_index = {
            sequence: index
            for index, sequence
            in enumerate(
                sequences
            )
        }

        cache[path] = (
            embeddings,
            sequence_to_index,
        )

    return cache[path]


def get_embedding_rows(
    df: pd.DataFrame,
    embeddings: np.ndarray,
    sequence_to_index: dict[str, int],
) -> np.ndarray:
    """
    Retrieve one frozen ESM embedding per test row.
    """

    indices = (
        df["sequence"]
        .map(
            sequence_to_index
        )
    )

    if indices.isna().any():
        missing_count = (
            df.loc[
                indices.isna(),
                "sequence",
            ]
            .nunique()
        )

        raise ValueError(
            f"{missing_count} test sequences "
            "have no ESM embedding."
        )

    return embeddings[
        indices.to_numpy(
            dtype=np.int64
        )
    ]


def evaluate_pipeline(
    artifact_path: Path,
    test_df: pd.DataFrame,
) -> np.ndarray:
    """
    Evaluate a saved sklearn-style pipeline.
    """

    require_file(
        artifact_path
    )

    model = joblib.load(
        artifact_path
    )

    predictions = model.predict(
        test_df
    )

    del model

    gc.collect()

    return np.asarray(
        predictions,
        dtype=float,
    )


def evaluate_kmer(
    artifact_path: Path,
    test_df: pd.DataFrame,
) -> np.ndarray:
    """
    Evaluate the saved k-mer + Ridge model.
    """

    require_file(
        artifact_path
    )

    artifact = joblib.load(
        artifact_path
    )

    vectorizer = artifact[
        "vectorizer"
    ]

    scaler = artifact[
        "scaler"
    ]

    encoder = artifact[
        "encoder"
    ]

    model = artifact[
        "model"
    ]

    numeric_columns = artifact[
        "numeric_columns"
    ]

    categorical_columns = artifact[
        "categorical_columns"
    ]

    X_kmer = (
        vectorizer.transform(
            test_df["sequence"]
        )
    )

    X_numeric = csr_matrix(
        scaler.transform(
            test_df[
                numeric_columns
            ]
        )
    )

    X_categorical = (
        encoder.transform(
            test_df[
                categorical_columns
            ]
        )
    )

    X_test = hstack(
        [
            X_kmer,
            X_numeric,
            X_categorical,
        ],
        format="csr",
    )

    predictions = model.predict(
        X_test
    )

    del artifact
    del model
    del X_test

    gc.collect()

    return np.asarray(
        predictions,
        dtype=float,
    )


def evaluate_esm_ridge(
    artifact_path: Path,
    test_df: pd.DataFrame,
    embedding_cache: dict,
) -> np.ndarray:
    """
    Evaluate frozen ESM-2 + Ridge.
    """

    require_file(
        artifact_path
    )

    artifact = joblib.load(
        artifact_path
    )

    embedding_path = Path(
        artifact[
            "embedding_file"
        ]
    )

    (
        embeddings,
        sequence_to_index,
    ) = load_embeddings(
        embedding_path,
        embedding_cache,
    )

    X_esm = get_embedding_rows(
        test_df,
        embeddings,
        sequence_to_index,
    )

    X_esm = (
        artifact[
            "esm_scaler"
        ]
        .transform(
            X_esm
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    numeric_columns = artifact[
        "numeric_columns"
    ]

    X_numeric = (
        artifact[
            "numeric_scaler"
        ]
        .transform(
            test_df[
                numeric_columns
            ]
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    categorical_columns = artifact[
        "categorical_columns"
    ]

    X_categorical = (
        artifact[
            "categorical_encoder"
        ]
        .transform(
            prepare_categorical_frame(
                test_df,
                categorical_columns,
            )
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_test = np.concatenate(
        [
            X_esm,
            X_numeric,
            X_categorical,
        ],
        axis=1,
    ).astype(
        np.float32,
        copy=False,
    )

    predictions = (
        artifact["model"]
        .predict(
            X_test
        )
    )

    del artifact
    del X_test

    gc.collect()

    return np.asarray(
        predictions,
        dtype=float,
    )


def evaluate_esm_mlp(
    model_path: Path,
    preprocessing_path: Path,
    test_df: pd.DataFrame,
    embedding_cache: dict,
    batch_size: int,
) -> np.ndarray:
    """
    Evaluate frozen ESM-2 + MLP on CPU.

    No training or parameter selection occurs here.
    """

    require_file(
        model_path
    )

    require_file(
        preprocessing_path
    )

    preprocessing = joblib.load(
        preprocessing_path
    )

    embedding_path = Path(
        preprocessing[
            "embedding_file"
        ]
    )

    (
        embeddings,
        sequence_to_index,
    ) = load_embeddings(
        embedding_path,
        embedding_cache,
    )

    X_esm = get_embedding_rows(
        test_df,
        embeddings,
        sequence_to_index,
    )

    X_esm = (
        preprocessing[
            "esm_scaler"
        ]
        .transform(
            X_esm
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    numeric_columns = preprocessing[
        "numeric_columns"
    ]

    X_numeric = (
        preprocessing[
            "numeric_scaler"
        ]
        .transform(
            test_df[
                numeric_columns
            ]
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    categorical_columns = (
        preprocessing[
            "categorical_columns"
        ]
    )

    X_categorical = (
        preprocessing[
            "categorical_encoder"
        ]
        .transform(
            prepare_categorical_frame(
                test_df,
                categorical_columns,
            )
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_test = np.concatenate(
        [
            X_esm,
            X_numeric,
            X_categorical,
        ],
        axis=1,
    ).astype(
        np.float32,
        copy=False,
    )

    checkpoint = torch.load(
        model_path,
        map_location="cpu",
        weights_only=False,
    )

    model = MLPRegressor(
        input_dimension=int(
            checkpoint[
                "input_dimension"
            ]
        ),
        hidden_dims=checkpoint[
            "hidden_dims"
        ],
        dropout=float(
            checkpoint[
                "dropout"
            ]
        ),
    )

    model.load_state_dict(
        checkpoint[
            "state_dict"
        ]
    )

    model.eval()

    predictions = []

    with torch.inference_mode():
        for start in range(
            0,
            len(X_test),
            batch_size,
        ):
            end = min(
                start
                + batch_size,
                len(X_test),
            )

            batch = torch.from_numpy(
                X_test[
                    start:end
                ]
            )

            batch_predictions = (
                model(batch)
                .numpy()
            )

            predictions.append(
                batch_predictions
            )

    predictions = np.concatenate(
        predictions
    )

    del preprocessing
    del checkpoint
    del model
    del X_test

    gc.collect()

    return np.asarray(
        predictions,
        dtype=float,
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Final evaluation of all selected models "
            "on the untouched exact-sequence test split."
        )
    )

    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
    )

    parser.add_argument(
        "--artifact-root",
        type=Path,
        default=DEFAULT_ARTIFACT_ROOT,
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
    )

    parser.add_argument(
        "--mlp-batch-size",
        type=int,
        default=1024,
    )

    args = parser.parse_args()

    # --------------------------------------------------
    # Load held-out test split
    # --------------------------------------------------

    df = pd.read_csv(
        args.input,
        low_memory=False,
    )

    test_df = (
        df.loc[
            df["split"]
            == "test"
        ]
        .copy()
        .reset_index(
            drop=True
        )
    )

    if test_df.empty:
        raise ValueError(
            "Test split is empty."
        )

    test_df = add_amino_acid_composition(
        test_df
    )

    y_true = (
        test_df[
            TARGET_COLUMN
        ]
        .to_numpy(
            dtype=float
        )
    )

    print(
        "\nFinal Exact-Sequence Test Evaluation"
    )
    print(
        "===================================="
    )
    print(
        f"Test rows: {len(test_df):,}"
    )
    print(
        f"Unique sequences: "
        f"{test_df['sequence'].nunique():,}"
    )
    print(
        "\nNo model fitting or hyperparameter "
        "selection is performed.\n"
    )

    results = []

    prediction_columns = [
        "dbaasp_id",
        "ncbi_species_taxid",
        "ncbi_species",
        "gram_stain",
        "sequence",
        TARGET_COLUMN,
    ]

    predictions_df = (
        test_df[
            prediction_columns
        ]
        .copy()
    )

    embedding_cache = {}

    def record_result(
        family: str,
        context: str,
        predictions: np.ndarray,
    ) -> None:
        metrics = calculate_metrics(
            y_true=y_true,
            y_pred=predictions,
        )

        row = {
            "model": family,
            "context": context,
            **metrics,
        }

        results.append(
            row
        )

        column_name = (
            f"{family}_{context}"
            .replace(
                "-",
                "_",
            )
        )

        predictions_df[
            column_name
        ] = predictions

        spearman_text = (
            "NA"
            if metrics[
                "spearman"
            ] is None
            else (
                f"{metrics['spearman']:.4f}"
            )
        )

        print(
            f"{family:15s} "
            f"{context:7s} | "
            f"MAE {metrics['mae']:.4f} | "
            f"RMSE {metrics['rmse']:.4f} | "
            f"R2 {metrics['r2']:.4f} | "
            f"Spearman {spearman_text}"
        )

    # --------------------------------------------------
    # Mean baseline
    # --------------------------------------------------

    mean_path = (
        args.artifact_root
        / "baseline_mean"
        / "model.json"
    )

    require_file(
        mean_path
    )

    with mean_path.open(
        "r",
        encoding="utf-8",
    ) as file:
        mean_artifact = json.load(
            file
        )

    mean_prediction = float(
        mean_artifact[
            "prediction_log10_mic_ug_ml"
        ]
    )

    record_result(
        family="mean",
        context="none",
        predictions=np.full(
            len(test_df),
            mean_prediction,
            dtype=float,
        ),
    )

    # --------------------------------------------------
    # Standard Ridge
    # --------------------------------------------------

    for context in CONTEXTS:
        predictions = evaluate_pipeline(
            args.artifact_root
            / "baseline_ridge"
            / context
            / "model.joblib",
            test_df,
        )

        record_result(
            "ridge",
            context,
            predictions,
        )

    # --------------------------------------------------
    # k-mer Ridge
    # --------------------------------------------------

    for context in CONTEXTS:
        predictions = evaluate_kmer(
            args.artifact_root
            / "baseline_kmer"
            / context
            / "model.joblib",
            test_df,
        )

        record_result(
            "kmer_ridge",
            context,
            predictions,
        )

    # --------------------------------------------------
    # Random Forest
    # --------------------------------------------------

    for context in CONTEXTS:
        predictions = evaluate_pipeline(
            args.artifact_root
            / "baseline_random_forest"
            / context
            / "model.joblib",
            test_df,
        )

        record_result(
            "random_forest",
            context,
            predictions,
        )

    # --------------------------------------------------
    # XGBoost
    # --------------------------------------------------

    for context in CONTEXTS:
        predictions = evaluate_pipeline(
            args.artifact_root
            / "baseline_xgboost"
            / context
            / "model.joblib",
            test_df,
        )

        record_result(
            "xgboost",
            context,
            predictions,
        )

    # --------------------------------------------------
    # Frozen ESM-2 + Ridge
    # --------------------------------------------------

    for context in CONTEXTS:
        predictions = evaluate_esm_ridge(
            args.artifact_root
            / "esm_ridge"
            / context
            / "model.joblib",
            test_df,
            embedding_cache,
        )

        record_result(
            "esm_ridge",
            context,
            predictions,
        )

    # --------------------------------------------------
    # Frozen ESM-2 + MLP
    # --------------------------------------------------

    for context in CONTEXTS:
        predictions = evaluate_esm_mlp(
            model_path=(
                args.artifact_root
                / "esm_mlp"
                / context
                / "model.pt"
            ),
            preprocessing_path=(
                args.artifact_root
                / "esm_mlp"
                / context
                / "preprocessing.joblib"
            ),
            test_df=test_df,
            embedding_cache=(
                embedding_cache
            ),
            batch_size=(
                args.mlp_batch_size
            ),
        )

        record_result(
            "esm_mlp",
            context,
            predictions,
        )

    # --------------------------------------------------
    # Save final benchmark
    # --------------------------------------------------

    args.output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    metrics_df = pd.DataFrame(
        results
    )

    metrics_csv_path = (
        args.output_dir
        / "exact_sequence_test_metrics.csv"
    )

    metrics_json_path = (
        args.output_dir
        / "exact_sequence_test_metrics.json"
    )

    predictions_path = (
        args.output_dir
        / "exact_sequence_test_predictions.csv"
    )

    metrics_df.to_csv(
        metrics_csv_path,
        index=False,
    )

    predictions_df.to_csv(
        predictions_path,
        index=False,
    )

    json_records = json.loads(
        metrics_df.to_json(
            orient="records"
        )
    )

    with metrics_json_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            json_records,
            file,
            indent=2,
        )

    print(
        "\nFinal test metrics"
    )
    print(
        "------------------"
    )

    display_columns = [
        "model",
        "context",
        "mae",
        "rmse",
        "r2",
        "spearman",
        "error_factor",
        "twofold_dilutions",
    ]

    print(
        metrics_df[
            display_columns
        ].to_string(
            index=False,
            float_format=lambda value: (
                f"{value:.4f}"
            ),
        )
    )

    print(
        "\nSaved:"
    )
    print(
        f"  {metrics_csv_path}"
    )
    print(
        f"  {metrics_json_path}"
    )
    print(
        f"  {predictions_path}"
    )

    print(
        "\nIMPORTANT: These are final held-out "
        "test results. Do not use them for further "
        "hyperparameter or model selection."
    )


if __name__ == "__main__":
    main()