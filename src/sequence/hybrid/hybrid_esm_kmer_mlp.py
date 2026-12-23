import argparse
import hashlib
import os
import copy
import json
import random
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr
from sklearn.decomposition import TruncatedSVD
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics import (
    mean_absolute_error,
    r2_score,
    root_mean_squared_error,
)
from sklearn.preprocessing import (
    OneHotEncoder,
    StandardScaler,
)
from torch import nn
from torch.utils.data import DataLoader, TensorDataset


DEFAULT_INPUT = Path(
    "dataset/split/homology_split/mic_observations.csv"
)

DEFAULT_EMBEDDINGS = Path(
    "artifacts/embeddings/esm2_t30_150M_mean.npz"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/sequence/homology60_v1"
)

TARGET_COLUMN = "log10_mic_ug_ml"

RANDOM_STATE = 42
REFERENCE_SEEDS = [42, 123, 456, 789, 2026]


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


CONFIGURATIONS = [
    {
        "hidden_dims": [256, 128],
        "dropout": 0.1,
        "learning_rate": 1e-3,
        "weight_decay": 1e-4,
    },
    {
        "hidden_dims": [512, 256],
        "dropout": 0.2,
        "learning_rate": 1e-3,
        "weight_decay": 1e-4,
    },
    {
        "hidden_dims": [512, 256],
        "dropout": 0.4,
        "learning_rate": 1e-3,
        "weight_decay": 1e-4,
    },
    {
        "hidden_dims": [512, 256],
        "dropout": 0.2,
        "learning_rate": 3e-4,
        "weight_decay": 1e-3,
    },
]


class MLPRegressor(nn.Module):
    def __init__(
        self,
        input_dimension: int,
        hidden_dims: list[int],
        dropout: float,
    ) -> None:
        super().__init__()

        layers = []
        previous_dimension = input_dimension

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

            previous_dimension = hidden_dimension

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


def set_seed(
    seed: int,
) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)

    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(
            seed
        )


def calculate_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
) -> dict:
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
    categorical = (
        df[columns]
        .copy()
    )

    for column in columns:
        categorical[column] = (
            categorical[column]
            .astype("string")
            .fillna("MISSING")
            .astype(str)
        )

    return categorical


def get_embedding_rows(
    df: pd.DataFrame,
    embedding_matrix: np.ndarray,
    sequence_to_index: dict[str, int],
) -> np.ndarray:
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

    indices = (
        indices
        .to_numpy(
            dtype=np.int64
        )
    )

    return embedding_matrix[
        indices
    ]


def predict(
    model: nn.Module,
    X: np.ndarray,
    batch_size: int,
    device: torch.device,
) -> np.ndarray:
    dataset = TensorDataset(
        torch.from_numpy(X)
    )

    loader = DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=False,
        num_workers=0,
        pin_memory=(
            device.type == "cuda"
        ),
    )

    predictions = []

    model.eval()

    with torch.inference_mode():
        for (features,) in loader:
            features = features.to(
                device,
                non_blocking=True,
            )

            batch_predictions = model(
                features
            )

            predictions.append(
                batch_predictions
                .cpu()
                .numpy()
            )

    return np.concatenate(
        predictions
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Frozen ESM-2 + k-mer TF-IDF/SVD + MLP "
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
        "--batch-size",
        type=int,
        default=512,
    )

    parser.add_argument(
        "--max-epochs",
        type=int,
        default=100,
    )

    parser.add_argument(
        "--patience",
        type=int,
        default=10,
    )

    parser.add_argument(
        "--include-test",
        action="store_true",
        help=(
            "Also evaluate the held-out test split. "
            "Do not use during routine development."
        ),
    )

    parser.add_argument(
        "--mode",
        choices=["standard", "sweep", "refine"],
        default="standard",
    )

    parser.add_argument(
        "--seed",
        type=int,
        choices=REFERENCE_SEEDS,
        default=42,
    )

    parser.add_argument(
        "--config-index",
        type=int,
        default=1,
    )

    parser.add_argument(
        "--device",
        choices=["cpu", "cuda"],
        default="cuda",
    )

    args = parser.parse_args()

    if args.include_test:
        parser.error("Test evaluation is disabled.")

    if args.mode != "standard" and args.context != "species":
        parser.error("Optimize only the species context.")

    if args.mode == "sweep" and args.seed != 42:
        parser.error("Stage 1 uses seed 42.")

    if not 1 <= args.config_index <= len(CONFIGURATIONS):
        parser.error("Invalid configuration index.")

    if args.mode == "standard" and args.config_index != 1:
        parser.error("Standard mode uses configuration 1.")

    if args.device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA unavailable.")

    device = torch.device(args.device)

    if device.type == "cpu":
        torch.set_num_threads(
            int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
        )
        torch.set_num_interop_threads(1)

    set_seed(args.seed)

    if args.kmer_size < 1 or args.kmer_components < 1:
        parser.error("Invalid k-mer configuration.")

    # --------------------------------------------------
    # Load data
    # --------------------------------------------------

    df = pd.read_csv(
        args.input,
        low_memory=False,
    )

    df["split"] = df["split"].replace(
        {"val": "validation"}
    )

    assert df["split"].value_counts().to_dict() == {
        "train": 27805,
        "validation": 3467,
        "test": 3474,
    }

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
        train_df,
        embedding_matrix,
        sequence_to_index,
    )

    X_validation_esm = get_embedding_rows(
        validation_df,
        embedding_matrix,
        sequence_to_index,
    )

    esm_scaler = StandardScaler()

    X_train_esm = (
        esm_scaler
        .fit_transform(
            X_train_esm
        )
        .astype(
            np.float32
        )
    )

    X_validation_esm = (
        esm_scaler
        .transform(
            X_validation_esm
        )
        .astype(
            np.float32
        )
    )

    # --------------------------------------------------
    # k-mer TF-IDF
    # --------------------------------------------------

    kmer_range = (
        args.kmer_size,
        args.kmer_size,
    )

    kmer_vectorizer = TfidfVectorizer(
        analyzer="char",
        ngram_range=kmer_range,
        lowercase=False,
        norm="l2",
        sublinear_tf=True,
    )

    X_train_kmer_sparse = (
        kmer_vectorizer.fit_transform(
            train_df["sequence"]
        )
    )

    X_validation_kmer_sparse = (
        kmer_vectorizer.transform(
            validation_df["sequence"]
        )
    )

    kmer_vocabulary_size = int(
        X_train_kmer_sparse.shape[1]
    )

    maximum_components = (
        kmer_vocabulary_size - 1
    )

    if maximum_components < 1:
        raise ValueError(
            "k-mer vocabulary is too small for SVD."
        )

    kmer_components = min(
        args.kmer_components,
        maximum_components,
    )

    kmer_svd = TruncatedSVD(
        n_components=kmer_components,
        n_iter=7,
        random_state=RANDOM_STATE,
    )

    X_train_kmer = (
        kmer_svd
        .fit_transform(
            X_train_kmer_sparse
        )
        .astype(
            np.float32
        )
    )

    X_validation_kmer = (
        kmer_svd
        .transform(
            X_validation_kmer_sparse
        )
        .astype(
            np.float32
        )
    )

    kmer_scaler = StandardScaler()

    X_train_kmer = (
        kmer_scaler
        .fit_transform(
            X_train_kmer
        )
        .astype(
            np.float32
        )
    )

    X_validation_kmer = (
        kmer_scaler
        .transform(
            X_validation_kmer
        )
        .astype(
            np.float32
        )
    )

    kmer_explained_variance = float(
        kmer_svd
        .explained_variance_ratio_
        .sum()
    )

    # --------------------------------------------------
    # Numeric peptide features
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
            np.float32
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
            np.float32
        )
    )

    # --------------------------------------------------
    # Categorical/context features
    # --------------------------------------------------

    encoder = OneHotEncoder(
        handle_unknown="ignore",
        sparse_output=False,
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
    # Combined feature matrices
    # --------------------------------------------------

    X_train = np.concatenate(
        [
            X_train_esm,
            X_train_kmer,
            X_train_numeric,
            X_train_categorical,
        ],
        axis=1,
    ).astype(
        np.float32,
        copy=False,
    )

    X_validation = np.concatenate(
        [
            X_validation_esm,
            X_validation_kmer,
            X_validation_numeric,
            X_validation_categorical,
        ],
        axis=1,
    ).astype(
        np.float32,
        copy=False,
    )

    input_dimension = int(
        X_train.shape[1]
    )

    print(
        "\nFrozen ESM-2 + k-mer + MLP"
    )

    print(
        "--------------------------"
    )

    print(
        f"Context: {args.context}"
    )

    print(
        f"Device: {device}"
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

    print(
        f"k-mer range: "
        f"{kmer_range}"
    )

    print(
        f"k-mer vocabulary: "
        f"{kmer_vocabulary_size:,}"
    )

    print(
        f"k-mer SVD dimensions: "
        f"{kmer_components}"
    )

    print(
        f"k-mer explained variance: "
        f"{kmer_explained_variance:.4f}"
    )

    print(
        f"Numeric features: "
        f"{X_train_numeric.shape[1]}"
    )

    print(
        f"Categorical features: "
        f"{X_train_categorical.shape[1]}"
    )

    print(
        f"Total input features: "
        f"{input_dimension}"
    )

    train_dataset = TensorDataset(
        torch.from_numpy(
            X_train
        ),
        torch.from_numpy(
            y_train
        ),
    )

    # --------------------------------------------------
    # Hyperparameter search
    # --------------------------------------------------

    search_results = []

    best_overall_state = None
    best_overall_config = None
    best_overall_epoch = None
    best_overall_mae = np.inf

    candidates = (
        list(enumerate(CONFIGURATIONS, start=1))
        if args.mode == "sweep"
        else [
            (
                args.config_index,
                CONFIGURATIONS[args.config_index - 1]
            )
        ]
    )

    for config_index, config in candidates:

        seed = args.seed

        set_seed(
            seed
        )

        print(
            f"\nConfiguration "
            f"{config_index}/"
            f"{len(CONFIGURATIONS)}"
        )

        print(
            f"  hidden_dims: "
            f"{config['hidden_dims']}"
        )

        print(
            f"  dropout: "
            f"{config['dropout']}"
        )

        print(
            f"  learning_rate: "
            f"{config['learning_rate']}"
        )

        print(
            f"  weight_decay: "
            f"{config['weight_decay']}"
        )

        generator = torch.Generator()

        generator.manual_seed(
            seed
        )

        train_loader = DataLoader(
            train_dataset,
            batch_size=args.batch_size,
            shuffle=True,
            generator=generator,
            num_workers=0,
            pin_memory=(device.type == "cuda"),
        )

        model = MLPRegressor(
            input_dimension=(
                input_dimension
            ),
            hidden_dims=(
                config[
                    "hidden_dims"
                ]
            ),
            dropout=(
                config[
                    "dropout"
                ]
            ),
        ).to(
            device
        )

        optimizer = torch.optim.AdamW(
            model.parameters(),
            lr=config[
                "learning_rate"
            ],
            weight_decay=config[
                "weight_decay"
            ],
        )

        loss_function = nn.MSELoss()

        best_config_mae = np.inf
        best_config_epoch = None
        best_config_state = None

        epochs_without_improvement = 0

        for epoch in range(
            1,
            args.max_epochs + 1,
        ):
            model.train()

            running_loss = 0.0
            observations = 0

            for (
                features,
                targets,
            ) in train_loader:

                features = features.to(
                    device,
                    non_blocking=True,
                )

                targets = targets.to(
                    device,
                    non_blocking=True,
                )

                optimizer.zero_grad(
                    set_to_none=True
                )

                outputs = model(
                    features
                )

                loss = loss_function(
                    outputs,
                    targets,
                )

                loss.backward()

                optimizer.step()

                batch_size = (
                    features.shape[0]
                )

                running_loss += (
                    loss.item()
                    * batch_size
                )

                observations += (
                    batch_size
                )

            validation_predictions = (
                predict(
                    model=model,
                    X=X_validation,
                    batch_size=(
                        args.batch_size
                    ),
                    device=device,
                )
            )

            validation_metrics = (
                calculate_metrics(
                    y_true=y_validation,
                    y_pred=(
                        validation_predictions
                    ),
                )
            )

            validation_mae = (
                validation_metrics[
                    "mae"
                ]
            )

            if (
                validation_mae
                < best_config_mae
            ):
                best_config_mae = (
                    validation_mae
                )

                best_config_epoch = (
                    epoch
                )

                best_config_state = (
                    copy.deepcopy(
                        model.state_dict()
                    )
                )

                epochs_without_improvement = 0

            else:
                epochs_without_improvement += 1

            if (
                epoch == 1
                or epoch % 10 == 0
                or epochs_without_improvement
                >= args.patience
            ):
                print(
                    f"  Epoch {epoch:3d} | "
                    f"train MSE "
                    f"{running_loss / observations:.4f} | "
                    f"val MAE "
                    f"{validation_mae:.4f}"
                )

            if (
                epochs_without_improvement
                >= args.patience
            ):
                print(
                    f"  Early stopping "
                    f"at epoch {epoch}"
                )
                break

        if best_config_state is None:
            raise RuntimeError(
                "No valid model state "
                "was recorded."
            )

        model.load_state_dict(
            best_config_state
        )

        config_predictions = predict(
            model=model,
            X=X_validation,
            batch_size=args.batch_size,
            device=device,
        )

        config_metrics = (
            calculate_metrics(
                y_true=y_validation,
                y_pred=(
                    config_predictions
                ),
            )
        )

        print(
            f"  Best epoch: "
            f"{best_config_epoch}"
        )

        print(
            f"  Best validation MAE: "
            f"{config_metrics['mae']:.4f}"
        )

        print(
            f"  Validation RMSE: "
            f"{config_metrics['rmse']:.4f}"
        )

        print(
            f"  Validation R2: "
            f"{config_metrics['r2']:.4f}"
        )

        print(
            f"  Validation Spearman: "
            f"{config_metrics['spearman']:.4f}"
        )

        search_results.append(
            {
                **config,
                "config_index": config_index,
                "best_epoch": (
                    best_config_epoch
                ),
                **config_metrics,
            }
        )

        if (
            config_metrics["mae"]
            < best_overall_mae
        ):
            best_overall_mae = (
                config_metrics["mae"]
            )

            best_overall_config = (
                copy.deepcopy(
                    config
                )
            )

            best_overall_epoch = (
                best_config_epoch
            )

            best_overall_state = (
                copy.deepcopy(
                    best_config_state
                )
            )

    if (
        best_overall_state is None
        or best_overall_config is None
    ):
        raise RuntimeError(
            "No best MLP configuration was selected."
        )

    # --------------------------------------------------
    # Final selected model
    # --------------------------------------------------

    best_model = MLPRegressor(
        input_dimension=input_dimension,
        hidden_dims=(
            best_overall_config[
                "hidden_dims"
            ]
        ),
        dropout=(
            best_overall_config[
                "dropout"
            ]
        ),
    ).to(
        device
    )

    best_model.load_state_dict(
        best_overall_state
    )

    train_predictions = predict(
        model=best_model,
        X=X_train,
        batch_size=args.batch_size,
        device=device,
    )

    validation_predictions = predict(
        model=best_model,
        X=X_validation,
        batch_size=args.batch_size,
        device=device,
    )

    metrics = {
        "train": calculate_metrics(
            y_true=y_train,
            y_pred=train_predictions,
        ),
        "validation": calculate_metrics(
            y_true=y_validation,
            y_pred=(
                validation_predictions
            ),
        ),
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
            test_df,
            embedding_matrix,
            sequence_to_index,
        )

        X_test_esm = (
            esm_scaler
            .transform(
                X_test_esm
            )
            .astype(
                np.float32
            )
        )

        X_test_kmer_sparse = (
            kmer_vectorizer.transform(
                test_df["sequence"]
            )
        )

        X_test_kmer = (
            kmer_svd
            .transform(
                X_test_kmer_sparse
            )
            .astype(
                np.float32
            )
        )

        X_test_kmer = (
            kmer_scaler
            .transform(
                X_test_kmer
            )
            .astype(
                np.float32
            )
        )

        X_test_numeric = (
            numeric_scaler
            .transform(
                test_df[
                    NUMERIC_PEPTIDE_FEATURES
                ]
            )
            .astype(
                np.float32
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

        X_test = np.concatenate(
            [
                X_test_esm,
                X_test_kmer,
                X_test_numeric,
                X_test_categorical,
            ],
            axis=1,
        ).astype(
            np.float32,
            copy=False,
        )

        metrics["test"] = (
            calculate_metrics(
                y_true=y_test,
                y_pred=predict(
                    model=best_model,
                    X=X_test,
                    batch_size=(
                        args.batch_size
                    ),
                    device=device,
                ),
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
        f"{kmer_range}"
    )

    print(
        f"  k-mer components: "
        f"{kmer_components}"
    )

    for key, value in (
        best_overall_config.items()
    ):
        print(
            f"  {key}: {value}"
        )

    print(
        f"  best_epoch: "
        f"{best_overall_epoch}"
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
        / args.mode
        / "esm_kmer_mlp"
        / args.context
    )

    if args.mode == "refine":
        output_dir /= f"config_{args.config_index}"

    if args.mode != "sweep":
        output_dir /= f"seed_{args.seed}"

    output_dir.mkdir(
        parents=True,
        exist_ok=False,
    )

    model_path = (
        output_dir
        / "model.pt"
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

    torch.save(
        {
            "state_dict": (
                best_model
                .state_dict()
            ),
            "input_dimension": (
                input_dimension
            ),
            "hidden_dims": (
                best_overall_config[
                    "hidden_dims"
                ]
            ),
            "dropout": (
                best_overall_config[
                    "dropout"
                ]
            ),
            "context": (
                args.context
            ),
            "kmer_size": (
                args.kmer_size
            ),
            "kmer_components": (
                kmer_components
            ),
        },
        model_path,
    )

    joblib.dump(
        {
            "esm_scaler": (
                esm_scaler
            ),
            "kmer_vectorizer": (
                kmer_vectorizer
            ),
            "kmer_svd": (
                kmer_svd
            ),
            "kmer_scaler": (
                kmer_scaler
            ),
            "numeric_scaler": (
                numeric_scaler
            ),
            "categorical_encoder": (
                encoder
            ),
            "numeric_columns": (
                NUMERIC_PEPTIDE_FEATURES
            ),
            "categorical_columns": (
                categorical_columns
            ),
            "embedding_file": str(
                args.embeddings
            ),
            "kmer_range": (
                kmer_range
            ),
            "kmer_components": (
                kmer_components
            ),
        },
        preprocessing_path,
    )

    results = {
        "model_id": "S12",
        "mode": args.mode,
        "seed": args.seed,
        "device": str(device),
        "torch_version": str(torch.__version__),
        "batch_size": args.batch_size,
        "max_epochs": args.max_epochs,
        "patience": args.patience,
        "embedding_dimension": embedding_dimension,
        "input_sha256": hashlib.sha256(
            args.input.read_bytes()
        ).hexdigest(),
        "embedding_sha256": hashlib.sha256(
            args.embeddings.read_bytes()
        ).hexdigest(),
        "script_sha256": hashlib.sha256(
            Path(__file__).read_bytes()
        ).hexdigest(),
        "test_evaluated": False,
        "model_type": (
            "frozen_esm2_mean_kmer_svd_mlp"
        ),
        "context": (
            args.context
        ),
        "target": (
            TARGET_COLUMN
        ),
        "embedding_file": str(
            args.embeddings
        ),
        "embedding_dimension": (
            embedding_dimension
        ),
        "kmer_range": list(
            kmer_range
        ),
        "kmer_vocabulary_size": (
            kmer_vocabulary_size
        ),
        "kmer_components": (
            kmer_components
        ),
        "kmer_explained_variance": (
            kmer_explained_variance
        ),
        "input_dimension": (
            input_dimension
        ),
        "best_configuration": (
            best_overall_config
        ),
        "best_epoch": (
            best_overall_epoch
        ),
        "configuration_search": (
            search_results
        ),
        "metrics": (
            metrics
        ),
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

    validation_predictions_df = (
        validation_df[
            [
                "dbaasp_id",
                "sequence",
                "ncbi_species_taxid",
                "peptide_group_id",
                TARGET_COLUMN,
            ]
        ]
        .copy()
    )

    validation_predictions_df[
        "prediction"
    ] = validation_predictions

    validation_predictions_df.to_csv(
        validation_predictions_path,
        index=False,
    )

    print("ESM_KMER_MLP_FIT: PASS")
    print("Saved:")

    print(
        f"  {model_path}"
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