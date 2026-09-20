import argparse
import contextlib
import gc
import itertools
import json
import subprocess
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
from scipy.sparse import csr_matrix, hstack, issparse
from scipy.stats import spearmanr
from sklearn.metrics import (
    mean_absolute_error,
    r2_score,
    root_mean_squared_error,
)
from torch import nn
from transformers import AutoModel, AutoTokenizer


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_ARTIFACT_ROOT = Path(
    "artifacts"
)

DEFAULT_CONFIG_ROOT = Path(
    "configs/model_selection"
)

DEFAULT_OUTPUT_DIR = Path(
    "artifacts/test_evaluation"
)

TARGET_COLUMN = "log10_mic_ug_ml"

CONTEXTS = [
    "none",
    "gram",
    "species",
]

AMINO_ACIDS = list(
    "ACDEFGHIKLMNPQRSTVWY"
)

CANDIDATE_ORDER = [
    "rf_species",
    "xgb_species",
    "frozen_esm_mlp_species",
    "frozen_esm_kmer_mlp_species",
    "finetuned_esm_end_to_end_species",
    "finetuned_esm_kmer_mlp_species",
]

PRIMARY_EQUAL_WEIGHT_ID = "E043"

PRIMARY_EQUAL_WEIGHT_MEMBERS = [
    "rf_species",
    "frozen_esm_mlp_species",
    "frozen_esm_kmer_mlp_species",
    "finetuned_esm_kmer_mlp_species",
]

ENSEMBLE_SIZES = [
    2,
    3,
    4,
]

FREEZE_FILES = [
    "exact_sequence_ensemble_definitions.json",
    "exact_sequence_primary_equal_weight_ensemble.json",
    "exact_sequence_primary_equal_weight_validation_metrics.json",
    "exact_sequence_ridge_stack.json",
    "exact_sequence_ridge_stack_validation_metrics.json",
]

PARITY_PREDICTION_TOLERANCE = 1e-5
PARITY_METRIC_TOLERANCE = 5e-5
END_TO_END_PARITY_TOLERANCE = 2e-3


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


class AttentionPooling(nn.Module):
    def __init__(
        self,
        hidden_dimension: int,
        attention_dimension: int,
    ) -> None:
        super().__init__()

        self.score_network = nn.Sequential(
            nn.Linear(
                hidden_dimension,
                attention_dimension,
            ),
            nn.Tanh(),
            nn.Linear(
                attention_dimension,
                1,
            ),
        )

    def forward(
        self,
        hidden_states: torch.Tensor,
        residue_mask: torch.Tensor,
    ) -> torch.Tensor:
        scores = (
            self.score_network(
                hidden_states
            )
            .squeeze(-1)
        )

        scores = scores.masked_fill(
            ~residue_mask,
            -1e4,
        )

        attention_weights = torch.softmax(
            scores,
            dim=1,
        )

        return torch.sum(
            hidden_states
            * attention_weights.unsqueeze(
                -1
            ),
            dim=1,
        )


class FineTunedESMRegressor(nn.Module):
    def __init__(
        self,
        model_name: str,
        auxiliary_dimension: int,
        unfreeze_last_n_layers: int,
        attention_dimension: int,
        auxiliary_hidden_dimension: int,
        hidden_dimensions: list[int],
        dropout: float,
    ) -> None:
        super().__init__()

        self.esm = AutoModel.from_pretrained(
            model_name
        )

        hidden_dimension = int(
            self.esm.config.hidden_size
        )

        self._configure_fine_tuning(
            unfreeze_last_n_layers
        )

        self.pooling = AttentionPooling(
            hidden_dimension=hidden_dimension,
            attention_dimension=attention_dimension,
        )

        self.peptide_normalization = nn.LayerNorm(
            hidden_dimension
        )

        self.auxiliary_network = nn.Sequential(
            nn.Linear(
                auxiliary_dimension,
                auxiliary_hidden_dimension,
            ),
            nn.GELU(),
            nn.Dropout(
                dropout
            ),
        )

        fusion_dimension = (
            hidden_dimension
            + auxiliary_hidden_dimension
        )

        layers = []
        previous_dimension = fusion_dimension

        for hidden_size in hidden_dimensions:
            layers.extend(
                [
                    nn.Linear(
                        previous_dimension,
                        hidden_size,
                    ),
                    nn.GELU(),
                    nn.Dropout(
                        dropout
                    ),
                ]
            )

            previous_dimension = hidden_size

        layers.append(
            nn.Linear(
                previous_dimension,
                1,
            )
        )

        self.regression_head = nn.Sequential(
            *layers
        )

    def _configure_fine_tuning(
        self,
        unfreeze_last_n_layers: int,
    ) -> None:
        for parameter in self.esm.parameters():
            parameter.requires_grad = False

        encoder_layers = self.esm.encoder.layer

        for layer in encoder_layers[
            -unfreeze_last_n_layers:
        ]:
            for parameter in layer.parameters():
                parameter.requires_grad = True

        if hasattr(
            self.esm.encoder,
            "emb_layer_norm_after",
        ):
            for parameter in (
                self.esm.encoder
                .emb_layer_norm_after
                .parameters()
            ):
                parameter.requires_grad = True

    def forward(
        self,
        input_ids: torch.Tensor,
        attention_mask: torch.Tensor,
        residue_mask: torch.Tensor,
        auxiliary_features: torch.Tensor,
    ) -> torch.Tensor:
        outputs = self.esm(
            input_ids=input_ids,
            attention_mask=attention_mask,
        )

        peptide_representation = self.pooling(
            hidden_states=outputs.last_hidden_state,
            residue_mask=residue_mask,
        )

        peptide_representation = (
            self.peptide_normalization(
                peptide_representation
            )
        )

        auxiliary_representation = (
            self.auxiliary_network(
                auxiliary_features
            )
        )

        combined = torch.cat(
            [
                peptide_representation,
                auxiliary_representation,
            ],
            dim=1,
        )

        return (
            self.regression_head(
                combined
            )
            .squeeze(-1)
        )


def require_file(
    path: Path,
) -> None:
    if not path.exists():
        raise FileNotFoundError(
            f"Required file not found: {path}"
        )


def load_json(
    path: Path,
):
    require_file(
        path
    )

    with path.open(
        "r",
        encoding="utf-8",
    ) as file:
        return json.load(
            file
        )


def calculate_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
) -> dict:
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


def dense_float32(
    values,
) -> np.ndarray:
    if issparse(
        values
    ):
        values = values.toarray()

    return np.asarray(
        values,
        dtype=np.float32,
    )


def resolve_path(
    value,
) -> Path:
    path = Path(
        value
    )

    require_file(
        path
    )

    return path


def load_embeddings(
    path: Path,
    cache: dict,
) -> tuple[
    np.ndarray,
    dict[str, int],
]:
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

        if (
            embeddings.ndim != 2
            or len(sequences)
            != embeddings.shape[0]
        ):
            raise ValueError(
                f"Invalid embedding artifact: {path}"
            )

        sequence_to_index = {
            sequence: index
            for index, sequence
            in enumerate(sequences)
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
    indices = (
        df["sequence"]
        .astype(str)
        .map(
            sequence_to_index
        )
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

        raise ValueError(
            f"{len(missing_sequences)} sequences "
            "have no cached embedding. "
            f"Examples: {missing_sequences[:5]}"
        )

    return embeddings[
        indices.to_numpy(
            dtype=np.int64
        )
    ]


def predict_mlp(
    model_path: Path,
    X: np.ndarray,
    batch_size: int,
) -> np.ndarray:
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
        hidden_dims=list(
            checkpoint[
                "hidden_dims"
            ]
        ),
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
            len(X),
            batch_size,
        ):
            end = min(
                start
                + batch_size,
                len(X),
            )

            batch = torch.from_numpy(
                X[
                    start:end
                ]
            )

            predictions.append(
                model(
                    batch
                )
                .cpu()
                .numpy()
            )

    del checkpoint
    del model

    gc.collect()

    return np.concatenate(
        predictions
    ).astype(
        float,
        copy=False,
    )


def evaluate_pipeline(
    artifact_path: Path,
    df: pd.DataFrame,
) -> np.ndarray:
    require_file(
        artifact_path
    )

    model = joblib.load(
        artifact_path
    )

    predictions = model.predict(
        df
    )

    del model

    gc.collect()

    return np.asarray(
        predictions,
        dtype=float,
    )


def evaluate_kmer_ridge(
    artifact_path: Path,
    df: pd.DataFrame,
) -> np.ndarray:
    artifact = joblib.load(
        artifact_path
    )

    X_kmer = (
        artifact[
            "vectorizer"
        ]
        .transform(
            df["sequence"]
            .astype(str)
        )
    )

    X_numeric = csr_matrix(
        artifact[
            "scaler"
        ]
        .transform(
            df[
                artifact[
                    "numeric_columns"
                ]
            ]
        )
    )

    X_categorical = (
        artifact[
            "encoder"
        ]
        .transform(
            df[
                artifact[
                    "categorical_columns"
                ]
            ]
        )
    )

    X = hstack(
        [
            X_kmer,
            X_numeric,
            X_categorical,
        ],
        format="csr",
    )

    predictions = (
        artifact[
            "model"
        ]
        .predict(
            X
        )
    )

    del artifact
    del X

    gc.collect()

    return np.asarray(
        predictions,
        dtype=float,
    )


def evaluate_esm_ridge(
    artifact_path: Path,
    df: pd.DataFrame,
    embedding_cache: dict,
) -> np.ndarray:
    artifact = joblib.load(
        artifact_path
    )

    (
        embeddings,
        sequence_to_index,
    ) = load_embeddings(
        resolve_path(
            artifact[
                "embedding_file"
            ]
        ),
        embedding_cache,
    )

    X_esm = get_embedding_rows(
        df,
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

    X_numeric = (
        artifact[
            "numeric_scaler"
        ]
        .transform(
            df[
                artifact[
                    "numeric_columns"
                ]
            ]
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_categorical = dense_float32(
        artifact[
            "categorical_encoder"
        ]
        .transform(
            prepare_categorical_frame(
                df,
                artifact[
                    "categorical_columns"
                ],
            )
        )
    )

    X = np.concatenate(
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
        artifact[
            "model"
        ]
        .predict(
            X
        )
    )

    del artifact
    del X

    gc.collect()

    return np.asarray(
        predictions,
        dtype=float,
    )


def evaluate_embedding_mlp(
    model_path: Path,
    preprocessing_path: Path,
    df: pd.DataFrame,
    embedding_cache: dict,
    batch_size: int,
    include_kmer: bool,
) -> np.ndarray:
    preprocessing = joblib.load(
        preprocessing_path
    )

    (
        embeddings,
        sequence_to_index,
    ) = load_embeddings(
        resolve_path(
            preprocessing[
                "embedding_file"
            ]
        ),
        embedding_cache,
    )

    X_esm = get_embedding_rows(
        df,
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

    blocks = [
        X_esm,
    ]

    if include_kmer:
        X_kmer_sparse = (
            preprocessing[
                "kmer_vectorizer"
            ]
            .transform(
                df[
                    "sequence"
                ]
                .astype(str)
            )
        )

        X_kmer = (
            preprocessing[
                "kmer_svd"
            ]
            .transform(
                X_kmer_sparse
            )
        )

        X_kmer = (
            preprocessing[
                "kmer_scaler"
            ]
            .transform(
                X_kmer
            )
            .astype(
                np.float32,
                copy=False,
            )
        )

        blocks.append(
            X_kmer
        )

    X_numeric = (
        preprocessing[
            "numeric_scaler"
        ]
        .transform(
            df[
                preprocessing[
                    "numeric_columns"
                ]
            ]
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_categorical = dense_float32(
        preprocessing[
            "categorical_encoder"
        ]
        .transform(
            prepare_categorical_frame(
                df,
                preprocessing[
                    "categorical_columns"
                ],
            )
        )
    )

    blocks.extend(
        [
            X_numeric,
            X_categorical,
        ]
    )

    X = np.concatenate(
        blocks,
        axis=1,
    ).astype(
        np.float32,
        copy=False,
    )

    predictions = predict_mlp(
        model_path=model_path,
        X=X,
        batch_size=batch_size,
    )

    del preprocessing
    del X

    gc.collect()

    return predictions


def evaluate_hybrid_kmer_ridge(
    artifact_path: Path,
    df: pd.DataFrame,
    embedding_cache: dict,
) -> np.ndarray:
    artifact = joblib.load(
        artifact_path
    )

    (
        embeddings,
        sequence_to_index,
    ) = load_embeddings(
        resolve_path(
            artifact[
                "embedding_file"
            ]
        ),
        embedding_cache,
    )

    X_esm = get_embedding_rows(
        df,
        embeddings,
        sequence_to_index,
    )

    X_esm = csr_matrix(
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

    X_kmer = (
        artifact[
            "vectorizer"
        ]
        .transform(
            df[
                "sequence"
            ]
            .astype(str)
        )
        .astype(
            np.float32
        )
    )

    X_numeric = csr_matrix(
        artifact[
            "numeric_scaler"
        ]
        .transform(
            df[
                artifact[
                    "numeric_columns"
                ]
            ]
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_categorical = (
        artifact[
            "categorical_encoder"
        ]
        .transform(
            prepare_categorical_frame(
                df,
                artifact[
                    "categorical_columns"
                ],
            )
        )
    )

    X = hstack(
        [
            X_esm,
            X_kmer,
            X_numeric,
            X_categorical,
        ],
        format="csr",
    )

    predictions = (
        artifact[
            "model"
        ]
        .predict(
            X
        )
    )

    del artifact
    del X

    gc.collect()

    return np.asarray(
        predictions,
        dtype=float,
    )


def evaluate_hybrid_rf(
    artifact_path: Path,
    df: pd.DataFrame,
    embedding_cache: dict,
) -> np.ndarray:
    artifact = joblib.load(
        artifact_path
    )

    (
        embeddings,
        sequence_to_index,
    ) = load_embeddings(
        resolve_path(
            artifact[
                "embedding_file"
            ]
        ),
        embedding_cache,
    )

    X_esm = csr_matrix(
        get_embedding_rows(
            df,
            embeddings,
            sequence_to_index,
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_numeric = csr_matrix(
        df[
            artifact[
                "numeric_features"
            ]
        ]
        .to_numpy(
            dtype=np.float32
        )
    )

    X_categorical = (
        artifact[
            "categorical_encoder"
        ]
        .transform(
            prepare_categorical_frame(
                df,
                artifact[
                    "categorical_columns"
                ],
            )
        )
    )

    blocks = [
        X_esm,
        X_numeric,
        X_categorical,
    ]

    if (
        artifact[
            "feature_set"
        ]
        == "esm_kmer"
    ):
        X_kmer_sparse = (
            artifact[
                "kmer_vectorizer"
            ]
            .transform(
                df[
                    "sequence"
                ]
                .astype(str)
            )
        )

        X_kmer = (
            artifact[
                "kmer_svd"
            ]
            .transform(
                X_kmer_sparse
            )
            .astype(
                np.float32,
                copy=False,
            )
        )

        blocks.insert(
            1,
            csr_matrix(
                X_kmer
            ),
        )

    X = hstack(
        blocks,
        format="csr",
        dtype=np.float32,
    )

    predictions = (
        artifact[
            "model"
        ]
        .predict(
            X
        )
    )

    del artifact
    del X

    gc.collect()

    return np.asarray(
        predictions,
        dtype=float,
    )


def evaluate_hybrid_xgboost(
    model_path: Path,
    preprocessing_path: Path,
    df: pd.DataFrame,
    embedding_cache: dict,
) -> np.ndarray:
    model = joblib.load(
        model_path
    )

    preprocessing = joblib.load(
        preprocessing_path
    )

    (
        embeddings,
        sequence_to_index,
    ) = load_embeddings(
        resolve_path(
            preprocessing[
                "embedding_file"
            ]
        ),
        embedding_cache,
    )

    X_esm = csr_matrix(
        get_embedding_rows(
            df,
            embeddings,
            sequence_to_index,
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_numeric = csr_matrix(
        df[
            preprocessing[
                "numeric_columns"
            ]
        ]
        .to_numpy(
            dtype=np.float32
        )
    )

    X_categorical = (
        preprocessing[
            "encoder"
        ]
        .transform(
            prepare_categorical_frame(
                df,
                preprocessing[
                    "categorical_columns"
                ],
            )
        )
    )

    blocks = [
        X_esm,
        X_numeric,
        X_categorical,
    ]

    if (
        preprocessing[
            "feature_set"
        ]
        == "esm_kmer"
    ):
        X_kmer_sparse = (
            preprocessing[
                "kmer_vectorizer"
            ]
            .transform(
                df[
                    "sequence"
                ]
                .astype(str)
            )
        )

        X_kmer = (
            preprocessing[
                "kmer_svd"
            ]
            .transform(
                X_kmer_sparse
            )
            .astype(
                np.float32,
                copy=False,
            )
        )

        # Important:
        # the XGBoost workflow appended k-mer features
        # after [ESM | numeric | categorical].
        blocks.append(
            csr_matrix(
                X_kmer
            )
        )

    X = hstack(
        blocks,
        format="csr",
        dtype=np.float32,
    )

    predictions = model.predict(
        X
    )

    del model
    del preprocessing
    del X

    gc.collect()

    return np.asarray(
        predictions,
        dtype=float,
    )


def load_trainable_state(
    model: nn.Module,
    state: dict,
) -> None:
    parameter_map = dict(
        model.named_parameters()
    )

    for name, tensor in state.items():
        if name not in parameter_map:
            raise KeyError(
                f"Unknown checkpoint parameter: {name}"
            )

        if (
            parameter_map[
                name
            ].shape
            != tensor.shape
        ):
            raise ValueError(
                f"Shape mismatch for {name}: "
                f"{parameter_map[name].shape} "
                f"!= {tensor.shape}"
            )

        parameter_map[
            name
        ].data.copy_(
            tensor.to(
                parameter_map[
                    name
                ].device
            )
        )


def prepare_saved_auxiliary_features(
    df: pd.DataFrame,
    preprocessing: dict,
) -> np.ndarray:
    X_numeric = (
        preprocessing[
            "numeric_scaler"
        ]
        .transform(
            df[
                preprocessing[
                    "numeric_columns"
                ]
            ]
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    X_categorical = dense_float32(
        preprocessing[
            "categorical_encoder"
        ]
        .transform(
            prepare_categorical_frame(
                df,
                preprocessing[
                    "categorical_columns"
                ],
            )
        )
    )

    return np.concatenate(
        [
            X_numeric,
            X_categorical,
        ],
        axis=1,
    ).astype(
        np.float32,
        copy=False,
    )


def evaluate_finetuned_end_to_end(
    model_path: Path,
    preprocessing_path: Path,
    df: pd.DataFrame,
    device: torch.device,
    batch_size: int,
    tokenizer_cache: dict,
) -> np.ndarray:
    checkpoint = torch.load(
        model_path,
        map_location="cpu",
        weights_only=False,
    )

    preprocessing = joblib.load(
        preprocessing_path
    )

    auxiliary_features = (
        prepare_saved_auxiliary_features(
            df,
            preprocessing,
        )
    )

    model_name = str(
        checkpoint[
            "model_name"
        ]
    )

    if model_name not in tokenizer_cache:
        tokenizer_cache[
            model_name
        ] = (
            AutoTokenizer
            .from_pretrained(
                model_name
            )
        )

    tokenizer = tokenizer_cache[
        model_name
    ]

    model = FineTunedESMRegressor(
        model_name=model_name,
        auxiliary_dimension=int(
            checkpoint[
                "auxiliary_dimension"
            ]
        ),
        unfreeze_last_n_layers=int(
            checkpoint[
                "unfreeze_last_n_layers"
            ]
        ),
        attention_dimension=int(
            checkpoint[
                "attention_dimension"
            ]
        ),
        auxiliary_hidden_dimension=int(
            checkpoint[
                "auxiliary_hidden_dimension"
            ]
        ),
        hidden_dimensions=list(
            checkpoint[
                "hidden_dimensions"
            ]
        ),
        dropout=float(
            checkpoint[
                "dropout"
            ]
        ),
    )

    load_trainable_state(
        model,
        checkpoint[
            "trainable_state_dict"
        ],
    )

    model.to(
        device
    )

    model.eval()

    sequences = (
        df["sequence"]
        .astype(str)
        .tolist()
    )

    predictions = []

    use_amp = (
        device.type
        == "cuda"
    )

    with torch.inference_mode():
        for start in range(
            0,
            len(df),
            batch_size,
        ):
            end = min(
                start
                + batch_size,
                len(df),
            )

            batch_sequences = sequences[
                start:end
            ]

            encoded = tokenizer(
                batch_sequences,
                padding=True,
                return_tensors="pt",
                return_special_tokens_mask=True,
            )

            attention_mask_bool = (
                encoded[
                    "attention_mask"
                ]
                .bool()
            )

            special_tokens_mask = (
                encoded[
                    "special_tokens_mask"
                ]
                .bool()
            )

            residue_mask = (
                attention_mask_bool
                & ~special_tokens_mask
            )

            expected_lengths = torch.tensor(
                [
                    len(sequence)
                    for sequence
                    in batch_sequences
                ],
                dtype=torch.long,
            )

            observed_lengths = (
                residue_mask
                .sum(dim=1)
                .cpu()
            )

            if not torch.equal(
                expected_lengths,
                observed_lengths,
            ):
                raise ValueError(
                    "Tokenizer residue count does "
                    "not match sequence length."
                )

            input_ids = (
                encoded[
                    "input_ids"
                ]
                .to(
                    device
                )
            )

            attention_mask = (
                encoded[
                    "attention_mask"
                ]
                .to(
                    device
                )
            )

            residue_mask = (
                residue_mask
                .to(
                    device
                )
            )

            batch_auxiliary = (
                torch.from_numpy(
                    auxiliary_features[
                        start:end
                    ]
                )
                .to(
                    device
                )
            )

            autocast_context = (
                torch.autocast(
                    device_type="cuda",
                    dtype=torch.float16,
                )
                if use_amp
                else contextlib.nullcontext()
            )

            with autocast_context:
                outputs = model(
                    input_ids=input_ids,
                    attention_mask=attention_mask,
                    residue_mask=residue_mask,
                    auxiliary_features=batch_auxiliary,
                )

            predictions.append(
                outputs
                .float()
                .cpu()
                .numpy()
            )

    predictions = np.concatenate(
        predictions
    )

    del checkpoint
    del preprocessing
    del auxiliary_features
    del model

    if device.type == "cuda":
        torch.cuda.empty_cache()

    gc.collect()

    return predictions.astype(
        float,
        copy=False,
    )


def build_equal_weight_definitions() -> list[dict]:
    definitions = []

    ensemble_index = 1

    for size in ENSEMBLE_SIZES:
        for members in itertools.combinations(
            CANDIDATE_ORDER,
            size,
        ):
            ensemble_id = (
                f"E{ensemble_index:03d}"
            )

            definitions.append(
                {
                    "ensemble_id": ensemble_id,
                    "size": int(
                        size
                    ),
                    "members": list(
                        members
                    ),
                    "weights": [
                        1.0
                        / size
                    ]
                    * size,
                    "primary_equal_weight": (
                        ensemble_id
                        == PRIMARY_EQUAL_WEIGHT_ID
                    ),
                }
            )

            ensemble_index += 1

    if len(
        definitions
    ) != 50:
        raise RuntimeError(
            "Expected exactly 50 predefined "
            "equal-weight ensembles."
        )

    return definitions


def verify_freeze_configuration(
    config_root: Path,
) -> None:
    for filename in FREEZE_FILES:
        require_file(
            config_root
            / filename
        )

    ensemble_definitions = load_json(
        config_root
        / "exact_sequence_ensemble_definitions.json"
    )

    primary_definition = load_json(
        config_root
        / "exact_sequence_primary_equal_weight_ensemble.json"
    )

    ridge_definition = load_json(
        config_root
        / "exact_sequence_ridge_stack.json"
    )

    ensemble_text = json.dumps(
        ensemble_definitions,
        sort_keys=True,
    )

    primary_text = json.dumps(
        primary_definition,
        sort_keys=True,
    )

    ridge_text = json.dumps(
        ridge_definition,
        sort_keys=True,
    )

    for token in [
        "E001",
        "E043",
        "E050",
        *CANDIDATE_ORDER,
    ]:
        if token not in ensemble_text:
            raise ValueError(
                "Frozen ensemble definition is "
                f"missing token: {token}"
            )

    if (
        PRIMARY_EQUAL_WEIGHT_ID
        not in primary_text
    ):
        raise ValueError(
            "Primary equal-weight freeze file "
            "does not contain E043."
        )

    for member in (
        PRIMARY_EQUAL_WEIGHT_MEMBERS
    ):
        if member not in primary_text:
            raise ValueError(
                "Primary equal-weight freeze file "
                f"is missing member: {member}"
            )

    for member in CANDIDATE_ORDER:
        if member not in ridge_text:
            raise ValueError(
                "Ridge stack freeze file is "
                f"missing member: {member}"
            )

    generated = (
        build_equal_weight_definitions()
    )

    primary_generated = [
        definition
        for definition
        in generated
        if definition[
            "ensemble_id"
        ]
        == PRIMARY_EQUAL_WEIGHT_ID
    ][0]

    if (
        primary_generated[
            "members"
        ]
        != PRIMARY_EQUAL_WEIGHT_MEMBERS
    ):
        raise RuntimeError(
            "Generated E043 members do not "
            "match the frozen primary definition."
        )


def required_artifact_paths(
    artifact_root: Path,
) -> list[Path]:
    paths = [
        artifact_root
        / "baseline_mean"
        / "model.json",
        artifact_root
        / "ridge_stacking_species"
        / "model.joblib",
    ]

    for context in CONTEXTS:
        for family in [
            "baseline_ridge",
            "baseline_kmer",
            "baseline_random_forest",
            "baseline_xgboost",
            "esm_ridge",
            "hybrid_esm_kmer_ridge",
        ]:
            paths.append(
                artifact_root
                / family
                / context
                / "model.joblib"
            )

        for family in [
            "esm_mlp",
            "hybrid_esm_kmer_mlp",
            "finetuned_esm_mlp",
            "finetuned_esm_kmer_mlp",
        ]:
            paths.extend(
                [
                    artifact_root
                    / family
                    / context
                    / "model.pt",
                    artifact_root
                    / family
                    / context
                    / "preprocessing.joblib",
                ]
            )

        paths.extend(
            [
                artifact_root
                / "esm_finetune_final_150m"
                / context
                / "model.pt",
                artifact_root
                / "esm_finetune_final_150m"
                / context
                / "preprocessing.joblib",
            ]
        )

        for feature_set in [
            "esm",
            "esm_kmer",
        ]:
            paths.append(
                artifact_root
                / "hybrid_esm_rf"
                / feature_set
                / context
                / "model.joblib"
            )

            for family in [
                "hybrid_esm_xgboost",
                "finetuned_esm_xgboost",
            ]:
                paths.extend(
                    [
                        artifact_root
                        / family
                        / feature_set
                        / context
                        / "model.joblib",
                        artifact_root
                        / family
                        / feature_set
                        / context
                        / "preprocessing.joblib",
                    ]
                )

    return paths


def run_static_preflight(
    artifact_root: Path,
    config_root: Path,
) -> None:
    print(
        "\nStatic preflight"
    )
    print(
        "================"
    )

    verify_freeze_configuration(
        config_root
    )

    required_paths = (
        required_artifact_paths(
            artifact_root
        )
    )

    missing = [
        path
        for path in required_paths
        if not path.exists()
    ]

    if missing:
        formatted = "\n".join(
            f"  {path}"
            for path in missing
        )

        raise FileNotFoundError(
            "Missing required artifacts:\n"
            f"{formatted}"
        )

    print(
        f"Required artifact files: "
        f"{len(required_paths)}"
    )
    print(
        "Frozen ensemble definitions: "
        "50"
    )
    print(
        "Primary equal-weight ensemble: "
        "E043"
    )
    print(
        "Learned ensemble: Ridge stack"
    )
    print(
        "Static preflight PASSED."
    )
    print(
        "No dataset split was loaded."
    )


def add_prediction(
    predictions: dict,
    metadata: dict,
    model_id: str,
    family: str,
    context: str,
    feature_set: str,
    values: np.ndarray,
    metrics_path: Path | None,
    validation_predictions_path: Path | None,
    parity_tolerance: float = PARITY_PREDICTION_TOLERANCE,
) -> None:
    values = np.asarray(
        values,
        dtype=float,
    )

    if not np.isfinite(
        values
    ).all():
        raise ValueError(
            f"Non-finite predictions from {model_id}."
        )

    predictions[
        model_id
    ] = values

    metadata[
        model_id
    ] = {
        "family": family,
        "context": context,
        "feature_set": feature_set,
        "metrics_path": (
            metrics_path
        ),
        "validation_predictions_path": (
            validation_predictions_path
        ),
        "parity_tolerance": float(
            parity_tolerance
        ),
    }


def evaluate_all_individual_models(
    df: pd.DataFrame,
    artifact_root: Path,
    device: torch.device,
    mlp_batch_size: int,
    esm_batch_size: int,
) -> tuple[
    dict[str, np.ndarray],
    dict[str, dict],
]:
    df = add_amino_acid_composition(
        df
    )

    predictions = {}
    metadata = {}

    embedding_cache = {}
    tokenizer_cache = {}

    mean_artifact = load_json(
        artifact_root
        / "baseline_mean"
        / "model.json"
    )

    mean_value = float(
        mean_artifact[
            "prediction_log10_mic_ug_ml"
        ]
    )

    add_prediction(
        predictions,
        metadata,
        model_id="mean_none",
        family="mean",
        context="none",
        feature_set="mean",
        values=np.full(
            len(df),
            mean_value,
            dtype=float,
        ),
        metrics_path=(
            artifact_root
            / "baseline_mean"
            / "metrics.json"
        ),
        validation_predictions_path=None,
    )

    for context in CONTEXTS:
        add_prediction(
            predictions,
            metadata,
            model_id=f"ridge_{context}",
            family="ridge",
            context=context,
            feature_set="descriptors",
            values=evaluate_pipeline(
                artifact_root
                / "baseline_ridge"
                / context
                / "model.joblib",
                df,
            ),
            metrics_path=(
                artifact_root
                / "baseline_ridge"
                / context
                / "metrics.json"
            ),
            validation_predictions_path=None,
        )

        add_prediction(
            predictions,
            metadata,
            model_id=f"kmer_ridge_{context}",
            family="kmer_ridge",
            context=context,
            feature_set="kmer",
            values=evaluate_kmer_ridge(
                artifact_root
                / "baseline_kmer"
                / context
                / "model.joblib",
                df,
            ),
            metrics_path=(
                artifact_root
                / "baseline_kmer"
                / context
                / "metrics.json"
            ),
            validation_predictions_path=None,
        )

        add_prediction(
            predictions,
            metadata,
            model_id=f"rf_{context}",
            family="random_forest",
            context=context,
            feature_set="descriptors",
            values=evaluate_pipeline(
                artifact_root
                / "baseline_random_forest"
                / context
                / "model.joblib",
                df,
            ),
            metrics_path=(
                artifact_root
                / "baseline_random_forest"
                / context
                / "metrics.json"
            ),
            validation_predictions_path=None,
        )

        add_prediction(
            predictions,
            metadata,
            model_id=f"xgb_{context}",
            family="xgboost",
            context=context,
            feature_set="descriptors",
            values=evaluate_pipeline(
                artifact_root
                / "baseline_xgboost"
                / context
                / "model.joblib",
                df,
            ),
            metrics_path=(
                artifact_root
                / "baseline_xgboost"
                / context
                / "metrics.json"
            ),
            validation_predictions_path=None,
        )

        add_prediction(
            predictions,
            metadata,
            model_id=f"frozen_esm_ridge_{context}",
            family="frozen_esm_ridge",
            context=context,
            feature_set="esm",
            values=evaluate_esm_ridge(
                artifact_root
                / "esm_ridge"
                / context
                / "model.joblib",
                df,
                embedding_cache,
            ),
            metrics_path=(
                artifact_root
                / "esm_ridge"
                / context
                / "metrics.json"
            ),
            validation_predictions_path=None,
        )

        add_prediction(
            predictions,
            metadata,
            model_id=f"frozen_esm_mlp_{context}",
            family="frozen_esm_mlp",
            context=context,
            feature_set="esm",
            values=evaluate_embedding_mlp(
                model_path=(
                    artifact_root
                    / "esm_mlp"
                    / context
                    / "model.pt"
                ),
                preprocessing_path=(
                    artifact_root
                    / "esm_mlp"
                    / context
                    / "preprocessing.joblib"
                ),
                df=df,
                embedding_cache=embedding_cache,
                batch_size=mlp_batch_size,
                include_kmer=False,
            ),
            metrics_path=(
                artifact_root
                / "esm_mlp"
                / context
                / "metrics.json"
            ),
            validation_predictions_path=None,
        )

        add_prediction(
            predictions,
            metadata,
            model_id=f"frozen_esm_kmer_ridge_{context}",
            family="frozen_esm_kmer_ridge",
            context=context,
            feature_set="esm_kmer",
            values=evaluate_hybrid_kmer_ridge(
                artifact_root
                / "hybrid_esm_kmer_ridge"
                / context
                / "model.joblib",
                df,
                embedding_cache,
            ),
            metrics_path=(
                artifact_root
                / "hybrid_esm_kmer_ridge"
                / context
                / "metrics.json"
            ),
            validation_predictions_path=(
                artifact_root
                / "hybrid_esm_kmer_ridge"
                / context
                / "validation_predictions.csv"
            ),
        )

        add_prediction(
            predictions,
            metadata,
            model_id=f"frozen_esm_kmer_mlp_{context}",
            family="frozen_esm_kmer_mlp",
            context=context,
            feature_set="esm_kmer",
            values=evaluate_embedding_mlp(
                model_path=(
                    artifact_root
                    / "hybrid_esm_kmer_mlp"
                    / context
                    / "model.pt"
                ),
                preprocessing_path=(
                    artifact_root
                    / "hybrid_esm_kmer_mlp"
                    / context
                    / "preprocessing.joblib"
                ),
                df=df,
                embedding_cache=embedding_cache,
                batch_size=mlp_batch_size,
                include_kmer=True,
            ),
            metrics_path=(
                artifact_root
                / "hybrid_esm_kmer_mlp"
                / context
                / "metrics.json"
            ),
            validation_predictions_path=(
                artifact_root
                / "hybrid_esm_kmer_mlp"
                / context
                / "validation_predictions.csv"
            ),
        )

        for feature_set in [
            "esm",
            "esm_kmer",
        ]:
            add_prediction(
                predictions,
                metadata,
                model_id=(
                    f"frozen_hybrid_rf_"
                    f"{feature_set}_{context}"
                ),
                family="frozen_hybrid_rf",
                context=context,
                feature_set=feature_set,
                values=evaluate_hybrid_rf(
                    artifact_root
                    / "hybrid_esm_rf"
                    / feature_set
                    / context
                    / "model.joblib",
                    df,
                    embedding_cache,
                ),
                metrics_path=(
                    artifact_root
                    / "hybrid_esm_rf"
                    / feature_set
                    / context
                    / "metrics.json"
                ),
                validation_predictions_path=(
                    artifact_root
                    / "hybrid_esm_rf"
                    / feature_set
                    / context
                    / "validation_predictions.csv"
                ),
            )

            add_prediction(
                predictions,
                metadata,
                model_id=(
                    f"frozen_hybrid_xgb_"
                    f"{feature_set}_{context}"
                ),
                family="frozen_hybrid_xgb",
                context=context,
                feature_set=feature_set,
                values=evaluate_hybrid_xgboost(
                    model_path=(
                        artifact_root
                        / "hybrid_esm_xgboost"
                        / feature_set
                        / context
                        / "model.joblib"
                    ),
                    preprocessing_path=(
                        artifact_root
                        / "hybrid_esm_xgboost"
                        / feature_set
                        / context
                        / "preprocessing.joblib"
                    ),
                    df=df,
                    embedding_cache=embedding_cache,
                ),
                metrics_path=(
                    artifact_root
                    / "hybrid_esm_xgboost"
                    / feature_set
                    / context
                    / "metrics.json"
                ),
                validation_predictions_path=(
                    artifact_root
                    / "hybrid_esm_xgboost"
                    / feature_set
                    / context
                    / "validation_predictions.csv"
                ),
            )

        add_prediction(
            predictions,
            metadata,
            model_id=(
                f"finetuned_esm_end_to_end_"
                f"{context}"
            ),
            family="finetuned_esm_end_to_end",
            context=context,
            feature_set="esm_attention_pool",
            values=evaluate_finetuned_end_to_end(
                model_path=(
                    artifact_root
                    / "esm_finetune_final_150m"
                    / context
                    / "model.pt"
                ),
                preprocessing_path=(
                    artifact_root
                    / "esm_finetune_final_150m"
                    / context
                    / "preprocessing.joblib"
                ),
                df=df,
                device=device,
                batch_size=esm_batch_size,
                tokenizer_cache=tokenizer_cache,
            ),
            metrics_path=(
                artifact_root
                / "esm_finetune_final_150m"
                / context
                / "metrics.json"
            ),
            validation_predictions_path=(
                artifact_root
                / "esm_finetune_final_150m"
                / context
                / "validation_predictions.csv"
            ),
            parity_tolerance=(
                END_TO_END_PARITY_TOLERANCE
            ),
        )

        add_prediction(
            predictions,
            metadata,
            model_id=(
                f"finetuned_esm_mlp_"
                f"{context}"
            ),
            family="finetuned_esm_mlp",
            context=context,
            feature_set="finetuned_esm_mean",
            values=evaluate_embedding_mlp(
                model_path=(
                    artifact_root
                    / "finetuned_esm_mlp"
                    / context
                    / "model.pt"
                ),
                preprocessing_path=(
                    artifact_root
                    / "finetuned_esm_mlp"
                    / context
                    / "preprocessing.joblib"
                ),
                df=df,
                embedding_cache=embedding_cache,
                batch_size=mlp_batch_size,
                include_kmer=False,
            ),
            metrics_path=(
                artifact_root
                / "finetuned_esm_mlp"
                / context
                / "metrics.json"
            ),
            validation_predictions_path=(
                artifact_root
                / "finetuned_esm_mlp"
                / context
                / "validation_predictions.csv"
            ),
        )

        add_prediction(
            predictions,
            metadata,
            model_id=(
                f"finetuned_esm_kmer_mlp_"
                f"{context}"
            ),
            family="finetuned_esm_kmer_mlp",
            context=context,
            feature_set="finetuned_esm_mean_kmer",
            values=evaluate_embedding_mlp(
                model_path=(
                    artifact_root
                    / "finetuned_esm_kmer_mlp"
                    / context
                    / "model.pt"
                ),
                preprocessing_path=(
                    artifact_root
                    / "finetuned_esm_kmer_mlp"
                    / context
                    / "preprocessing.joblib"
                ),
                df=df,
                embedding_cache=embedding_cache,
                batch_size=mlp_batch_size,
                include_kmer=True,
            ),
            metrics_path=(
                artifact_root
                / "finetuned_esm_kmer_mlp"
                / context
                / "metrics.json"
            ),
            validation_predictions_path=(
                artifact_root
                / "finetuned_esm_kmer_mlp"
                / context
                / "validation_predictions.csv"
            ),
        )

        for feature_set in [
            "esm",
            "esm_kmer",
        ]:
            add_prediction(
                predictions,
                metadata,
                model_id=(
                    f"finetuned_esm_xgb_"
                    f"{feature_set}_{context}"
                ),
                family="finetuned_esm_xgb",
                context=context,
                feature_set=feature_set,
                values=evaluate_hybrid_xgboost(
                    model_path=(
                        artifact_root
                        / "finetuned_esm_xgboost"
                        / feature_set
                        / context
                        / "model.joblib"
                    ),
                    preprocessing_path=(
                        artifact_root
                        / "finetuned_esm_xgboost"
                        / feature_set
                        / context
                        / "preprocessing.joblib"
                    ),
                    df=df,
                    embedding_cache=embedding_cache,
                ),
                metrics_path=(
                    artifact_root
                    / "finetuned_esm_xgboost"
                    / feature_set
                    / context
                    / "metrics.json"
                ),
                validation_predictions_path=(
                    artifact_root
                    / "finetuned_esm_xgboost"
                    / feature_set
                    / context
                    / "validation_predictions.csv"
                ),
            )

    return (
        predictions,
        metadata,
    )


def extract_validation_metrics(
    document: dict,
) -> dict | None:
    if (
        "metrics"
        in document
        and isinstance(
            document[
                "metrics"
            ],
            dict,
        )
        and "validation"
        in document[
            "metrics"
        ]
    ):
        return document[
            "metrics"
        ][
            "validation"
        ]

    if (
        "validation"
        in document
        and isinstance(
            document[
                "validation"
            ],
            dict,
        )
    ):
        return document[
            "validation"
        ]

    return None


def compare_saved_prediction_file(
    model_id: str,
    reconstructed: np.ndarray,
    validation_df: pd.DataFrame,
    prediction_path: Path,
    tolerance: float,
) -> dict:
    saved = pd.read_csv(
        prediction_path,
        low_memory=False,
    )

    if (
        len(saved)
        != len(validation_df)
    ):
        raise ValueError(
            f"{model_id}: saved validation "
            "prediction row count differs."
        )

    if (
        "sequence"
        in saved.columns
        and not (
            saved["sequence"]
            .astype(str)
            .to_numpy()
            == validation_df[
                "sequence"
            ]
            .astype(str)
            .to_numpy()
        ).all()
    ):
        raise ValueError(
            f"{model_id}: validation row "
            "order does not match saved predictions."
        )

    target_column = None

    for candidate in (
        TARGET_COLUMN,
        "y_true",
    ):
        if candidate in saved.columns:
            target_column = candidate
            break

    if (
        target_column is not None
        and not np.allclose(
            saved[
                target_column
            ].to_numpy(
                dtype=float
            ),
            validation_df[
                TARGET_COLUMN
            ].to_numpy(
                dtype=float
            ),
            atol=1e-8,
            rtol=0.0,
        )
    ):
        raise ValueError(
            f"{model_id}: validation targets "
            "do not match saved predictions."
        )

    prediction_column = None

    for candidate in (
        "prediction",
        "y_pred",
    ):
        if candidate in saved.columns:
            prediction_column = candidate
            break

    if prediction_column is None:
        raise ValueError(
            f"{prediction_path} has no supported "
            "prediction column. Expected one of: "
            "'prediction', 'y_pred'."
        )

    expected = saved[
        prediction_column
    ].to_numpy(
        dtype=float
    )

    absolute_difference = np.abs(
        reconstructed
        - expected
    )

    max_difference = float(
        absolute_difference.max()
    )

    mean_difference = float(
        absolute_difference.mean()
    )

    passed = (
        max_difference
        <= tolerance
    )

    return {
        "model_id": model_id,
        "check_type": "saved_predictions",
        "reference_prediction_column": (
            prediction_column
        ),
        "reference_target_column": (
            target_column
        ),
        "tolerance": float(
            tolerance
        ),
        "max_abs_difference": (
            max_difference
        ),
        "mean_abs_difference": (
            mean_difference
        ),
        "passed": bool(
            passed
        ),
    }


def compare_saved_metrics(
    model_id: str,
    reconstructed: np.ndarray,
    validation_df: pd.DataFrame,
    metrics_path: Path,
) -> dict:
    document = load_json(
        metrics_path
    )

    expected = extract_validation_metrics(
        document
    )

    if expected is None:
        raise ValueError(
            f"{model_id}: cannot find saved "
            "validation metrics in {metrics_path}."
        )

    observed = calculate_metrics(
        validation_df[
            TARGET_COLUMN
        ]
        .to_numpy(
            dtype=float
        ),
        reconstructed,
    )

    differences = {}

    for metric_name in [
        "mae",
        "rmse",
        "r2",
        "spearman",
    ]:
        expected_value = expected.get(
            metric_name
        )

        observed_value = observed.get(
            metric_name
        )

        if (
            expected_value is None
            and observed_value is None
        ):
            differences[
                metric_name
            ] = 0.0
            continue

        if (
            expected_value is None
            or observed_value is None
        ):
            differences[
                metric_name
            ] = float(
                "inf"
            )
            continue

        differences[
            metric_name
        ] = float(
            abs(
                float(
                    observed_value
                )
                - float(
                    expected_value
                )
            )
        )

    max_difference = max(
        differences.values()
    )

    passed = (
        max_difference
        <= PARITY_METRIC_TOLERANCE
    )

    return {
        "model_id": model_id,
        "check_type": "saved_metrics",
        "tolerance": float(
            PARITY_METRIC_TOLERANCE
        ),
        "max_abs_difference": float(
            max_difference
        ),
        "metric_differences": (
            differences
        ),
        "passed": bool(
            passed
        ),
    }


def candidate_predictions_from_individuals(
    individual_predictions: dict[
        str,
        np.ndarray,
    ],
) -> dict[str, np.ndarray]:
    mapping = {
        "rf_species": (
            "rf_species"
        ),
        "xgb_species": (
            "xgb_species"
        ),
        "frozen_esm_mlp_species": (
            "frozen_esm_mlp_species"
        ),
        "frozen_esm_kmer_mlp_species": (
            "frozen_esm_kmer_mlp_species"
        ),
        "finetuned_esm_end_to_end_species": (
            "finetuned_esm_end_to_end_species"
        ),
        "finetuned_esm_kmer_mlp_species": (
            "finetuned_esm_kmer_mlp_species"
        ),
    }

    return {
        candidate_name: (
            individual_predictions[
                model_id
            ]
        )
        for (
            candidate_name,
            model_id,
        ) in mapping.items()
    }


def compare_primary_equal_weight_validation(
    candidate_predictions: dict,
    validation_df: pd.DataFrame,
    config_root: Path,
) -> dict:
    prediction = np.mean(
        np.column_stack(
            [
                candidate_predictions[
                    member
                ]
                for member
                in PRIMARY_EQUAL_WEIGHT_MEMBERS
            ]
        ),
        axis=1,
    )

    observed = calculate_metrics(
        validation_df[
            TARGET_COLUMN
        ]
        .to_numpy(
            dtype=float
        ),
        prediction,
    )

    document = load_json(
        config_root
        / "exact_sequence_primary_equal_weight_validation_metrics.json"
    )

    candidates = []

    if isinstance(
        document,
        dict,
    ):
        candidates.append(
            document
        )

        for key in [
            "metrics",
            "validation",
            "validation_metrics",
        ]:
            if (
                key
                in document
                and isinstance(
                    document[
                        key
                    ],
                    dict,
                )
            ):
                candidates.append(
                    document[
                        key
                    ]
                )

    expected = None

    for candidate in candidates:
        if (
            "mae"
            in candidate
            and "rmse"
            in candidate
        ):
            expected = candidate
            break

    if expected is None:
        raise ValueError(
            "Could not locate frozen E043 "
            "validation metrics."
        )

    differences = {}

    for metric_name in [
        "mae",
        "rmse",
        "r2",
        "spearman",
    ]:
        differences[
            metric_name
        ] = float(
            abs(
                observed[
                    metric_name
                ]
                - float(
                    expected[
                        metric_name
                    ]
                )
            )
        )

    max_difference = max(
        differences.values()
    )

    return {
        "model_id": (
            PRIMARY_EQUAL_WEIGHT_ID
        ),
        "check_type": (
            "frozen_primary_equal_weight_metrics"
        ),
        "tolerance": float(
            PARITY_METRIC_TOLERANCE
        ),
        "max_abs_difference": float(
            max_difference
        ),
        "metric_differences": (
            differences
        ),
        "passed": bool(
            max_difference
            <= PARITY_METRIC_TOLERANCE
        ),
    }


def verify_ridge_stack_artifact(
    artifact_root: Path,
) -> dict:
    artifact = joblib.load(
        artifact_root
        / "ridge_stacking_species"
        / "model.joblib"
    )

    names = list(
        artifact[
            "meta_feature_names"
        ]
    )

    alpha = float(
        artifact[
            "selected_alpha"
        ]
    )

    passed = (
        names
        == CANDIDATE_ORDER
        and np.isclose(
            alpha,
            10.0,
        )
    )

    return {
        "model_id": (
            "ridge_stack_species"
        ),
        "check_type": (
            "ridge_stack_freeze"
        ),
        "selected_alpha": alpha,
        "meta_feature_names": names,
        "passed": bool(
            passed
        ),
    }


def load_validation_split(
    input_path: Path,
) -> pd.DataFrame:
    df = pd.read_csv(
        input_path,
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

    return validation_df


def run_validation_parity(
    input_path: Path,
    artifact_root: Path,
    config_root: Path,
    output_dir: Path,
    device: torch.device,
    mlp_batch_size: int,
    esm_batch_size: int,
) -> dict:
    print(
        "\nValidation parity gate"
    )
    print(
        "======================"
    )
    print(
        "The held-out test split is not "
        "predicted or scored in this stage."
    )

    validation_df = load_validation_split(
        input_path
    )

    (
        individual_predictions,
        metadata,
    ) = evaluate_all_individual_models(
        df=validation_df,
        artifact_root=artifact_root,
        device=device,
        mlp_batch_size=mlp_batch_size,
        esm_batch_size=esm_batch_size,
    )

    checks = []

    for model_id, values in (
        individual_predictions.items()
    ):
        model_metadata = metadata[
            model_id
        ]

        prediction_path = (
            model_metadata[
                "validation_predictions_path"
            ]
        )

        if (
            prediction_path
            is not None
            and prediction_path.exists()
        ):
            check = (
                compare_saved_prediction_file(
                    model_id=model_id,
                    reconstructed=values,
                    validation_df=validation_df,
                    prediction_path=prediction_path,
                    tolerance=(
                        model_metadata[
                            "parity_tolerance"
                        ]
                    ),
                )
            )

        else:
            metrics_path = (
                model_metadata[
                    "metrics_path"
                ]
            )

            if (
                metrics_path
                is None
                or not metrics_path.exists()
            ):
                raise FileNotFoundError(
                    f"No validation reference "
                    f"available for {model_id}."
                )

            check = compare_saved_metrics(
                model_id=model_id,
                reconstructed=values,
                validation_df=validation_df,
                metrics_path=metrics_path,
            )

        checks.append(
            check
        )

        status = (
            "PASS"
            if check[
                "passed"
            ]
            else "FAIL"
        )

        print(
            f"{status:4s}  "
            f"{model_id:45s}  "
            f"max_diff="
            f"{check['max_abs_difference']:.6g}"
        )

    candidate_predictions = (
        candidate_predictions_from_individuals(
            individual_predictions
        )
    )

    ensemble_check = (
        compare_primary_equal_weight_validation(
            candidate_predictions=(
                candidate_predictions
            ),
            validation_df=validation_df,
            config_root=config_root,
        )
    )

    checks.append(
        ensemble_check
    )

    print(
        (
            "PASS"
            if ensemble_check[
                "passed"
            ]
            else "FAIL"
        )
        + "  "
        + f"{PRIMARY_EQUAL_WEIGHT_ID:45s}  "
        + "max_diff="
        + (
            f"{ensemble_check['max_abs_difference']:.6g}"
        )
    )

    ridge_check = (
        verify_ridge_stack_artifact(
            artifact_root
        )
    )

    checks.append(
        ridge_check
    )

    print(
        (
            "PASS"
            if ridge_check[
                "passed"
            ]
            else "FAIL"
        )
        + "  "
        + "ridge_stack_species"
    )

    passed = all(
        check[
            "passed"
        ]
        for check in checks
    )

    report = {
        "validation_rows": int(
            len(validation_df)
        ),
        "unique_validation_sequences": int(
            validation_df[
                "sequence"
            ]
            .nunique()
        ),
        "test_predictions_generated": False,
        "test_metrics_computed": False,
        "device": str(
            device
        ),
        "passed": bool(
            passed
        ),
        "checks": checks,
    }

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    report_path = (
        output_dir
        / "validation_parity_report.json"
    )

    with report_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            report,
            file,
            indent=2,
            allow_nan=False,
        )

    if not passed:
        raise RuntimeError(
            "Validation parity FAILED. "
            "The held-out test must remain closed."
        )

    print(
        "\nValidation parity PASSED."
    )
    print(
        f"Report: {report_path}"
    )

    return report


def compute_equal_weight_ensembles(
    candidate_predictions: dict,
) -> dict[str, np.ndarray]:
    output = {}

    for definition in (
        build_equal_weight_definitions()
    ):
        output[
            definition[
                "ensemble_id"
            ]
        ] = np.mean(
            np.column_stack(
                [
                    candidate_predictions[
                        member
                    ]
                    for member
                    in definition[
                        "members"
                    ]
                ]
            ),
            axis=1,
        )

    return output


def compute_ridge_stack(
    candidate_predictions: dict,
    artifact_root: Path,
) -> np.ndarray:
    artifact = joblib.load(
        artifact_root
        / "ridge_stacking_species"
        / "model.joblib"
    )

    feature_names = list(
        artifact[
            "meta_feature_names"
        ]
    )

    if (
        feature_names
        != CANDIDATE_ORDER
    ):
        raise ValueError(
            "Ridge stack meta-feature order "
            "differs from the frozen definition."
        )

    if not np.isclose(
        float(
            artifact[
                "selected_alpha"
            ]
        ),
        10.0,
    ):
        raise ValueError(
            "Ridge stack alpha differs from "
            "the frozen alpha=10."
        )

    X = np.column_stack(
        [
            candidate_predictions[
                name
            ]
            for name
            in feature_names
        ]
    )

    return np.asarray(
        artifact[
            "model"
        ]
        .predict(
            X
        ),
        dtype=float,
    )


def get_git_commit() -> str | None:
    try:
        completed = subprocess.run(
            [
                "git",
                "rev-parse",
                "HEAD",
            ],
            check=True,
            capture_output=True,
            text=True,
        )

        return (
            completed.stdout
            .strip()
        )

    except Exception:
        return None


def load_test_split(
    input_path: Path,
) -> pd.DataFrame:
    df = pd.read_csv(
        input_path,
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

    return test_df


def run_final_test(
    input_path: Path,
    artifact_root: Path,
    config_root: Path,
    output_dir: Path,
    device: torch.device,
    mlp_batch_size: int,
    esm_batch_size: int,
) -> None:
    # Mandatory gate immediately before the test.
    run_validation_parity(
        input_path=input_path,
        artifact_root=artifact_root,
        config_root=config_root,
        output_dir=output_dir,
        device=device,
        mlp_batch_size=mlp_batch_size,
        esm_batch_size=esm_batch_size,
    )

    print(
        "\nValidation gate passed."
    )
    print(
        "Opening the held-out exact-sequence "
        "test split for the final evaluation."
    )

    test_df = load_test_split(
        input_path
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
        f"Test rows: "
        f"{len(test_df):,}"
    )
    print(
        "Unique test sequences: "
        f"{test_df['sequence'].nunique():,}"
    )

    (
        individual_predictions,
        individual_metadata,
    ) = evaluate_all_individual_models(
        df=test_df,
        artifact_root=artifact_root,
        device=device,
        mlp_batch_size=mlp_batch_size,
        esm_batch_size=esm_batch_size,
    )

    candidate_predictions = (
        candidate_predictions_from_individuals(
            individual_predictions
        )
    )

    equal_weight_predictions = (
        compute_equal_weight_ensembles(
            candidate_predictions
        )
    )

    ridge_prediction = (
        compute_ridge_stack(
            candidate_predictions=(
                candidate_predictions
            ),
            artifact_root=artifact_root,
        )
    )

    results = []

    identifier_columns = [
        column
        for column in [
            "dbaasp_id",
            "sequence",
            "ncbi_species",
            "ncbi_species_taxid",
            "gram_stain",
            TARGET_COLUMN,
        ]
        if column in test_df.columns
    ]

    predictions_df = (
        test_df[
            identifier_columns
        ]
        .copy()
    )

    for model_id, prediction in (
        individual_predictions.items()
    ):
        model_metadata = (
            individual_metadata[
                model_id
            ]
        )

        metrics = calculate_metrics(
            y_true,
            prediction,
        )

        results.append(
            {
                "result_type": (
                    "individual_model"
                ),
                "model_id": model_id,
                "family": (
                    model_metadata[
                        "family"
                    ]
                ),
                "context": (
                    model_metadata[
                        "context"
                    ]
                ),
                "feature_set": (
                    model_metadata[
                        "feature_set"
                    ]
                ),
                "primary_equal_weight": False,
                "predefined_before_test": True,
                **metrics,
            }
        )

        predictions_df[
            model_id
        ] = prediction

    ensemble_definitions = (
        build_equal_weight_definitions()
    )

    definition_lookup = {
        definition[
            "ensemble_id"
        ]: definition
        for definition
        in ensemble_definitions
    }

    for ensemble_id, prediction in (
        equal_weight_predictions.items()
    ):
        definition = (
            definition_lookup[
                ensemble_id
            ]
        )

        metrics = calculate_metrics(
            y_true,
            prediction,
        )

        results.append(
            {
                "result_type": (
                    "equal_weight_ensemble"
                ),
                "model_id": (
                    ensemble_id
                ),
                "family": (
                    "equal_weight_ensemble"
                ),
                "context": (
                    "species"
                ),
                "feature_set": (
                    "|".join(
                        definition[
                            "members"
                        ]
                    )
                ),
                "primary_equal_weight": bool(
                    definition[
                        "primary_equal_weight"
                    ]
                ),
                "predefined_before_test": True,
                **metrics,
            }
        )

        predictions_df[
            ensemble_id
        ] = prediction

    ridge_metrics = calculate_metrics(
        y_true,
        ridge_prediction,
    )

    results.append(
        {
            "result_type": (
                "learned_ensemble"
            ),
            "model_id": (
                "ridge_stack_species"
            ),
            "family": (
                "ridge_stacking"
            ),
            "context": (
                "species"
            ),
            "feature_set": (
                "|".join(
                    CANDIDATE_ORDER
                )
            ),
            "primary_equal_weight": False,
            "predefined_before_test": True,
            **ridge_metrics,
        }
    )

    predictions_df[
        "ridge_stack_species"
    ] = ridge_prediction

    metrics_df = pd.DataFrame(
        results
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    metrics_csv_path = (
        output_dir
        / "exact_sequence_test_metrics.csv"
    )

    metrics_json_path = (
        output_dir
        / "exact_sequence_test_metrics.json"
    )

    predictions_path = (
        output_dir
        / "exact_sequence_test_predictions.csv"
    )

    ensemble_metrics_path = (
        output_dir
        / "equal_weight_ensemble_test_metrics.csv"
    )

    manifest_path = (
        output_dir
        / "final_test_run_manifest.json"
    )

    metrics_df.to_csv(
        metrics_csv_path,
        index=False,
    )

    predictions_df.to_csv(
        predictions_path,
        index=False,
    )

    (
        metrics_df.loc[
            metrics_df[
                "result_type"
            ]
            == "equal_weight_ensemble"
        ]
        .to_csv(
            ensemble_metrics_path,
            index=False,
        )
    )

    with metrics_json_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            json.loads(
                metrics_df.to_json(
                    orient="records"
                )
            ),
            file,
            indent=2,
            allow_nan=False,
        )

    primary_metrics = (
        metrics_df.loc[
            metrics_df[
                "model_id"
            ]
            == PRIMARY_EQUAL_WEIGHT_ID
        ]
        .iloc[0]
        .to_dict()
    )

    ridge_metrics_record = (
        metrics_df.loc[
            metrics_df[
                "model_id"
            ]
            == "ridge_stack_species"
        ]
        .iloc[0]
        .to_dict()
    )

    manifest = {
        "evaluation": (
            "final_exact_sequence_test"
        ),
        "test_opened": True,
        "development_frozen_before_test": True,
        "git_commit_at_evaluation": (
            get_git_commit()
        ),
        "primary_equal_weight_ensemble": (
            PRIMARY_EQUAL_WEIGHT_ID
        ),
        "primary_equal_weight_members": (
            PRIMARY_EQUAL_WEIGHT_MEMBERS
        ),
        "ridge_stack_alpha": 10.0,
        "ridge_stack_meta_features": (
            CANDIDATE_ORDER
        ),
        "n_individual_models": int(
            sum(
                metrics_df[
                    "result_type"
                ]
                == "individual_model"
            )
        ),
        "n_equal_weight_ensembles": 50,
        "n_learned_ensembles": 1,
        "test_rows": int(
            len(test_df)
        ),
        "unique_test_sequences": int(
            test_df[
                "sequence"
            ]
            .nunique()
        ),
        "primary_equal_weight_test_metrics": (
            primary_metrics
        ),
        "ridge_stack_test_metrics": (
            ridge_metrics_record
        ),
        "selection_after_test": False,
        "note": (
            "All reported models and ensemble "
            "definitions were fixed before the "
            "held-out test was opened. Test results "
            "must not be used to redesign or reselect "
            "the models."
        ),
    }

    with manifest_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            manifest,
            file,
            indent=2,
            allow_nan=False,
        )

    print(
        "\nPredefined primary results"
    )
    print(
        "--------------------------"
    )

    for model_id in [
        PRIMARY_EQUAL_WEIGHT_ID,
        "ridge_stack_species",
    ]:
        row = (
            metrics_df.loc[
                metrics_df[
                    "model_id"
                ]
                == model_id
            ]
            .iloc[0]
        )

        print(
            f"{model_id:24s} | "
            f"MAE {row['mae']:.6f} | "
            f"RMSE {row['rmse']:.6f} | "
            f"R2 {row['r2']:.6f} | "
            f"Spearman {row['spearman']:.6f}"
        )

    print(
        "\nSaved:"
    )

    for path in [
        metrics_csv_path,
        metrics_json_path,
        predictions_path,
        ensemble_metrics_path,
        manifest_path,
        output_dir
        / "validation_parity_report.json",
    ]:
        print(
            f"  {path}"
        )

    print(
        "\nIMPORTANT: The held-out test is now "
        "open and final. Do not change model "
        "definitions, weights, hyperparameters, "
        "or ensemble selection based on these "
        "results."
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Frozen exact-sequence AMP MIC "
            "benchmark evaluator with validation "
            "parity gate and final held-out test."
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
        "--config-root",
        type=Path,
        default=DEFAULT_CONFIG_ROOT,
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
    )

    parser.add_argument(
        "--device",
        choices=[
            "auto",
            "cpu",
            "cuda",
        ],
        default="auto",
    )

    parser.add_argument(
        "--mlp-batch-size",
        type=int,
        default=1024,
    )

    parser.add_argument(
        "--esm-batch-size",
        type=int,
        default=32,
    )

    mode_group = (
        parser.add_mutually_exclusive_group(
            required=True
        )
    )

    mode_group.add_argument(
        "--preflight-only",
        action="store_true",
        help=(
            "Check frozen configs and required "
            "artifact paths. Does not load the "
            "dataset."
        ),
    )

    mode_group.add_argument(
        "--validation-parity-only",
        action="store_true",
        help=(
            "Reconstruct validation predictions "
            "and compare them with saved validation "
            "references. No test predictions or "
            "test metrics are generated."
        ),
    )

    mode_group.add_argument(
        "--run-final-test",
        action="store_true",
        help=(
            "Run the mandatory validation parity "
            "gate and, only if it passes, perform "
            "the single final held-out test."
        ),
    )

    args = parser.parse_args()

    run_static_preflight(
        artifact_root=(
            args.artifact_root
        ),
        config_root=(
            args.config_root
        ),
    )

    if args.preflight_only:
        return

    if args.device == "cuda":
        if not torch.cuda.is_available():
            raise RuntimeError(
                "CUDA was explicitly requested "
                "but no CUDA device is available."
            )

        device = torch.device(
            "cuda"
        )

    elif args.device == "cpu":
        device = torch.device(
            "cpu"
        )

    else:
        device = torch.device(
            "cuda"
            if torch.cuda.is_available()
            else "cpu"
        )

    print(
        f"\nInference device: {device}"
    )

    if args.validation_parity_only:
        run_validation_parity(
            input_path=args.input,
            artifact_root=(
                args.artifact_root
            ),
            config_root=(
                args.config_root
            ),
            output_dir=args.output_dir,
            device=device,
            mlp_batch_size=(
                args.mlp_batch_size
            ),
            esm_batch_size=(
                args.esm_batch_size
            ),
        )

        return

    run_final_test(
        input_path=args.input,
        artifact_root=args.artifact_root,
        config_root=args.config_root,
        output_dir=args.output_dir,
        device=device,
        mlp_batch_size=(
            args.mlp_batch_size
        ),
        esm_batch_size=(
            args.esm_batch_size
        ),
    )


if __name__ == "__main__":
    main()
