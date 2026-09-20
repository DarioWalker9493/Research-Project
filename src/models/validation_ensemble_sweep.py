import argparse
import itertools
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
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

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/validation_ensemble_sweep"
)

SELECTED_OUTPUT_ROOT = Path(
    "artifacts/selected_ensemble"
)

TARGET_COLUMN = "log10_mic_ug_ml"

AMINO_ACIDS = list(
    "ACDEFGHIKLMNPQRSTVWY"
)

IDENTIFIER_COLUMNS = [
    "dbaasp_id",
    "sequence",
    "ncbi_species",
    "ncbi_species_taxid",
    "gram_stain",
]

PREDICTION_COLUMN_CANDIDATES = [
    "prediction",
    "predicted_log10_mic_ug_ml",
    "prediction_log10_mic_ug_ml",
    "y_pred",
]


# --------------------------------------------------
# Candidate pool fixed before ensemble sweep
# --------------------------------------------------

MODEL_DEFINITIONS = {
    "rf_species": {
        "source_type": "sklearn_pipeline",
        "model_path": (
            "artifacts/baseline_random_forest/"
            "species/model.joblib"
        ),
    },
    "xgb_species": {
        "source_type": "sklearn_pipeline",
        "model_path": (
            "artifacts/baseline_xgboost/"
            "species/model.joblib"
        ),
    },
    "frozen_esm_mlp_species": {
        "source_type": "esm_mlp_artifact",
        "model_path": (
            "artifacts/esm_mlp/"
            "species/model.pt"
        ),
        "preprocessing_path": (
            "artifacts/esm_mlp/"
            "species/preprocessing.joblib"
        ),
    },
    "frozen_esm_kmer_mlp_species": {
        "source_type": "saved_predictions",
        "prediction_path": (
            "artifacts/hybrid_esm_kmer_mlp/"
            "species/validation_predictions.csv"
        ),
        "model_path": (
            "artifacts/hybrid_esm_kmer_mlp/"
            "species/model.pt"
        ),
        "preprocessing_path": (
            "artifacts/hybrid_esm_kmer_mlp/"
            "species/preprocessing.joblib"
        ),
    },
    "finetuned_esm_end_to_end_species": {
        "source_type": "saved_predictions",
        "prediction_path": (
            "artifacts/esm_finetune_final_150m/"
            "species/validation_predictions.csv"
        ),
        "model_path": (
            "artifacts/esm_finetune_final_150m/"
            "species/model.pt"
        ),
        "preprocessing_path": (
            "artifacts/esm_finetune_final_150m/"
            "species/preprocessing.joblib"
        ),
    },
    "finetuned_esm_kmer_mlp_species": {
        "source_type": "saved_predictions",
        "prediction_path": (
            "artifacts/finetuned_esm_kmer_mlp/"
            "species/validation_predictions.csv"
        ),
        "model_path": (
            "artifacts/finetuned_esm_kmer_mlp/"
            "species/model.pt"
        ),
        "preprocessing_path": (
            "artifacts/finetuned_esm_kmer_mlp/"
            "species/preprocessing.joblib"
        ),
    },
}

CANDIDATE_ORDER = list(
    MODEL_DEFINITIONS.keys()
)

ENSEMBLE_SIZES = [
    2,
    3,
    4,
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


def add_amino_acid_composition(
    df: pd.DataFrame,
) -> pd.DataFrame:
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
            .astype(str)
            .unique()
        )

        raise ValueError(
            "Missing ESM embeddings for "
            f"{len(missing_sequences)} "
            "validation sequences."
        )

    return embedding_matrix[
        indices.to_numpy(
            dtype=int
        )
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


def find_prediction_column(
    df: pd.DataFrame,
    model_name: str,
) -> str:
    for column in (
        PREDICTION_COLUMN_CANDIDATES
    ):
        if column in df.columns:
            return column

    raise ValueError(
        f"No prediction column found for "
        f"{model_name}. Available columns: "
        f"{list(df.columns)}"
    )


def verify_prediction_alignment(
    validation_df: pd.DataFrame,
    prediction_df: pd.DataFrame,
    model_name: str,
) -> None:
    if len(validation_df) != len(
        prediction_df
    ):
        raise ValueError(
            f"Row count mismatch for "
            f"{model_name}: "
            f"{len(prediction_df)} versus "
            f"{len(validation_df)}."
        )

    if TARGET_COLUMN not in (
        prediction_df.columns
    ):
        raise ValueError(
            f"{TARGET_COLUMN} missing from "
            f"{model_name} prediction file."
        )

    validation_target = (
        validation_df[TARGET_COLUMN]
        .to_numpy(
            dtype=float
        )
    )

    prediction_target = (
        prediction_df[TARGET_COLUMN]
        .to_numpy(
            dtype=float
        )
    )

    if not np.allclose(
        validation_target,
        prediction_target,
        rtol=1e-7,
        atol=1e-8,
    ):
        raise ValueError(
            f"Target order mismatch for "
            f"{model_name}."
        )

    for column in IDENTIFIER_COLUMNS:
        if (
            column
            not in validation_df.columns
            or column
            not in prediction_df.columns
        ):
            continue

        validation_values = (
            validation_df[column]
            .fillna("<NA>")
            .astype(str)
            .to_numpy()
        )

        prediction_values = (
            prediction_df[column]
            .fillna("<NA>")
            .astype(str)
            .to_numpy()
        )

        if not np.array_equal(
            validation_values,
            prediction_values,
        ):
            raise ValueError(
                f"Row alignment mismatch for "
                f"{model_name} in column "
                f"'{column}'."
            )


def load_pipeline_predictions(
    model_path: Path,
    validation_features: pd.DataFrame,
    model_name: str,
) -> np.ndarray:
    if not model_path.exists():
        raise FileNotFoundError(
            f"Missing model for "
            f"{model_name}: "
            f"{model_path}"
        )

    pipeline = joblib.load(
        model_path
    )

    predictions = pipeline.predict(
        validation_features
    )

    predictions = np.asarray(
        predictions,
        dtype=float,
    )

    if not np.isfinite(
        predictions
    ).all():
        raise ValueError(
            f"Non-finite predictions from "
            f"{model_name}."
        )

    return predictions


def load_saved_predictions(
    prediction_path: Path,
    validation_df: pd.DataFrame,
    model_name: str,
) -> np.ndarray:
    if not prediction_path.exists():
        raise FileNotFoundError(
            f"Missing prediction file for "
            f"{model_name}: "
            f"{prediction_path}"
        )

    prediction_df = pd.read_csv(
        prediction_path,
        low_memory=False,
    )

    verify_prediction_alignment(
        validation_df=validation_df,
        prediction_df=prediction_df,
        model_name=model_name,
    )

    prediction_column = (
        find_prediction_column(
            df=prediction_df,
            model_name=model_name,
        )
    )

    predictions = (
        prediction_df[
            prediction_column
        ]
        .to_numpy(
            dtype=float
        )
    )

    if not np.isfinite(
        predictions
    ).all():
        raise ValueError(
            f"Non-finite predictions for "
            f"{model_name}."
        )

    return predictions


def load_esm_mlp_predictions(
    model_path: Path,
    preprocessing_path: Path,
    validation_df: pd.DataFrame,
    batch_size: int,
) -> np.ndarray:
    """
    Reconstruct predictions from the original frozen
    ESM-2 + MLP artifacts.

    No fitting or model selection occurs here.
    """

    if not model_path.exists():
        raise FileNotFoundError(
            f"Missing ESM MLP model: "
            f"{model_path}"
        )

    if not preprocessing_path.exists():
        raise FileNotFoundError(
            "Missing ESM MLP preprocessing: "
            f"{preprocessing_path}"
        )

    preprocessing = joblib.load(
        preprocessing_path
    )

    embedding_path = Path(
        preprocessing[
            "embedding_file"
        ]
    )

    if not embedding_path.exists():
        raise FileNotFoundError(
            f"Missing frozen ESM embeddings: "
            f"{embedding_path}"
        )

    embedding_data = np.load(
        embedding_path,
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

    sequence_to_index = {
        sequence: index
        for index, sequence
        in enumerate(
            embedding_sequences
        )
    }

    X_esm = get_embedding_rows(
        validation_df,
        embedding_matrix,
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

    numeric_columns = (
        preprocessing[
            "numeric_columns"
        ]
    )

    X_numeric = (
        preprocessing[
            "numeric_scaler"
        ]
        .transform(
            validation_df[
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
                validation_df,
                categorical_columns,
            )
        )
        .astype(
            np.float32,
            copy=False,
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
            len(X),
            batch_size,
        ):
            end = min(
                start
                + batch_size,
                len(X),
            )

            batch = torch.from_numpy(
                X[start:end]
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
    ).astype(
        float,
        copy=False,
    )

    if not np.isfinite(
        predictions
    ).all():
        raise ValueError(
            "Frozen ESM MLP produced "
            "non-finite predictions."
        )

    return predictions


def json_safe(
    value,
):
    if isinstance(
        value,
        Path,
    ):
        return str(
            value
        )

    if isinstance(
        value,
        np.integer,
    ):
        return int(
            value
        )

    if isinstance(
        value,
        np.floating,
    ):
        return float(
            value
        )

    if isinstance(
        value,
        dict,
    ):
        return {
            key: json_safe(
                item
            )
            for key, item
            in value.items()
        }

    if isinstance(
        value,
        (list, tuple),
    ):
        return [
            json_safe(
                item
            )
            for item in value
        ]

    return value


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Validation-only equal-weight "
            "ensemble sweep for predefined "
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
        "--selected-output-root",
        type=Path,
        default=SELECTED_OUTPUT_ROOT,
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

    y_true = (
        validation_df[
            TARGET_COLUMN
        ]
        .to_numpy(
            dtype=float
        )
    )

    if not np.isfinite(
        y_true
    ).all():
        raise ValueError(
            "Validation targets contain "
            "non-finite values."
        )

    print(
        "\nValidation Ensemble Sweep"
    )
    print(
        "========================="
    )
    print(
        f"Validation rows: "
        f"{len(validation_df):,}"
    )
    print(
        f"Candidate models: "
        f"{len(CANDIDATE_ORDER)}"
    )
    print(
        f"Ensemble sizes: "
        f"{ENSEMBLE_SIZES}"
    )

    # Classical models require AA-composition columns.
    validation_classical = (
        add_amino_acid_composition(
            validation_df
        )
    )

    # --------------------------------------------------
    # Load / reconstruct all candidate predictions
    # --------------------------------------------------

    predictions = {}

    for model_name in (
        CANDIDATE_ORDER
    ):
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

        if source_type == (
            "sklearn_pipeline"
        ):
            print(
                f"Predicting: "
                f"{model_name}"
            )

            predictions[
                model_name
            ] = (
                load_pipeline_predictions(
                    model_path=Path(
                        definition[
                            "model_path"
                        ]
                    ),
                    validation_features=(
                        validation_classical
                    ),
                    model_name=(
                        model_name
                    ),
                )
            )

        elif source_type == (
            "saved_predictions"
        ):
            print(
                f"Loading:    "
                f"{model_name}"
            )

            predictions[
                model_name
            ] = (
                load_saved_predictions(
                    prediction_path=Path(
                        definition[
                            "prediction_path"
                        ]
                    ),
                    validation_df=(
                        validation_df
                    ),
                    model_name=(
                        model_name
                    ),
                )
            )

        elif source_type == (
            "esm_mlp_artifact"
        ):
            print(
                f"Rebuilding: "
                f"{model_name}"
            )

            predictions[
                model_name
            ] = (
                load_esm_mlp_predictions(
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
                        args.mlp_batch_size
                    ),
                )
            )

        else:
            raise ValueError(
                f"Unsupported source_type "
                f"for {model_name}: "
                f"{source_type}"
            )

    # --------------------------------------------------
    # Individual validation metrics
    # --------------------------------------------------

    individual_rows = []
    individual_metrics = {}

    for model_name in (
        CANDIDATE_ORDER
    ):
        metrics = calculate_metrics(
            y_true=y_true,
            y_pred=(
                predictions[
                    model_name
                ]
            ),
        )

        individual_metrics[
            model_name
        ] = metrics

        individual_rows.append(
            {
                "model": model_name,
                **metrics,
            }
        )

    individual_df = pd.DataFrame(
        individual_rows
    )

    # --------------------------------------------------
    # Residual correlations
    # --------------------------------------------------

    residual_df = pd.DataFrame(
        {
            model_name: (
                y_true
                - predictions[
                    model_name
                ]
            )
            for model_name
            in CANDIDATE_ORDER
        }
    )

    residual_correlation = (
        residual_df.corr(
            method="pearson"
        )
    )

    # --------------------------------------------------
    # All predefined equal-weight combinations
    # --------------------------------------------------

    combinations = []

    for ensemble_size in (
        ENSEMBLE_SIZES
    ):
        combinations.extend(
            itertools.combinations(
                CANDIDATE_ORDER,
                ensemble_size,
            )
        )

    print(
        f"Predefined ensembles: "
        f"{len(combinations)}"
    )

    ensemble_rows = []
    ensemble_definitions = []
    ensemble_predictions = {}

    for index, members in enumerate(
        combinations,
        start=1,
    ):
        ensemble_id = (
            f"E{index:03d}"
        )

        matrix = np.column_stack(
            [
                predictions[
                    member
                ]
                for member
                in members
            ]
        )

        prediction = matrix.mean(
            axis=1
        )

        metrics = calculate_metrics(
            y_true=y_true,
            y_pred=prediction,
        )

        best_member_mae = min(
            individual_metrics[
                member
            ]["mae"]
            for member in members
        )

        weight = (
            1.0
            / len(members)
        )

        ensemble_rows.append(
            {
                "ensemble_id": (
                    ensemble_id
                ),
                "n_members": (
                    len(members)
                ),
                "members": (
                    "|".join(
                        members
                    )
                ),
                "weight_per_member": (
                    weight
                ),
                "mae": (
                    metrics["mae"]
                ),
                "rmse": (
                    metrics["rmse"]
                ),
                "r2": (
                    metrics["r2"]
                ),
                "spearman": (
                    metrics[
                        "spearman"
                    ]
                ),
                "best_member_mae": (
                    best_member_mae
                ),
                "mae_gain_vs_best_member": (
                    best_member_mae
                    - metrics["mae"]
                ),
            }
        )

        ensemble_definitions.append(
            {
                "ensemble_id": (
                    ensemble_id
                ),
                "model_type": (
                    "equal_weight_ensemble"
                ),
                "context": "species",
                "members": [
                    {
                        "name": member,
                        "weight": weight,
                    }
                    for member
                    in members
                ],
            }
        )

        ensemble_predictions[
            ensemble_id
        ] = prediction

    ensemble_df = pd.DataFrame(
        ensemble_rows
    )

    # --------------------------------------------------
    # Fixed selection rule
    # --------------------------------------------------

    selection_df = (
        ensemble_df
        .sort_values(
            by=[
                "mae",
                "rmse",
                "spearman",
                "n_members",
                "ensemble_id",
            ],
            ascending=[
                True,
                True,
                False,
                True,
                True,
            ],
        )
        .reset_index(
            drop=True
        )
    )

    selected_row = (
        selection_df.iloc[0]
    )

    selected_ensemble_id = str(
        selected_row[
            "ensemble_id"
        ]
    )

    selected_definition = next(
        definition
        for definition
        in ensemble_definitions
        if (
            definition[
                "ensemble_id"
            ]
            == selected_ensemble_id
        )
    )

    selected_predictions = (
        ensemble_predictions[
            selected_ensemble_id
        ]
    )

    selected_metrics = (
        calculate_metrics(
            y_true=y_true,
            y_pred=(
                selected_predictions
            ),
        )
    )

    # --------------------------------------------------
    # Save sweep outputs
    # --------------------------------------------------

    args.output_root.mkdir(
        parents=True,
        exist_ok=True,
    )

    args.selected_output_root.mkdir(
        parents=True,
        exist_ok=True,
    )

    individual_metrics_path = (
        args.output_root
        / "candidate_model_metrics.csv"
    )

    residual_correlation_path = (
        args.output_root
        / "residual_correlation.csv"
    )

    ensemble_metrics_path = (
        args.output_root
        / "ensemble_metrics.csv"
    )

    definitions_path = (
        args.output_root
        / "ensemble_definitions.json"
    )

    selected_predictions_path = (
        args.output_root
        / "selected_validation_predictions.csv"
    )

    selected_model_path = (
        args.selected_output_root
        / "model.json"
    )

    selected_metrics_path = (
        args.selected_output_root
        / "validation_metrics.json"
    )

    individual_df.to_csv(
        individual_metrics_path,
        index=False,
    )

    residual_correlation.to_csv(
        residual_correlation_path
    )

    selection_df.to_csv(
        ensemble_metrics_path,
        index=False,
    )

    definitions_document = {
        "model_family": (
            "predefined_equal_weight_ensembles"
        ),
        "context": "species",
        "target": TARGET_COLUMN,
        "selection_split": (
            "validation"
        ),
        "test_accessed": False,
        "candidate_order": (
            CANDIDATE_ORDER
        ),
        "candidate_models": (
            MODEL_DEFINITIONS
        ),
        "allowed_ensemble_sizes": (
            ENSEMBLE_SIZES
        ),
        "weighting": "equal",
        "number_of_candidate_models": (
            len(CANDIDATE_ORDER)
        ),
        "number_of_ensembles": (
            len(
                ensemble_definitions
            )
        ),
        "selection_rule": [
            "minimum_validation_mae",
            "minimum_validation_rmse",
            "maximum_validation_spearman",
            "minimum_number_of_members",
            "ensemble_id",
        ],
        "selected_primary_ensemble": (
            selected_ensemble_id
        ),
        "ensembles": (
            ensemble_definitions
        ),
    }

    with definitions_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            json_safe(
                definitions_document
            ),
            file,
            indent=2,
            allow_nan=False,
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

    selected_output = (
        validation_df[
            output_columns
        ]
        .copy()
    )

    selected_output[
        "prediction"
    ] = selected_predictions

    selected_output[
        "residual"
    ] = (
        y_true
        - selected_predictions
    )

    selected_output.to_csv(
        selected_predictions_path,
        index=False,
    )

    selected_model_document = {
        "model_type": (
            "equal_weight_ensemble"
        ),
        "ensemble_id": (
            selected_ensemble_id
        ),
        "context": "species",
        "target": TARGET_COLUMN,
        "selection_split": (
            "validation"
        ),
        "test_accessed": False,
        "weighting": "equal",
        "members": [],
        "validation_metrics": (
            selected_metrics
        ),
        "selection_rule": [
            "minimum_validation_mae",
            "minimum_validation_rmse",
            "maximum_validation_spearman",
            "minimum_number_of_members",
            "ensemble_id",
        ],
    }

    for member in (
        selected_definition[
            "members"
        ]
    ):
        member_name = (
            member["name"]
        )

        selected_model_document[
            "members"
        ].append(
            {
                "name": (
                    member_name
                ),
                "weight": (
                    member[
                        "weight"
                    ]
                ),
                **MODEL_DEFINITIONS[
                    member_name
                ],
            }
        )

    with selected_model_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            json_safe(
                selected_model_document
            ),
            file,
            indent=2,
            allow_nan=False,
        )

    with selected_metrics_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            {
                "ensemble_id": (
                    selected_ensemble_id
                ),
                "metrics": (
                    selected_metrics
                ),
            },
            file,
            indent=2,
            allow_nan=False,
        )

    # --------------------------------------------------
    # Report
    # --------------------------------------------------

    print(
        "\nCandidate model validation metrics"
    )
    print(
        "=================================="
    )

    print(
        individual_df.to_string(
            index=False,
            float_format=lambda value: (
                f"{value:.6f}"
            ),
        )
    )

    print(
        "\nTop 15 predefined ensembles"
    )
    print(
        "==========================="
    )

    print(
        selection_df[
            [
                "ensemble_id",
                "n_members",
                "members",
                "mae",
                "rmse",
                "r2",
                "spearman",
                "mae_gain_vs_best_member",
            ]
        ]
        .head(15)
        .to_string(
            index=False,
            float_format=lambda value: (
                f"{value:.6f}"
            ),
        )
    )

    print(
        "\nSelected primary ensemble"
    )
    print(
        "========================="
    )

    print(
        f"Ensemble ID: "
        f"{selected_ensemble_id}"
    )

    print(
        "Members:"
    )

    for member in (
        selected_definition[
            "members"
        ]
    ):
        print(
            f"  {member['weight']:.6f}  "
            f"{member['name']}"
        )

    print(
        f"Validation MAE:      "
        f"{selected_metrics['mae']:.6f}"
    )
    print(
        f"Validation RMSE:     "
        f"{selected_metrics['rmse']:.6f}"
    )
    print(
        f"Validation R2:       "
        f"{selected_metrics['r2']:.6f}"
    )
    print(
        f"Validation Spearman: "
        f"{selected_metrics['spearman']:.6f}"
    )

    print(
        "\nSaved:"
    )
    print(
        f"  {individual_metrics_path}"
    )
    print(
        f"  {residual_correlation_path}"
    )
    print(
        f"  {ensemble_metrics_path}"
    )
    print(
        f"  {definitions_path}"
    )
    print(
        f"  {selected_predictions_path}"
    )
    print(
        f"  {selected_model_path}"
    )
    print(
        f"  {selected_metrics_path}"
    )

    print(
        "\nIMPORTANT:"
    )
    print(
        "All ensemble definitions and the "
        "primary ensemble were selected using "
        "the validation split only."
    )
    print(
        "The held-out test split was not accessed."
    )
    print(
        "After this sweep, membership and weights "
        "are frozen before final test evaluation."
    )


if __name__ == "__main__":
    main()
