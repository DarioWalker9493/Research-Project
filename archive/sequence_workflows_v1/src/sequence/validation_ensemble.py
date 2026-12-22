import argparse
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import (
    mean_absolute_error,
    r2_score,
    root_mean_squared_error,
)


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/validation_ensemble"
)

TARGET_COLUMN = "log10_mic_ug_ml"

AMINO_ACIDS = list(
    "ACDEFGHIKLMNPQRSTVWY"
)


CLASSICAL_MODELS = {
    "rf_species": Path(
        "artifacts/baseline_random_forest/"
        "species/model.joblib"
    ),
    "xgb_species": Path(
        "artifacts/baseline_xgboost/"
        "species/model.joblib"
    ),
}


PREDICTION_FILES = {
    "frozen_esm_kmer_mlp_species": Path(
        "artifacts/hybrid_esm_kmer_mlp/"
        "species/validation_predictions.csv"
    ),
    "finetuned_esm_kmer_mlp_species": Path(
        "artifacts/finetuned_esm_kmer_mlp/"
        "species/validation_predictions.csv"
    ),
}


ENSEMBLES = {
    "rf_plus_frozen_esm_kmer_mlp": [
        "rf_species",
        "frozen_esm_kmer_mlp_species",
    ],
    "rf_plus_frozen_esm_kmer_mlp_plus_xgb": [
        "rf_species",
        "frozen_esm_kmer_mlp_species",
        "xgb_species",
    ],
    "rf_plus_frozen_esm_kmer_mlp_plus_finetuned_esm_kmer_mlp": [
        "rf_species",
        "frozen_esm_kmer_mlp_species",
        "finetuned_esm_kmer_mlp_species",
    ],
}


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


def add_amino_acid_composition(
    df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Reproduce the amino-acid composition features
    used by the classical RF and XGBoost models.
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


def find_prediction_column(
    df: pd.DataFrame,
    model_name: str,
) -> str:
    for column in PREDICTION_COLUMN_CANDIDATES:
        if column in df.columns:
            return column

    raise ValueError(
        f"No prediction column found for "
        f"{model_name}. Available columns: "
        f"{list(df.columns)}"
    )


def verify_prediction_file_alignment(
    validation_df: pd.DataFrame,
    prediction_df: pd.DataFrame,
    model_name: str,
) -> None:
    if len(validation_df) != len(
        prediction_df
    ):
        raise ValueError(
            f"Row-count mismatch for "
            f"{model_name}: "
            f"{len(prediction_df)} versus "
            f"{len(validation_df)}."
        )

    if TARGET_COLUMN not in (
        prediction_df.columns
    ):
        raise ValueError(
            f"{TARGET_COLUMN} missing from "
            f"prediction file for {model_name}."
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
            f"Target ordering differs for "
            f"{model_name}."
        )

    common_identifiers = [
        column
        for column in IDENTIFIER_COLUMNS
        if (
            column in validation_df.columns
            and column
            in prediction_df.columns
        )
    ]

    for column in common_identifiers:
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
                f"Row alignment differs for "
                f"{model_name} in column "
                f"'{column}'."
            )


def load_classical_predictions(
    path: Path,
    validation_features: pd.DataFrame,
    model_name: str,
) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(
            f"Missing model artifact for "
            f"{model_name}: {path}"
        )

    model = joblib.load(
        path
    )

    predictions = model.predict(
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
    path: Path,
    validation_df: pd.DataFrame,
    model_name: str,
) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(
            f"Missing validation prediction "
            f"file for {model_name}: {path}"
        )

    prediction_df = pd.read_csv(
        path,
        low_memory=False,
    )

    verify_prediction_file_alignment(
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
            f"Non-finite predictions in "
            f"{model_name}."
        )

    return predictions


def dataframe_records(
    df: pd.DataFrame,
) -> list[dict]:
    records = []

    for record in df.to_dict(
        orient="records"
    ):
        cleaned = {}

        for key, value in (
            record.items()
        ):
            if pd.isna(value):
                cleaned[key] = None

            elif isinstance(
                value,
                np.integer,
            ):
                cleaned[key] = int(
                    value
                )

            elif isinstance(
                value,
                np.floating,
            ):
                cleaned[key] = float(
                    value
                )

            else:
                cleaned[key] = value

        records.append(
            cleaned
        )

    return records


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Validation-only evaluation of "
            "predefined equal-weight ensembles "
            "for species-aware AMP MIC models."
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

    args = parser.parse_args()

    # --------------------------------------------------
    # Load untouched dataset definition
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
        "\nValidation rows: "
        f"{len(validation_df):,}"
    )

    # --------------------------------------------------
    # Reproduce feature frame for classical models
    # --------------------------------------------------

    validation_classical = (
        add_amino_acid_composition(
            validation_df
        )
    )

    # --------------------------------------------------
    # Load / reproduce predictions
    # --------------------------------------------------

    predictions = {}

    for (
        model_name,
        path,
    ) in CLASSICAL_MODELS.items():
        print(
            f"Predicting with "
            f"{model_name}: {path}"
        )

        predictions[
            model_name
        ] = load_classical_predictions(
            path=path,
            validation_features=(
                validation_classical
            ),
            model_name=model_name,
        )

    for (
        model_name,
        path,
    ) in PREDICTION_FILES.items():
        print(
            f"Loading predictions for "
            f"{model_name}: {path}"
        )

        predictions[
            model_name
        ] = load_saved_predictions(
            path=path,
            validation_df=(
                validation_df
            ),
            model_name=model_name,
        )

    for (
        model_name,
        model_predictions,
    ) in predictions.items():
        if len(
            model_predictions
        ) != len(
            y_true
        ):
            raise ValueError(
                f"Prediction length mismatch "
                f"for {model_name}."
            )

    # --------------------------------------------------
    # Individual metrics
    # --------------------------------------------------

    metric_rows = []
    individual_metrics = {}

    for (
        model_name,
        model_predictions,
    ) in predictions.items():
        metrics = calculate_metrics(
            y_true=y_true,
            y_pred=(
                model_predictions
            ),
        )

        individual_metrics[
            model_name
        ] = metrics

        metric_rows.append(
            {
                "type": "single",
                "model": model_name,
                "members": model_name,
                "n_members": 1,
                "mae_gain_vs_best_member": (
                    None
                ),
                **metrics,
            }
        )

    # --------------------------------------------------
    # Residual correlations
    # --------------------------------------------------

    residual_df = pd.DataFrame(
        {
            model_name: (
                y_true
                - model_predictions
            )
            for (
                model_name,
                model_predictions,
            ) in predictions.items()
        }
    )

    residual_correlation = (
        residual_df.corr(
            method="pearson"
        )
    )

    # --------------------------------------------------
    # Predefined equal-weight ensembles
    # --------------------------------------------------

    ensemble_predictions = {}

    for (
        ensemble_name,
        members,
    ) in ENSEMBLES.items():
        prediction_matrix = (
            np.column_stack(
                [
                    predictions[
                        member
                    ]
                    for member
                    in members
                ]
            )
        )

        ensemble_prediction = (
            prediction_matrix.mean(
                axis=1
            )
        )

        ensemble_predictions[
            ensemble_name
        ] = ensemble_prediction

        metrics = calculate_metrics(
            y_true=y_true,
            y_pred=(
                ensemble_prediction
            ),
        )

        best_member_mae = min(
            individual_metrics[
                member
            ]["mae"]
            for member in members
        )

        metric_rows.append(
            {
                "type": "ensemble",
                "model": (
                    ensemble_name
                ),
                "members": ",".join(
                    members
                ),
                "n_members": (
                    len(members)
                ),
                "mae_gain_vs_best_member": (
                    float(
                        best_member_mae
                        - metrics["mae"]
                    )
                ),
                **metrics,
            }
        )

    metrics_df = pd.DataFrame(
        metric_rows
    )

    # --------------------------------------------------
    # Per-row output
    # --------------------------------------------------

    output_columns = [
        column
        for column in (
            IDENTIFIER_COLUMNS
            + [TARGET_COLUMN]
        )
        if column
        in validation_df.columns
    ]

    prediction_output = (
        validation_df[
            output_columns
        ]
        .copy()
    )

    for (
        model_name,
        model_predictions,
    ) in predictions.items():
        prediction_output[
            f"prediction__{model_name}"
        ] = model_predictions

        prediction_output[
            f"residual__{model_name}"
        ] = (
            y_true
            - model_predictions
        )

    for (
        ensemble_name,
        model_predictions,
    ) in (
        ensemble_predictions.items()
    ):
        prediction_output[
            f"prediction__{ensemble_name}"
        ] = model_predictions

        prediction_output[
            f"residual__{ensemble_name}"
        ] = (
            y_true
            - model_predictions
        )

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    args.output_root.mkdir(
        parents=True,
        exist_ok=True,
    )

    metrics_csv_path = (
        args.output_root
        / "metrics.csv"
    )

    metrics_json_path = (
        args.output_root
        / "metrics.json"
    )

    correlation_path = (
        args.output_root
        / "residual_correlation.csv"
    )

    predictions_path = (
        args.output_root
        / "validation_predictions.csv"
    )

    metrics_df.to_csv(
        metrics_csv_path,
        index=False,
    )

    residual_correlation.to_csv(
        correlation_path
    )

    prediction_output.to_csv(
        predictions_path,
        index=False,
    )

    with metrics_json_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            dataframe_records(
                metrics_df
            ),
            file,
            indent=2,
            allow_nan=False,
        )

    # --------------------------------------------------
    # Report
    # --------------------------------------------------

    print(
        "\nSpecies-aware validation models"
    )
    print(
        "==============================="
    )

    print(
        metrics_df[
            [
                "type",
                "model",
                "mae",
                "rmse",
                "r2",
                "spearman",
                "mae_gain_vs_best_member",
            ]
        ].to_string(
            index=False,
            float_format=lambda value: (
                f"{value:.6f}"
            ),
        )
    )

    print(
        "\nPearson residual correlation"
    )
    print(
        "============================"
    )

    print(
        residual_correlation.to_string(
            float_format=lambda value: (
                f"{value:.4f}"
            )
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
        f"  {correlation_path}"
    )
    print(
        f"  {predictions_path}"
    )

    print(
        "\nValidation only. "
        "The held-out test split "
        "was not accessed."
    )


if __name__ == "__main__":
    main()
