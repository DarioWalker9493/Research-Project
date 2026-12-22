# baseline
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import (
    mean_absolute_error,
    r2_score,
    root_mean_squared_error,
)


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_OUTPUT_DIR = Path(
    "artifacts/baseline_mean"
)

TARGET_COLUMN = "log10_mic_ug_ml"


def calculate_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
) -> dict:
    """
    Calculate regression metrics.

    Spearman correlation is undefined for a constant
    prediction, so it is stored as NaN for the mean baseline.
    """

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
        "spearman": None,
    }


def evaluate_split(
    df: pd.DataFrame,
    split_name: str,
    prediction: float,
) -> dict:
    """
    Evaluate the constant prediction on one dataset split.
    """

    split_df = df.loc[
        df["split"] == split_name
    ]

    if split_df.empty:
        raise ValueError(
            f"No rows found for split '{split_name}'."
        )

    y_true = (
        split_df[TARGET_COLUMN]
        .to_numpy(
            dtype=float
        )
    )

    y_pred = np.full(
        shape=len(y_true),
        fill_value=prediction,
        dtype=float,
    )

    return calculate_metrics(
        y_true=y_true,
        y_pred=y_pred,
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Global mean regression baseline for AMP MIC prediction."
        )
    )

    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
        help="Sequence-disjoint modeling dataset.",
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Directory for model and metric artifacts.",
    )

    parser.add_argument(
        "--include-test",
        action="store_true",
        help=(
            "Also evaluate the held-out test split. "
            "Do not use during routine model development."
        ),
    )

    args = parser.parse_args()

    # --------------------------------------------------
    # Load and validate data
    # --------------------------------------------------

    df = pd.read_csv(
        args.input,
        low_memory=False,
    )

    required_columns = {
        TARGET_COLUMN,
        "split",
    }

    missing_columns = (
        required_columns
        - set(df.columns)
    )

    if missing_columns:
        raise ValueError(
            "Dataset is missing required columns: "
            f"{sorted(missing_columns)}"
        )

    if df[TARGET_COLUMN].isna().any():
        raise ValueError(
            f"Missing values found in {TARGET_COLUMN}."
        )

    # --------------------------------------------------
    # Fit baseline using TRAIN ONLY
    # --------------------------------------------------

    train_df = df.loc[
        df["split"] == "train"
    ]

    if train_df.empty:
        raise ValueError(
            "Training split is empty."
        )

    train_mean = float(
        train_df[TARGET_COLUMN].mean()
    )

    equivalent_mic = float(
        10**train_mean
    )

    print(
        "\nGlobal Mean Baseline"
    )
    print(
        "--------------------"
    )
    print(
        f"Training rows: {len(train_df):,}"
    )
    print(
        f"Training mean log10(MIC): "
        f"{train_mean:.6f}"
    )
    print(
        f"Equivalent MIC: "
        f"{equivalent_mic:.3f} ug/mL"
    )

    # --------------------------------------------------
    # Evaluate
    # --------------------------------------------------

    splits = [
        "train",
        "validation",
    ]

    if args.include_test:
        splits.append(
            "test"
        )

    metrics = {}

    for split_name in splits:
        split_metrics = evaluate_split(
            df=df,
            split_name=split_name,
            prediction=train_mean,
        )

        metrics[
            split_name
        ] = split_metrics

        print(
            f"\n{split_name.upper()}"
        )
        print(
            f"  n:        "
            f"{split_metrics['n']:,}"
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
            "  Spearman: undefined "
            "(constant predictor)"
        )

    # --------------------------------------------------
    # Save artifacts
    # --------------------------------------------------

    args.output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    model_artifact = {
        "model_type": "global_mean_baseline",
        "target": TARGET_COLUMN,
        "training_split": "train",
        "prediction_log10_mic_ug_ml": train_mean,
        "equivalent_mic_ug_ml": equivalent_mic,
        "input_dataset": str(
            args.input
        ),
    }

    model_path = (
        args.output_dir
        / "model.json"
    )

    metrics_path = (
        args.output_dir
        / "metrics.json"
    )

    with model_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            model_artifact,
            file,
            indent=2,
        )

    results = {
        "model": model_artifact,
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
        f"  {model_path}"
    )
    print(
        f"  {metrics_path}"
    )


if __name__ == "__main__":
    main()