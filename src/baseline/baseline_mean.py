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
    "dataset/split/homology_split/mic_observations.csv"
)

DEFAULT_OUTPUT_DIR = Path(
    "artifacts/baseline/homology60_v1/standard/mean"
)

TARGET_COLUMN = "log10_mic_ug_ml"

SEEDS = (42, 123, 456, 789, 2026)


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
        help="Frozen Homology60 modeling dataset.",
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

    df["split"] = df["split"].replace(
        {"val": "validation"}
    )

    if set(df["split"]) != {"train", "validation", "test"}:
        raise ValueError("Unexpected dataset partitions")

    if args.input.resolve() == DEFAULT_INPUT.resolve():
        expected = {
            "train": 27805,
            "validation": 3467,
            "test": 3474,
        }

        if df["split"].value_counts().to_dict() != expected:
            raise ValueError("Unexpected Homology60 population")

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
        exist_ok=False,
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

    validation = metrics["validation"]

    seed_rows = [
        {"seed": seed, **validation}
        for seed in SEEDS
    ]

    pd.DataFrame(seed_rows).to_csv(
        args.output_dir / "validation_metrics_by_seed.csv",
        index=False,
    )

    summary = {
        "model_type": "global_mean_baseline",
        "deterministic": True,
        "seeds": list(SEEDS),
        "num_seeds": len(SEEDS),
        "unique_fits": 1,
        "train_observations": len(train_df),
        "validation_observations": validation["n"],
        "mean_validation_metrics": {
            key: validation[key]
            for key in ("mae", "rmse", "r2", "spearman")
        },
        "sd_validation_metrics": {
            key: 0.0 if validation[key] is not None else None
            for key in ("mae", "rmse", "r2", "spearman")
        },
        "mean_validation_mae": validation["mae"],
        "sd_validation_mae_across_seeds": 0.0,
        "ensemble_validation_metrics": validation,
        "test_evaluated": args.include_test,
        "note": (
            "Deterministic predictor; the same fitted model "
            "is represented for all five reference seeds. "
            "Zero seed variability does not imply zero "
            "population uncertainty."
        ),
    }

    (args.output_dir / "validation_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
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