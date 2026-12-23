import argparse
import hashlib
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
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
    "dataset/split/homology_split/mic_observations.csv"
)

DEFAULT_EMBEDDINGS = Path(
    "artifacts/embeddings/esm2_t30_150M_mean.npz"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/sequence/homology60_v1"
)

TARGET_COLUMN = "log10_mic_ug_ml"
REFERENCE_SEEDS = [42, 123, 456, 789, 2026]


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


def get_categorical_columns(
    context: str,
) -> list[str]:
    """
    Return categorical peptide and biological-context
    features for the requested experiment.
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


def get_embedding_rows(
    df: pd.DataFrame,
    embedding_matrix: np.ndarray,
    sequence_to_index: dict[str, int],
) -> np.ndarray:
    """
    Retrieve one ESM embedding for every dataset row.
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

    indices = (
        indices
        .to_numpy(
            dtype=np.int64
        )
    )

    return embedding_matrix[
        indices
    ]


def prepare_categorical_frame(
    df: pd.DataFrame,
    columns: list[str],
) -> pd.DataFrame:
    """
    Prepare categorical values consistently.
    """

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


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Frozen ESM-2 embedding + Ridge "
            "regression for AMP MIC prediction."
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

    parser.add_argument(
        "--mode",
        choices=["standard", "sweep", "refine"],
        default="standard",
    )

    parser.add_argument(
        "--alpha",
        type=float,
        default=1.0,
    )

    args = parser.parse_args()

    if not np.isfinite(args.alpha) or args.alpha <= 0:
        parser.error("Alpha must be finite and positive.")

    if args.include_test:
        parser.error(
            "Test evaluation is disabled during model selection."
        )

    # --------------------------------------------------
    # Load dataset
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
        "\nFrozen ESM-2 + Ridge"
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
        f"Validation rows: "
        f"{len(validation_df):,}"
    )
    print(
        f"ESM dimension: "
        f"{embedding_dimension}"
    )

    # --------------------------------------------------
    # Retrieve row-level ESM embeddings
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

    # --------------------------------------------------
    # Scale ESM embeddings using TRAIN only
    # --------------------------------------------------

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

    # --------------------------------------------------
    # Peptide categorical + biological context
    # --------------------------------------------------

    encoder = OneHotEncoder(
        handle_unknown="ignore",
        sparse_output=False,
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
    # Final design matrices
    # --------------------------------------------------

    X_train = np.concatenate(
        [
            X_train_esm,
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
            X_validation_numeric,
            X_validation_categorical,
        ],
        axis=1,
    ).astype(
        np.float32,
        copy=False,
    )

    print(
        f"Numeric peptide features: "
        f"{X_train_numeric.shape[1]}"
    )
    print(
        f"Categorical features: "
        f"{X_train_categorical.shape[1]}"
    )
    print(
        f"Total model features: "
        f"{X_train.shape[1]}"
    )

    # --------------------------------------------------
    # Ridge alpha selection using validation only
    # --------------------------------------------------

    alpha_results = []

    best_model = None
    best_alpha = None
    best_validation_mae = np.inf

    candidate_alphas = (
        [args.alpha]
        if args.mode == "standard"
        else [300.0, 1000.0, 2000.0, 3000.0, 5000.0, 10000.0, 30000.0, 100000.0, 300000.0, 1000000.0]
        if args.mode == "refine"
        else ALPHAS
    )

    for alpha in candidate_alphas:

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

        validation_metrics = (
            calculate_metrics(
                y_true=y_validation,
                y_pred=predictions,
            )
        )

        alpha_results.append(
            {
                "alpha": alpha,
                **validation_metrics,
            }
        )

        print(
            f"\nalpha={alpha:g}"
        )
        print(
            f"  Validation MAE: "
            f"{validation_metrics['mae']:.4f}"
        )
        print(
            f"  Validation RMSE: "
            f"{validation_metrics['rmse']:.4f}"
        )
        print(
            f"  Validation R2: "
            f"{validation_metrics['r2']:.4f}"
        )
        print(
            f"  Validation Spearman: "
            f"{validation_metrics['spearman']:.4f}"
        )

        if (
            validation_metrics["mae"]
            < best_validation_mae
        ):
            best_validation_mae = (
                validation_metrics["mae"]
            )

            best_alpha = alpha
            best_model = model

    if best_model is None:
        raise RuntimeError(
            "No Ridge model was fitted."
        )

    # --------------------------------------------------
    # Selected model metrics
    # --------------------------------------------------

    train_metrics = (
        calculate_metrics(
            y_true=y_train,
            y_pred=best_model.predict(
                X_train
            ),
        )
    )

    validation_metrics = (
        calculate_metrics(
            y_true=y_validation,
            y_pred=best_model.predict(
                X_validation
            ),
        )
    )

    metrics = {
        "train": train_metrics,
        "validation": validation_metrics,
    }

    # --------------------------------------------------
    # Optional test evaluation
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

        X_test = np.concatenate(
            [
                X_test_esm,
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
    # Save model artifact
    # --------------------------------------------------

    output_dir = (
        args.output_root
        / args.mode
        / "esm_ridge"
        / args.context
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=False,
    )

    model_path = (
        output_dir
        / "model.joblib"
    )

    metrics_path = (
        output_dir
        / "metrics.json"
    )

    artifact = {
        "model": best_model,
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
        "alpha": best_alpha,
    }

    joblib.dump(
        artifact,
        model_path,
    )

    results = {
        "model_type": (
            "frozen_esm2_mean_pool_ridge"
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
        "total_model_features": int(
            X_train.shape[1]
        ),
        "best_alpha": best_alpha,
        "mode": args.mode,
        "deterministic": True,
        "input_sha256": hashlib.sha256(
            args.input.read_bytes()
        ).hexdigest(),
        "embedding_sha256": hashlib.sha256(
            args.embeddings.read_bytes()
        ).hexdigest(),
        "alpha_search": alpha_results,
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

    validation_predictions = best_model.predict(
        X_validation
    )

    prediction_columns = [
        "dbaasp_id",
        "sequence",
        "ncbi_species_taxid",
        "peptide_group_id",
        TARGET_COLUMN,
    ]

    prediction_rows = validation_df[
        prediction_columns
    ].copy()

    prediction_rows["prediction_mean"] = (
        validation_predictions
    )

    prediction_rows["prediction_sd_across_seeds"] = 0.0

    prediction_rows.to_csv(
        output_dir / "validation_deep_ensemble_predictions.csv",
        index=False,
    )

    pd.DataFrame([
        {"seed": seed, **validation_metrics}
        for seed in REFERENCE_SEEDS
    ]).to_csv(
        output_dir / "validation_metrics_by_seed.csv",
        index=False,
    )

    metric_names = ("mae", "rmse", "r2", "spearman")

    summary = {
        "model_id": "S5",
        "model_type": "frozen_esm2_mean_pool_ridge",
        "context": args.context,
        "mode": args.mode,
        "alpha": best_alpha,
        "solver": "lsqr",
        "deterministic": True,
        "seeds": REFERENCE_SEEDS,
        "num_seeds": len(REFERENCE_SEEDS),
        "unique_fits": 1,
        "total_model_fits": len(alpha_results),
        "train_observations": len(train_df),
        "validation_observations": len(validation_df),
        "embedding_dimension": embedding_dimension,
        "input_sha256": results["input_sha256"],
        "embedding_sha256": results["embedding_sha256"],
        "mean_validation_metrics": {
            k: validation_metrics[k]
            for k in metric_names
        },
        "sd_validation_metrics": {
            k: 0.0
            for k in metric_names
        },
        "mean_validation_mae": validation_metrics["mae"],
        "sd_validation_mae_across_seeds": 0.0,
        "ensemble_validation_metrics": validation_metrics,
        "test_evaluated": False,
        "note": (
            "One deterministic Ridge fit. Reference seed rows "
            "represent the same fitted model."
        ),
    }

    (output_dir / "validation_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print("Total model fits:", len(alpha_results))

    print(
        "\\nSaved:"
    )
    print(
        f"  {model_path}"
    )
    print(
        f"  {metrics_path}"
    )


if __name__ == "__main__":
    main()