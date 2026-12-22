import argparse
import hashlib
import json
import os
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import (
    mean_absolute_error,
    r2_score,
    root_mean_squared_error,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder


DEFAULT_INPUT = Path(
    "dataset/split/homology_split/mic_observations.csv"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/baseline/homology60_v1"
)

TARGET_COLUMN = "log10_mic_ug_ml"

RANDOM_STATE = 42

REFERENCE_SEEDS = [42, 123, 456, 789, 2026]

AMINO_ACIDS = list(
    "ACDEFGHIKLMNPQRSTVWY"
)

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

PARAMETER_GRID = [
    {
        "max_depth": None,
        "min_samples_leaf": 1,
        "max_features": "sqrt",
    },
    {
        "max_depth": None,
        "min_samples_leaf": 2,
        "max_features": "sqrt",
    },
    {
        "max_depth": None,
        "min_samples_leaf": 5,
        "max_features": "sqrt",
    },
    {
        "max_depth": 20,
        "min_samples_leaf": 2,
        "max_features": "sqrt",
    },
    {
        "max_depth": None,
        "min_samples_leaf": 2,
        "max_features": 0.3,
    },
    {
        "max_depth": 20,
        "min_samples_leaf": 2,
        "max_features": 0.3,
    },
]


def detect_n_jobs() -> int:
    """
    Use the number of CPUs assigned by SLURM.

    Outside a SLURM allocation, default to one CPU so that
    the script does not accidentally consume an entire node.
    """

    slurm_cpus = os.environ.get(
        "SLURM_CPUS_PER_TASK"
    )

    if slurm_cpus is not None:
        return int(
            slurm_cpus
        )

    return 1


def add_amino_acid_composition(
    df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Add relative amino-acid composition features for
    the 20 canonical amino acids.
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


def build_feature_columns(
    context: str,
) -> tuple[list[str], list[str]]:
    """
    Define peptide and contextual features.
    """

    numeric_features = (
        NUMERIC_PEPTIDE_FEATURES
        + [
            f"aa_frac_{aa}"
            for aa in AMINO_ACIDS
        ]
    )

    categorical_features = (
        CATEGORICAL_PEPTIDE_FEATURES.copy()
    )

    if context == "gram":
        categorical_features.append(
            "gram_stain"
        )

    elif context == "species":
        categorical_features.append(
            "ncbi_species_taxid"
        )

    return (
        numeric_features,
        categorical_features,
    )


def build_preprocessor(
    numeric_features: list[str],
    categorical_features: list[str],
) -> ColumnTransformer:
    """
    Keep numeric features unchanged and one-hot encode
    categorical features.

    The encoder is fitted on training data only.
    """

    return ColumnTransformer(
        transformers=[
            (
                "numeric",
                "passthrough",
                numeric_features,
            ),
            (
                "categorical",
                OneHotEncoder(
                    handle_unknown="ignore",
                    sparse_output=True,
                ),
                categorical_features,
            ),
        ]
    )


def calculate_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
) -> dict:
    """
    Calculate regression performance metrics.
    """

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


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Random Forest baseline for AMP MIC prediction."
        )
    )

    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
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
        default=300,
    )

    parser.add_argument(
        "--n-jobs",
        type=int,
        default=None,
        help=(
            "Number of parallel CPU workers. "
            "Defaults to SLURM_CPUS_PER_TASK or 1."
        ),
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
        "--candidate-rank",
        type=int,
        choices=[1, 2, 3],
        default=None,
    )

    args = parser.parse_args()

    if args.mode == "refine" and args.candidate_rank is None:
        parser.error("Refine mode requires --candidate-rank.")

    if args.mode != "refine" and args.candidate_rank is not None:
        parser.error("--candidate-rank is only for refine mode.")

    if args.include_test:
        parser.error(
            "Test evaluation is reserved for the final benchmark."
        )

    if args.n_estimators < 1:
        parser.error("Number of trees must be positive.")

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

    df["split"] = df["split"].replace(
        {"val": "validation"}
    )

    expected_counts = {
        "train": 27805,
        "validation": 3467,
        "test": 3474,
    }

    actual_counts = df["split"].value_counts().to_dict()

    if actual_counts != expected_counts:
        raise ValueError(
            f"Unexpected Homology60 population: {actual_counts}"
        )

    df = add_amino_acid_composition(
        df
    )

    (
        numeric_features,
        categorical_features,
    ) = build_feature_columns(
        context=args.context
    )

    required_columns = {
        TARGET_COLUMN,
        "sequence",
        "split",
        *numeric_features,
        *categorical_features,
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
            dtype=float
        )
    )

    y_validation = (
        validation_df[TARGET_COLUMN]
        .to_numpy(
            dtype=float
        )
    )

    print(
        "\nRandom Forest Baseline"
    )
    print(
        "----------------------"
    )
    print(
        f"Context: {args.context}"
    )
    print(
        f"Train rows: {len(train_df):,}"
    )
    print(
        f"Validation rows: {len(validation_df):,}"
    )
    print(
        f"Numeric features: "
        f"{len(numeric_features)}"
    )
    print(
        f"Categorical features: "
        f"{len(categorical_features)}"
    )
    print(
        f"Trees per model: "
        f"{args.n_estimators}"
    )
    print(
        f"CPU workers: "
        f"{n_jobs}"
    )

    # --------------------------------------------------
    # Fit preprocessing using TRAIN ONLY
    # --------------------------------------------------

    preprocessor = build_preprocessor(
        numeric_features=numeric_features,
        categorical_features=categorical_features,
    )

    X_train = (
        preprocessor.fit_transform(
            train_df
        )
    )

    X_validation = (
        preprocessor.transform(
            validation_df
        )
    )

    print(
        f"Transformed feature count: "
        f"{X_train.shape[1]}"
    )

    if args.mode in ("standard", "refine"):

        parameters = PARAMETER_GRID[0].copy()
        selection = {}

        if args.mode == "refine":

            source = (
                args.output_root
                / "sweep"
                / "random_forest"
                / args.context
                / "metrics.json"
            )

            source_bytes = source.read_bytes()
            stage1 = json.loads(source_bytes)

            assert stage1["random_state"] == 42
            assert "test" not in stage1["metrics"]

            ranked = sorted(
                stage1["parameter_search"],
                key=lambda row: row["mae"],
            )

            candidate = ranked[args.candidate_rank - 1]

            parameters = {
                key: candidate[key]
                for key in PARAMETER_GRID[0]
            }

            assert parameters in PARAMETER_GRID

            selection = {
                "candidate_rank": args.candidate_rank,
                "stage1_seed": 42,
                "stage1_validation_mae": candidate["mae"],
                "stage1_metrics_sha256": hashlib.sha256(
                    source_bytes
                ).hexdigest(),
            }

        output_dir = (
            args.output_root
            / args.mode
            / "random_forest"
            / args.context
        )

        if args.mode == "refine":
            output_dir = output_dir / f"rank_{args.candidate_rank}"

        output_dir.mkdir(
            parents=True,
            exist_ok=False,
        )

        config = {
            "model_type": "random_forest",
            "mode": args.mode,
            **selection,
            "context": args.context,
            "seeds": REFERENCE_SEEDS,
            "n_estimators": args.n_estimators,
            "parameters": parameters,
            "bootstrap": True,
            "n_jobs": n_jobs,
            "input_dataset": str(args.input),
            "input_sha256": hashlib.sha256(
                args.input.read_bytes()
            ).hexdigest(),
            "script_sha256": hashlib.sha256(
                Path(__file__).read_bytes()
            ).hexdigest(),
            "numeric_features": numeric_features,
            "categorical_features": categorical_features,
            "transformed_feature_count": int(
                X_train.shape[1]
            ),
        }

        (output_dir / "run_config.json").write_text(
            json.dumps(config, indent=2) + "\n"
        )

        runs = []
        train_runs = []
        predictions = []
        train_predictions = []

        for seed in REFERENCE_SEEDS:

            print(
                f"\n===== RANDOM FOREST SEED {seed} =====",
                flush=True,
            )

            model = RandomForestRegressor(
                n_estimators=args.n_estimators,
                **parameters,
                bootstrap=True,
                random_state=seed,
                n_jobs=n_jobs,
            )

            model.fit(X_train, y_train)

            pred_train = model.predict(X_train)
            pred_val = model.predict(X_validation)

            train_metrics = calculate_metrics(
                y_train,
                pred_train,
            )

            val_metrics = calculate_metrics(
                y_validation,
                pred_val,
            )

            train_runs.append({
                "seed": seed,
                **train_metrics,
            })

            runs.append({
                "seed": seed,
                **val_metrics,
            })

            predictions.append(pred_val)
            train_predictions.append(pred_train)

            fitted_pipeline = Pipeline([
                ("preprocessor", preprocessor),
                ("model", model),
            ])

            joblib.dump(
                fitted_pipeline,
                output_dir / f"seed_{seed}.joblib",
                compress=3,
            )

            print(
                json.dumps(val_metrics, indent=2),
                flush=True,
            )

            del fitted_pipeline, model

        metrics_df = pd.DataFrame(runs)

        metrics_df.to_csv(
            output_dir / "validation_metrics_by_seed.csv",
            index=False,
        )

        pd.DataFrame(train_runs).to_csv(
            output_dir / "train_metrics_by_seed.csv",
            index=False,
        )

        prediction_matrix = np.stack(
            predictions,
            axis=0,
        )

        ensemble_prediction = prediction_matrix.mean(
            axis=0
        )

        ensemble_metrics = calculate_metrics(
            y_validation,
            ensemble_prediction,
        )

        prediction_rows = validation_df[[
            "dbaasp_id",
            "sequence",
            "ncbi_species_taxid",
            "peptide_group_id",
            TARGET_COLUMN,
        ]].copy()

        for seed, pred in zip(
            REFERENCE_SEEDS,
            predictions,
        ):
            prediction_rows[f"prediction_seed_{seed}"] = pred

        prediction_rows["prediction_mean"] = (
            ensemble_prediction
        )

        prediction_rows["prediction_sd_across_seeds"] = (
            prediction_matrix.std(axis=0, ddof=1)
        )

        prediction_rows.to_csv(
            output_dir / "validation_deep_ensemble_predictions.csv",
            index=False,
        )

        metric_names = ("mae", "rmse", "r2", "spearman")

        summary = {
            **config,
            "deterministic": False,
            "num_seeds": len(REFERENCE_SEEDS),
            "unique_fits": len(runs),
            "train_observations": len(train_df),
            "validation_observations": len(validation_df),
            "mean_validation_metrics": {
                k: float(metrics_df[k].mean())
                for k in metric_names
            },
            "sd_validation_metrics": {
                k: float(metrics_df[k].std(ddof=1))
                for k in metric_names
            },
            "mean_validation_mae": float(
                metrics_df["mae"].mean()
            ),
            "sd_validation_mae_across_seeds": float(
                metrics_df["mae"].std(ddof=1)
            ),
            "ensemble_validation_metrics": ensemble_metrics,
            "test_evaluated": False,
            "note": (
                "Five separately fitted forests under fixed "
                "hyperparameters and a fixed dataset split. "
                "Seed variability is not population uncertainty."
            ),
        }

        results = {
            **config,
            "seed_metrics": runs,
            "metrics": {
                "train": calculate_metrics(
                    y_train,
                    np.stack(train_predictions).mean(axis=0),
                ),
                "validation": ensemble_metrics,
            },
        }

        (output_dir / "metrics.json").write_text(
            json.dumps(results, indent=2) + "\n"
        )

        (output_dir / "validation_summary.json").write_text(
            json.dumps(summary, indent=2) + "\n"
        )

        print("\n===== FIVE-SEED RESULTS =====")

        print(
            json.dumps(summary, indent=2),
            flush=True,
        )

        print("RF_FIVE_SEED_VALIDATION: PASS")

        return

    # --------------------------------------------------
    # Hyperparameter selection using validation only
    # --------------------------------------------------

    search_results = []

    best_model = None
    best_parameters = None
    best_validation_mae = np.inf

    for index, parameters in enumerate(
        PARAMETER_GRID,
        start=1,
    ):
        print(
            f"\nConfiguration "
            f"{index}/{len(PARAMETER_GRID)}"
        )

        print(
            f"  max_depth: "
            f"{parameters['max_depth']}"
        )
        print(
            f"  min_samples_leaf: "
            f"{parameters['min_samples_leaf']}"
        )
        print(
            f"  max_features: "
            f"{parameters['max_features']}"
        )

        model = RandomForestRegressor(
            n_estimators=args.n_estimators,
            max_depth=parameters[
                "max_depth"
            ],
            min_samples_leaf=parameters[
                "min_samples_leaf"
            ],
            max_features=parameters[
                "max_features"
            ],
            random_state=RANDOM_STATE,
            n_jobs=n_jobs,
        )

        model.fit(
            X_train,
            y_train,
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

        result = {
            **parameters,
            **validation_metrics,
        }

        search_results.append(
            result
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

            best_parameters = (
                parameters.copy()
            )

            best_model = model

    if best_model is None:
        raise RuntimeError(
            "No Random Forest model was fitted."
        )

    # --------------------------------------------------
    # Development metrics for selected model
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

    if args.include_test:
        X_test = (
            preprocessor.transform(
                test_df
            )
        )

        y_test = (
            test_df[TARGET_COLUMN]
            .to_numpy(
                dtype=float
            )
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

    print(
        "\nBEST MODEL"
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
    # Save fitted preprocessing + selected model
    # --------------------------------------------------

    output_dir = (
        args.output_root
        / args.mode
        / "random_forest"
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

    fitted_pipeline = Pipeline(
        steps=[
            (
                "preprocessor",
                preprocessor,
            ),
            (
                "model",
                best_model,
            ),
        ]
    )

    joblib.dump(
        fitted_pipeline,
        model_path,
    )

    results = {
        "model_type": "random_forest",
        "context": args.context,
        "target": TARGET_COLUMN,
        "input_dataset": str(
            args.input
        ),
        "random_state": RANDOM_STATE,
        "n_estimators": args.n_estimators,
        "n_jobs": n_jobs,
        "numeric_features": numeric_features,
        "categorical_features": categorical_features,
        "transformed_feature_count": int(
            X_train.shape[1]
        ),
        "parameter_search": search_results,
        "best_parameters": best_parameters,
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