import argparse
import copy
import json
import os
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from torch import nn
from torch.utils.data import DataLoader, TensorDataset

from esm_mlp import (
    CATEGORICAL_PEPTIDE_FEATURES,
    CONFIGURATIONS,
    NUMERIC_PEPTIDE_FEATURES,
    RANDOM_STATE,
    TARGET_COLUMN,
    MLPRegressor,
    calculate_metrics,
    get_categorical_columns,
    get_embedding_rows,
    predict,
    prepare_categorical_frame,
    set_seed,
)


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/finetuned_esm_mlp"
)


def resolve_device(requested: str) -> torch.device:
    if requested == "cpu":
        return torch.device("cpu")

    if requested == "cuda":
        if not torch.cuda.is_available():
            raise RuntimeError(
                "CUDA requested but no CUDA GPU is available."
            )
        return torch.device("cuda")

    if torch.cuda.is_available():
        return torch.device("cuda")

    return torch.device("cpu")


def determine_cpu_threads(
    requested: int | None,
) -> int:
    if requested is not None:
        if requested < 1:
            raise ValueError(
                "--cpu-threads must be >= 1."
            )
        return requested

    slurm_cpus = os.environ.get(
        "SLURM_CPUS_PER_TASK"
    )

    if slurm_cpus is not None:
        return int(slurm_cpus)

    return max(
        1,
        os.cpu_count() or 1,
    )


def configure_cpu(
    threads: int,
) -> None:
    torch.set_num_threads(
        threads
    )

    try:
        torch.set_num_interop_threads(
            min(4, threads)
        )
    except RuntimeError:
        pass


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "MLP regression using MIC-fine-tuned "
            "ESM-2 mean-pooled embeddings."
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
        required=True,
    )

    parser.add_argument(
        "--context",
        choices=[
            "none",
            "gram",
            "species",
        ],
        required=True,
    )

    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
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
        "--cpu-threads",
        type=int,
        default=None,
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
            "Do not use during model development."
        ),
    )

    args = parser.parse_args()

    device = resolve_device(
        args.device
    )

    cpu_threads = determine_cpu_threads(
        args.cpu_threads
    )

    if device.type == "cpu":
        configure_cpu(
            cpu_threads
        )

    set_seed(
        RANDOM_STATE
    )

    # --------------------------------------------------
    # Load dataset
    # --------------------------------------------------

    df = pd.read_csv(
        args.input,
        low_memory=False,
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

    train_df = df.loc[
        df["split"] == "train"
    ].copy()

    validation_df = df.loc[
        df["split"] == "validation"
    ].copy()

    test_df = df.loc[
        df["split"] == "test"
    ].copy()

    # --------------------------------------------------
    # Load embeddings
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
            "Embedding sequence count "
            "does not match matrix rows."
        )

    if (
        len(set(embedding_sequences))
        != len(embedding_sequences)
    ):
        raise ValueError(
            "Duplicate sequences detected "
            "in embedding artifact."
        )

    if not np.isfinite(
        embedding_matrix
    ).all():
        raise ValueError(
            "Non-finite embedding values detected."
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

    X_validation_esm = (
        get_embedding_rows(
            validation_df,
            embedding_matrix,
            sequence_to_index,
        )
    )

    esm_scaler = StandardScaler()

    X_train_esm = (
        esm_scaler
        .fit_transform(
            X_train_esm
        )
        .astype(np.float32)
    )

    X_validation_esm = (
        esm_scaler
        .transform(
            X_validation_esm
        )
        .astype(np.float32)
    )

    # --------------------------------------------------
    # Numerical peptide features
    # --------------------------------------------------

    numeric_scaler = (
        StandardScaler()
    )

    X_train_numeric = (
        numeric_scaler
        .fit_transform(
            train_df[
                NUMERIC_PEPTIDE_FEATURES
            ]
        )
        .astype(np.float32)
    )

    X_validation_numeric = (
        numeric_scaler
        .transform(
            validation_df[
                NUMERIC_PEPTIDE_FEATURES
            ]
        )
        .astype(np.float32)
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
    # Combined matrices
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

    input_dimension = int(
        X_train.shape[1]
    )

    print(
        "\nFine-tuned ESM-2 + MLP"
    )
    print(
        "----------------------"
    )
    print(
        f"Context: {args.context}"
    )
    print(
        f"Embeddings: {args.embeddings}"
    )
    print(
        f"Device: {device}"
    )

    if device.type == "cuda":
        print(
            "GPU: "
            f"{torch.cuda.get_device_name(0)}"
        )
    else:
        print(
            f"CPU threads: {cpu_threads}"
        )

    print(
        f"Train rows: {len(train_df):,}"
    )
    print(
        "Validation rows: "
        f"{len(validation_df):,}"
    )
    print(
        f"ESM dimension: "
        f"{embedding_dimension}"
    )
    print(
        "Total input features: "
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

    for config_index, config in enumerate(
        CONFIGURATIONS,
        start=1,
    ):
        set_seed(
            RANDOM_STATE
            + config_index
        )

        print(
            "\nConfiguration "
            f"{config_index}/"
            f"{len(CONFIGURATIONS)}"
        )

        for key, value in config.items():
            print(
                f"  {key}: {value}"
            )

        generator = torch.Generator()

        generator.manual_seed(
            RANDOM_STATE
            + config_index
        )

        train_loader = DataLoader(
            train_dataset,
            batch_size=args.batch_size,
            shuffle=True,
            generator=generator,
            num_workers=0,
            pin_memory=(
                device.type == "cuda"
            ),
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
        ).to(device)

        optimizer = (
            torch.optim.AdamW(
                model.parameters(),
                lr=config[
                    "learning_rate"
                ],
                weight_decay=config[
                    "weight_decay"
                ],
            )
        )

        loss_function = (
            nn.MSELoss()
        )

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
                    non_blocking=(
                        device.type
                        == "cuda"
                    ),
                )

                targets = targets.to(
                    device,
                    non_blocking=(
                        device.type
                        == "cuda"
                    ),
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
                    y_true=(
                        y_validation
                    ),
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
                or (
                    epochs_without_improvement
                    >= args.patience
                )
            ):
                print(
                    f"  Epoch {epoch:3d} | "
                    "train MSE "
                    f"{running_loss / observations:.4f} | "
                    "val MAE "
                    f"{validation_mae:.4f}"
                )

            if (
                epochs_without_improvement
                >= args.patience
            ):
                print(
                    "  Early stopping "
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
            "  Best validation MAE: "
            f"{config_metrics['mae']:.4f}"
        )
        print(
            "  Validation RMSE: "
            f"{config_metrics['rmse']:.4f}"
        )
        print(
            "  Validation R2: "
            f"{config_metrics['r2']:.4f}"
        )
        print(
            "  Validation Spearman: "
            f"{config_metrics['spearman']:.4f}"
        )

        search_results.append(
            {
                **config,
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

    # --------------------------------------------------
    # Final selected model
    # --------------------------------------------------

    if (
        best_overall_config is None
        or best_overall_state is None
    ):
        raise RuntimeError(
            "No final model selected."
        )

    best_model = MLPRegressor(
        input_dimension=(
            input_dimension
        ),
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
    ).to(device)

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
    # Optional final test
    # --------------------------------------------------

    if args.include_test:
        X_test_esm = (
            get_embedding_rows(
                test_df,
                embedding_matrix,
                sequence_to_index,
            )
        )

        X_test_esm = (
            esm_scaler
            .transform(
                X_test_esm
            )
            .astype(np.float32)
        )

        X_test_numeric = (
            numeric_scaler
            .transform(
                test_df[
                    NUMERIC_PEPTIDE_FEATURES
                ]
            )
            .astype(np.float32)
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
                X_test_numeric,
                X_test_categorical,
            ],
            axis=1,
        ).astype(
            np.float32,
            copy=False,
        )

        y_test = (
            test_df[TARGET_COLUMN]
            .to_numpy(
                dtype=np.float32
            )
        )

        test_predictions = predict(
            model=best_model,
            X=X_test,
            batch_size=args.batch_size,
            device=device,
        )

        metrics["test"] = (
            calculate_metrics(
                y_true=y_test,
                y_pred=(
                    test_predictions
                ),
            )
        )

    # --------------------------------------------------
    # Report
    # --------------------------------------------------

    print(
        "\nBEST MODEL"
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
            "  MAE:      "
            f"{split_metrics['mae']:.4f}"
        )
        print(
            "  RMSE:     "
            f"{split_metrics['rmse']:.4f}"
        )
        print(
            "  R2:       "
            f"{split_metrics['r2']:.4f}"
        )
        print(
            "  Spearman: "
            f"{split_metrics['spearman']:.4f}"
        )

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    output_dir = (
        args.output_root
        / args.context
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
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

    predictions_path = (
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
        },
        model_path,
    )

    joblib.dump(
        {
            "esm_scaler": (
                esm_scaler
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
        },
        preprocessing_path,
    )

    validation_output = (
        validation_df[
            [
                "dbaasp_id",
                "sequence",
                "ncbi_species",
                "ncbi_species_taxid",
                "gram_stain",
                TARGET_COLUMN,
            ]
        ]
        .copy()
    )

    validation_output[
        "prediction"
    ] = validation_predictions

    validation_output[
        "residual"
    ] = (
        validation_output[
            TARGET_COLUMN
        ]
        - validation_output[
            "prediction"
        ]
    )

    validation_output.to_csv(
        predictions_path,
        index=False,
    )

    results = {
        "model_type": (
            "finetuned_esm2_mean_pool_mlp"
        ),
        "context": args.context,
        "target": TARGET_COLUMN,
        "embedding_file": str(
            args.embeddings
        ),
        "input_dimension": (
            input_dimension
        ),
        "device": device.type,
        "cpu_threads": (
            cpu_threads
            if device.type == "cpu"
            else None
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
        f"  {preprocessing_path}"
    )
    print(
        f"  {metrics_path}"
    )
    print(
        f"  {predictions_path}"
    )


if __name__ == "__main__":
    main()
