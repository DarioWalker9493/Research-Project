import argparse
import json
import random
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
import transformers
from scipy.stats import spearmanr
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
from torch.utils.data import (
    DataLoader,
    Dataset,
)
from transformers import (
    AutoModel,
    AutoTokenizer,
)


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/esm_finetune"
)

DEFAULT_MODEL_NAME = (
    "facebook/esm2_t30_150M_UR50D"
)

TARGET_COLUMN = "log10_mic_ug_ml"

RANDOM_STATE = 42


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


class MICDataset(Dataset):
    def __init__(
        self,
        sequences: list[str],
        auxiliary_features: np.ndarray,
        targets: np.ndarray,
    ) -> None:
        self.sequences = sequences

        self.auxiliary_features = (
            torch.from_numpy(
                auxiliary_features
            )
        )

        self.targets = torch.from_numpy(
            targets
        )

    def __len__(self) -> int:
        return len(
            self.sequences
        )

    def __getitem__(
        self,
        index: int,
    ):
        return (
            self.sequences[index],
            self.auxiliary_features[
                index
            ],
            self.targets[index],
        )


class AttentionPooling(nn.Module):
    def __init__(
        self,
        hidden_dimension: int,
        attention_dimension: int = 128,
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

        attention_weights = (
            torch.softmax(
                scores,
                dim=1,
            )
        )

        pooled = torch.sum(
            hidden_states
            * attention_weights.unsqueeze(
                -1
            ),
            dim=1,
        )

        return pooled


class FineTunedESMRegressor(
    nn.Module
):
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

        self.esm = (
            AutoModel.from_pretrained(
                model_name
            )
        )

        hidden_dimension = int(
            self.esm.config.hidden_size
        )

        self._configure_fine_tuning(
            unfreeze_last_n_layers
        )

        self.pooling = AttentionPooling(
            hidden_dimension=(
                hidden_dimension
            ),
            attention_dimension=(
                attention_dimension
            ),
        )

        self.peptide_normalization = (
            nn.LayerNorm(
                hidden_dimension
            )
        )

        self.auxiliary_network = (
            nn.Sequential(
                nn.Linear(
                    auxiliary_dimension,
                    auxiliary_hidden_dimension,
                ),
                nn.GELU(),
                nn.Dropout(
                    dropout
                ),
            )
        )

        fusion_dimension = (
            hidden_dimension
            + auxiliary_hidden_dimension
        )

        layers = []

        previous_dimension = (
            fusion_dimension
        )

        for hidden_size in (
            hidden_dimensions
        ):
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

            previous_dimension = (
                hidden_size
            )

        layers.append(
            nn.Linear(
                previous_dimension,
                1,
            )
        )

        self.regression_head = (
            nn.Sequential(
                *layers
            )
        )

    def _configure_fine_tuning(
        self,
        unfreeze_last_n_layers: int,
    ) -> None:
        for parameter in (
            self.esm.parameters()
        ):
            parameter.requires_grad = (
                False
            )

        if not hasattr(
            self.esm,
            "encoder",
        ):
            raise RuntimeError(
                "ESM model has no encoder attribute."
            )

        if not hasattr(
            self.esm.encoder,
            "layer",
        ):
            raise RuntimeError(
                "ESM encoder has no layer attribute."
            )

        encoder_layers = (
            self.esm.encoder.layer
        )

        total_layers = len(
            encoder_layers
        )

        if (
            unfreeze_last_n_layers
            < 1
            or unfreeze_last_n_layers
            > total_layers
        ):
            raise ValueError(
                "unfreeze_last_n_layers "
                f"must be between 1 and "
                f"{total_layers}."
            )

        for layer in (
            encoder_layers[
                -unfreeze_last_n_layers:
            ]
        ):
            for parameter in (
                layer.parameters()
            ):
                parameter.requires_grad = (
                    True
                )

        if hasattr(
            self.esm.encoder,
            "emb_layer_norm_after",
        ):
            for parameter in (
                self.esm.encoder
                .emb_layer_norm_after
                .parameters()
            ):
                parameter.requires_grad = (
                    True
                )

    def forward(
        self,
        input_ids: torch.Tensor,
        attention_mask: torch.Tensor,
        residue_mask: torch.Tensor,
        auxiliary_features: (
            torch.Tensor
        ),
    ) -> torch.Tensor:
        outputs = self.esm(
            input_ids=input_ids,
            attention_mask=(
                attention_mask
            ),
        )

        residue_representations = (
            outputs.last_hidden_state
        )

        peptide_representation = (
            self.pooling(
                hidden_states=(
                    residue_representations
                ),
                residue_mask=(
                    residue_mask
                ),
            )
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

        prediction = (
            self.regression_head(
                combined
            )
            .squeeze(-1)
        )

        return prediction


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
        "n": int(
            len(y_true)
        ),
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
            mae
            / np.log10(2)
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
            .fillna("MISSING")
            .astype(str)
        )

    return categorical


def prepare_auxiliary_features(
    train_df: pd.DataFrame,
    validation_df: pd.DataFrame,
    test_df: pd.DataFrame,
    context: str,
):
    categorical_columns = (
        get_categorical_columns(
            context
        )
    )

    numeric_scaler = (
        StandardScaler()
    )

    train_numeric = (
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

    validation_numeric = (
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

    encoder = OneHotEncoder(
        handle_unknown="ignore",
        sparse_output=False,
        dtype=np.float32,
    )

    train_categorical = (
        encoder.fit_transform(
            prepare_categorical_frame(
                train_df,
                categorical_columns,
            )
        )
    )

    validation_categorical = (
        encoder.transform(
            prepare_categorical_frame(
                validation_df,
                categorical_columns,
            )
        )
    )

    train_features = np.concatenate(
        [
            train_numeric,
            train_categorical,
        ],
        axis=1,
    ).astype(
        np.float32,
        copy=False,
    )

    validation_features = (
        np.concatenate(
            [
                validation_numeric,
                validation_categorical,
            ],
            axis=1,
        )
        .astype(
            np.float32,
            copy=False,
        )
    )

    test_features = None

    if len(test_df) > 0:
        test_numeric = (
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

        test_categorical = (
            encoder.transform(
                prepare_categorical_frame(
                    test_df,
                    categorical_columns,
                )
            )
        )

        test_features = (
            np.concatenate(
                [
                    test_numeric,
                    test_categorical,
                ],
                axis=1,
            )
            .astype(
                np.float32,
                copy=False,
            )
        )

    preprocessing = {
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
    }

    return (
        train_features,
        validation_features,
        test_features,
        preprocessing,
    )


def make_collate_function(
    tokenizer,
):
    def collate_function(
        batch,
    ):
        sequences = [
            item[0]
            for item in batch
        ]

        auxiliary_features = (
            torch.stack(
                [
                    item[1]
                    for item in batch
                ]
            )
        )

        targets = torch.stack(
            [
                item[2]
                for item in batch
            ]
        )

        encoded = tokenizer(
            sequences,
            padding=True,
            return_tensors="pt",
            return_special_tokens_mask=True,
        )

        attention_mask = (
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
            attention_mask
            & ~special_tokens_mask
        )

        expected_lengths = (
            torch.tensor(
                [
                    len(sequence)
                    for sequence
                    in sequences
                ],
                dtype=torch.long,
            )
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
                "Tokenizer residue count "
                "does not match peptide "
                "sequence length."
            )

        return {
            "input_ids": (
                encoded[
                    "input_ids"
                ]
            ),
            "attention_mask": (
                encoded[
                    "attention_mask"
                ]
            ),
            "residue_mask": (
                residue_mask
            ),
            "auxiliary_features": (
                auxiliary_features
            ),
            "targets": targets,
            "sequences": sequences,
        }

    return collate_function


def create_dataset(
    df: pd.DataFrame,
    auxiliary_features: np.ndarray,
) -> MICDataset:
    sequences = (
        df["sequence"]
        .astype(str)
        .tolist()
    )

    targets = (
        df[TARGET_COLUMN]
        .to_numpy(
            dtype=np.float32
        )
    )

    return MICDataset(
        sequences=sequences,
        auxiliary_features=(
            auxiliary_features
        ),
        targets=targets,
    )


def move_batch_to_device(
    batch: dict,
    device: torch.device,
):
    return (
        batch["input_ids"].to(
            device,
            non_blocking=True,
        ),
        batch[
            "attention_mask"
        ].to(
            device,
            non_blocking=True,
        ),
        batch[
            "residue_mask"
        ].to(
            device,
            non_blocking=True,
        ),
        batch[
            "auxiliary_features"
        ].to(
            device,
            non_blocking=True,
        ),
        batch["targets"].to(
            device,
            non_blocking=True,
        ),
    )


def predict(
    model: nn.Module,
    loader: DataLoader,
    device: torch.device,
    use_amp: bool,
):
    predictions = []
    targets = []

    model.eval()

    with torch.inference_mode():
        for batch in loader:
            (
                input_ids,
                attention_mask,
                residue_mask,
                auxiliary_features,
                batch_targets,
            ) = move_batch_to_device(
                batch,
                device,
            )

            with torch.autocast(
                device_type="cuda",
                dtype=torch.float16,
                enabled=use_amp,
            ):
                outputs = model(
                    input_ids=(
                        input_ids
                    ),
                    attention_mask=(
                        attention_mask
                    ),
                    residue_mask=(
                        residue_mask
                    ),
                    auxiliary_features=(
                        auxiliary_features
                    ),
                )

            predictions.append(
                outputs
                .float()
                .cpu()
                .numpy()
            )

            targets.append(
                batch_targets
                .float()
                .cpu()
                .numpy()
            )

    return (
        np.concatenate(
            targets
        ),
        np.concatenate(
            predictions
        ),
    )


def capture_trainable_state(
    model: nn.Module,
) -> dict:
    trainable_names = {
        name
        for name, parameter
        in model.named_parameters()
        if parameter.requires_grad
    }

    return {
        name: tensor
        .detach()
        .cpu()
        .clone()
        for name, tensor
        in model.state_dict().items()
        if name in trainable_names
    }


def load_trainable_state(
    model: nn.Module,
    state: dict,
) -> None:
    parameter_map = dict(
        model.named_parameters()
    )

    for name, tensor in (
        state.items()
    ):
        if name not in parameter_map:
            raise KeyError(
                f"Unknown parameter "
                f"in checkpoint: {name}"
            )

        parameter_map[name].data.copy_(
            tensor.to(
                parameter_map[
                    name
                ].device
            )
        )


def count_parameters(
    model: nn.Module,
):
    total = sum(
        parameter.numel()
        for parameter
        in model.parameters()
    )

    trainable = sum(
        parameter.numel()
        for parameter
        in model.parameters()
        if parameter.requires_grad
    )

    return total, trainable


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Partially fine-tuned ESM-2 "
            "with learned attention pooling "
            "for AMP MIC prediction."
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
        "--model-name",
        type=str,
        default=DEFAULT_MODEL_NAME,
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
        "--unfreeze-last-n-layers",
        type=int,
        default=4,
    )

    parser.add_argument(
        "--attention-dimension",
        type=int,
        default=128,
    )

    parser.add_argument(
        "--auxiliary-hidden-dimension",
        type=int,
        default=128,
    )

    parser.add_argument(
        "--hidden-dimensions",
        type=int,
        nargs="+",
        default=[
            512,
            256,
        ],
    )

    parser.add_argument(
        "--dropout",
        type=float,
        default=0.2,
    )

    parser.add_argument(
        "--esm-learning-rate",
        type=float,
        default=1e-5,
    )

    parser.add_argument(
        "--head-learning-rate",
        type=float,
        default=3e-4,
    )

    parser.add_argument(
        "--weight-decay",
        type=float,
        default=1e-4,
    )

    parser.add_argument(
        "--batch-size",
        type=int,
        default=8,
    )

    parser.add_argument(
        "--eval-batch-size",
        type=int,
        default=32,
    )

    parser.add_argument(
        "--gradient-accumulation-steps",
        type=int,
        default=4,
    )

    parser.add_argument(
        "--max-epochs",
        type=int,
        default=30,
    )

    parser.add_argument(
        "--patience",
        type=int,
        default=5,
    )

    parser.add_argument(
        "--gradient-clip",
        type=float,
        default=1.0,
    )

    parser.add_argument(
        "--seed",
        type=int,
        default=RANDOM_STATE,
    )

    parser.add_argument(
        "--max-train-rows",
        type=int,
        default=None,
    )

    parser.add_argument(
        "--max-validation-rows",
        type=int,
        default=None,
    )

    parser.add_argument(
        "--include-test",
        action="store_true",
    )

    parser.add_argument(
        "--no-amp",
        action="store_true",
    )

    args = parser.parse_args()

    if not torch.cuda.is_available():
        raise RuntimeError(
            "CUDA GPU is required."
        )

    if (
        args.gradient_accumulation_steps
        < 1
    ):
        raise ValueError(
            "gradient_accumulation_steps "
            "must be >= 1."
        )

    set_seed(
        args.seed
    )

    device = torch.device(
        "cuda"
    )

    use_amp = not args.no_amp

    # --------------------------------------------------
    # Load dataset
    # --------------------------------------------------

    df = pd.read_csv(
        args.input,
        low_memory=False,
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

    if (
        args.max_train_rows
        is not None
        and len(train_df)
        > args.max_train_rows
    ):
        train_df = (
            train_df.sample(
                n=args.max_train_rows,
                random_state=args.seed,
            )
            .sort_index()
            .copy()
        )

    if (
        args.max_validation_rows
        is not None
        and len(validation_df)
        > args.max_validation_rows
    ):
        validation_df = (
            validation_df.sample(
                n=(
                    args.max_validation_rows
                ),
                random_state=args.seed,
            )
            .sort_index()
            .copy()
        )

    if not args.include_test:
        test_df = test_df.iloc[
            0:0
        ].copy()

    # --------------------------------------------------
    # Auxiliary features
    # --------------------------------------------------

    (
        train_auxiliary,
        validation_auxiliary,
        test_auxiliary,
        preprocessing,
    ) = prepare_auxiliary_features(
        train_df=train_df,
        validation_df=(
            validation_df
        ),
        test_df=test_df,
        context=args.context,
    )

    auxiliary_dimension = int(
        train_auxiliary.shape[1]
    )

    # --------------------------------------------------
    # Tokenizer
    # --------------------------------------------------

    tokenizer = (
        AutoTokenizer.from_pretrained(
            args.model_name
        )
    )

    collate_function = (
        make_collate_function(
            tokenizer
        )
    )

    # --------------------------------------------------
    # Datasets and loaders
    # --------------------------------------------------

    train_dataset = create_dataset(
        train_df,
        train_auxiliary,
    )

    validation_dataset = (
        create_dataset(
            validation_df,
            validation_auxiliary,
        )
    )

    train_generator = (
        torch.Generator()
    )

    train_generator.manual_seed(
        args.seed
    )

    train_loader = DataLoader(
        train_dataset,
        batch_size=args.batch_size,
        shuffle=True,
        generator=train_generator,
        num_workers=0,
        pin_memory=True,
        collate_fn=collate_function,
    )

    train_evaluation_loader = (
        DataLoader(
            train_dataset,
            batch_size=(
                args.eval_batch_size
            ),
            shuffle=False,
            num_workers=0,
            pin_memory=True,
            collate_fn=(
                collate_function
            ),
        )
    )

    validation_loader = DataLoader(
        validation_dataset,
        batch_size=(
            args.eval_batch_size
        ),
        shuffle=False,
        num_workers=0,
        pin_memory=True,
        collate_fn=collate_function,
    )

    test_loader = None

    if args.include_test:
        test_dataset = create_dataset(
            test_df,
            test_auxiliary,
        )

        test_loader = DataLoader(
            test_dataset,
            batch_size=(
                args.eval_batch_size
            ),
            shuffle=False,
            num_workers=0,
            pin_memory=True,
            collate_fn=(
                collate_function
            ),
        )

    # --------------------------------------------------
    # Model
    # --------------------------------------------------

    model = FineTunedESMRegressor(
        model_name=args.model_name,
        auxiliary_dimension=(
            auxiliary_dimension
        ),
        unfreeze_last_n_layers=(
            args.unfreeze_last_n_layers
        ),
        attention_dimension=(
            args.attention_dimension
        ),
        auxiliary_hidden_dimension=(
            args.auxiliary_hidden_dimension
        ),
        hidden_dimensions=(
            args.hidden_dimensions
        ),
        dropout=args.dropout,
    ).to(device)

    (
        total_parameters,
        trainable_parameters,
    ) = count_parameters(
        model
    )

    print(
        "\nFine-tuned ESM-2 MIC model"
    )
    print(
        "--------------------------"
    )
    print(
        f"Model: {args.model_name}"
    )
    print(
        f"Context: {args.context}"
    )
    print(
        f"GPU: "
        f"{torch.cuda.get_device_name(0)}"
    )
    print(
        f"Train rows: "
        f"{len(train_df):,}"
    )
    print(
        f"Validation rows: "
        f"{len(validation_df):,}"
    )
    print(
        f"Auxiliary dimension: "
        f"{auxiliary_dimension}"
    )
    print(
        f"Unfrozen ESM layers: "
        f"{args.unfreeze_last_n_layers}"
    )
    print(
        f"Total parameters: "
        f"{total_parameters:,}"
    )
    print(
        f"Trainable parameters: "
        f"{trainable_parameters:,}"
    )
    print(
        f"Trainable fraction: "
        f"{100 * trainable_parameters / total_parameters:.2f}%"
    )
    print(
        f"Train batch size: "
        f"{args.batch_size}"
    )
    print(
        f"Gradient accumulation: "
        f"{args.gradient_accumulation_steps}"
    )
    print(
        f"Effective batch size: "
        f"{args.batch_size * args.gradient_accumulation_steps}"
    )
    print(
        f"Mixed precision: "
        f"{use_amp}"
    )

    # --------------------------------------------------
    # Optimizer
    # --------------------------------------------------

    esm_parameters = []

    head_parameters = []

    for name, parameter in (
        model.named_parameters()
    ):
        if not parameter.requires_grad:
            continue

        if name.startswith(
            "esm."
        ):
            esm_parameters.append(
                parameter
            )
        else:
            head_parameters.append(
                parameter
            )

    optimizer = torch.optim.AdamW(
        [
            {
                "params": (
                    esm_parameters
                ),
                "lr": (
                    args.esm_learning_rate
                ),
            },
            {
                "params": (
                    head_parameters
                ),
                "lr": (
                    args.head_learning_rate
                ),
            },
        ],
        weight_decay=(
            args.weight_decay
        ),
    )

    loss_function = nn.MSELoss()

    scaler = torch.amp.GradScaler(
        "cuda",
        enabled=use_amp,
    )

    # --------------------------------------------------
    # Training
    # --------------------------------------------------

    best_validation_mae = np.inf
    best_epoch = None
    best_state = None

    epochs_without_improvement = 0

    history = []

    trainable_parameter_list = [
        parameter
        for parameter
        in model.parameters()
        if parameter.requires_grad
    ]

    for epoch in range(
        1,
        args.max_epochs + 1,
    ):
        model.train()

        optimizer.zero_grad(
            set_to_none=True
        )

        running_loss = 0.0
        observations = 0

        for batch_index, batch in (
            enumerate(
                train_loader,
                start=1,
            )
        ):
            (
                input_ids,
                attention_mask,
                residue_mask,
                auxiliary_features,
                targets,
            ) = move_batch_to_device(
                batch,
                device,
            )

            with torch.autocast(
                device_type="cuda",
                dtype=torch.float16,
                enabled=use_amp,
            ):
                outputs = model(
                    input_ids=(
                        input_ids
                    ),
                    attention_mask=(
                        attention_mask
                    ),
                    residue_mask=(
                        residue_mask
                    ),
                    auxiliary_features=(
                        auxiliary_features
                    ),
                )

                raw_loss = (
                    loss_function(
                        outputs,
                        targets,
                    )
                )

                loss = (
                    raw_loss
                    / args.gradient_accumulation_steps
                )

            scaler.scale(
                loss
            ).backward()

            should_step = (
                batch_index
                % args.gradient_accumulation_steps
                == 0
                or batch_index
                == len(train_loader)
            )

            if should_step:
                scaler.unscale_(
                    optimizer
                )

                torch.nn.utils.clip_grad_norm_(
                    trainable_parameter_list,
                    max_norm=(
                        args.gradient_clip
                    ),
                )

                scaler.step(
                    optimizer
                )

                scaler.update()

                optimizer.zero_grad(
                    set_to_none=True
                )

            batch_size = (
                targets.shape[0]
            )

            running_loss += (
                raw_loss.item()
                * batch_size
            )

            observations += (
                batch_size
            )

        (
            validation_targets,
            validation_predictions,
        ) = predict(
            model=model,
            loader=validation_loader,
            device=device,
            use_amp=use_amp,
        )

        validation_metrics = (
            calculate_metrics(
                y_true=(
                    validation_targets
                ),
                y_pred=(
                    validation_predictions
                ),
            )
        )

        train_mse = (
            running_loss
            / observations
        )

        history.append(
            {
                "epoch": epoch,
                "train_mse": (
                    train_mse
                ),
                "validation_mae": (
                    validation_metrics[
                        "mae"
                    ]
                ),
                "validation_rmse": (
                    validation_metrics[
                        "rmse"
                    ]
                ),
                "validation_r2": (
                    validation_metrics[
                        "r2"
                    ]
                ),
                "validation_spearman": (
                    validation_metrics[
                        "spearman"
                    ]
                ),
            }
        )

        print(
            f"Epoch {epoch:3d} | "
            f"train MSE "
            f"{train_mse:.4f} | "
            f"val MAE "
            f"{validation_metrics['mae']:.4f} | "
            f"RMSE "
            f"{validation_metrics['rmse']:.4f} | "
            f"R2 "
            f"{validation_metrics['r2']:.4f} | "
            f"Spearman "
            f"{validation_metrics['spearman']:.4f}"
        )

        if (
            validation_metrics["mae"]
            < best_validation_mae
        ):
            best_validation_mae = (
                validation_metrics[
                    "mae"
                ]
            )

            best_epoch = epoch

            best_state = (
                capture_trainable_state(
                    model
                )
            )

            epochs_without_improvement = 0

        else:
            epochs_without_improvement += 1

        if (
            epochs_without_improvement
            >= args.patience
        ):
            print(
                "\nEarly stopping at "
                f"epoch {epoch}."
            )
            break

    if best_state is None:
        raise RuntimeError(
            "No valid model checkpoint "
            "was recorded."
        )

    load_trainable_state(
        model,
        best_state,
    )

    # --------------------------------------------------
    # Final train and validation metrics
    # --------------------------------------------------

    (
        train_targets,
        train_predictions,
    ) = predict(
        model=model,
        loader=(
            train_evaluation_loader
        ),
        device=device,
        use_amp=use_amp,
    )

    (
        validation_targets,
        validation_predictions,
    ) = predict(
        model=model,
        loader=validation_loader,
        device=device,
        use_amp=use_amp,
    )

    metrics = {
        "train": calculate_metrics(
            y_true=train_targets,
            y_pred=train_predictions,
        ),
        "validation": (
            calculate_metrics(
                y_true=(
                    validation_targets
                ),
                y_pred=(
                    validation_predictions
                ),
            )
        ),
    }

    test_predictions = None

    if args.include_test:
        (
            test_targets,
            test_predictions,
        ) = predict(
            model=model,
            loader=test_loader,
            device=device,
            use_amp=use_amp,
        )

        metrics["test"] = (
            calculate_metrics(
                y_true=test_targets,
                y_pred=test_predictions,
            )
        )

    # --------------------------------------------------
    # Report
    # --------------------------------------------------

    print(
        "\nBEST MODEL"
    )
    print(
        f"  Best epoch: "
        f"{best_epoch}"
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

    history_path = (
        output_dir
        / "training_history.csv"
    )

    validation_predictions_path = (
        output_dir
        / "validation_predictions.csv"
    )

    torch.save(
        {
            "trainable_state_dict": (
                best_state
            ),
            "model_name": (
                args.model_name
            ),
            "context": (
                args.context
            ),
            "auxiliary_dimension": (
                auxiliary_dimension
            ),
            "unfreeze_last_n_layers": (
                args.unfreeze_last_n_layers
            ),
            "attention_dimension": (
                args.attention_dimension
            ),
            "auxiliary_hidden_dimension": (
                args.auxiliary_hidden_dimension
            ),
            "hidden_dimensions": (
                args.hidden_dimensions
            ),
            "dropout": (
                args.dropout
            ),
        },
        model_path,
    )

    joblib.dump(
        preprocessing,
        preprocessing_path,
    )

    pd.DataFrame(
        history
    ).to_csv(
        history_path,
        index=False,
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
        validation_predictions_path,
        index=False,
    )

    if args.include_test:
        test_predictions_path = (
            output_dir
            / "test_predictions.csv"
        )

        test_output = (
            test_df[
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

        test_output[
            "prediction"
        ] = test_predictions

        test_output[
            "residual"
        ] = (
            test_output[
                TARGET_COLUMN
            ]
            - test_output[
                "prediction"
            ]
        )

        test_output.to_csv(
            test_predictions_path,
            index=False,
        )

    results = {
        "model_type": (
            "partially_finetuned_esm2_attention_pooling"
        ),
        "model_name": (
            args.model_name
        ),
        "context": args.context,
        "target": TARGET_COLUMN,
        "best_epoch": best_epoch,
        "unfreeze_last_n_layers": (
            args.unfreeze_last_n_layers
        ),
        "attention_dimension": (
            args.attention_dimension
        ),
        "auxiliary_dimension": (
            auxiliary_dimension
        ),
        "auxiliary_hidden_dimension": (
            args.auxiliary_hidden_dimension
        ),
        "hidden_dimensions": (
            args.hidden_dimensions
        ),
        "dropout": args.dropout,
        "esm_learning_rate": (
            args.esm_learning_rate
        ),
        "head_learning_rate": (
            args.head_learning_rate
        ),
        "weight_decay": (
            args.weight_decay
        ),
        "batch_size": (
            args.batch_size
        ),
        "gradient_accumulation_steps": (
            args.gradient_accumulation_steps
        ),
        "effective_batch_size": (
            args.batch_size
            * args.gradient_accumulation_steps
        ),
        "total_parameters": (
            total_parameters
        ),
        "trainable_parameters": (
            trainable_parameters
        ),
        "torch_version": (
            torch.__version__
        ),
        "transformers_version": (
            transformers.__version__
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
        f"  {history_path}"
    )
    print(
        f"  {validation_predictions_path}"
    )


if __name__ == "__main__":
    main()