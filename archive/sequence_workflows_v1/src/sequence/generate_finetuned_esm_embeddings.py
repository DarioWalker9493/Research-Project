import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import transformers
from transformers import AutoModel, AutoTokenizer


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_CHECKPOINT_ROOT = Path(
    "artifacts/esm_finetune_final_150m"
)

DEFAULT_OUTPUT_ROOT = Path(
    "artifacts/embeddings"
)

CONTEXTS = [
    "none",
    "gram",
    "species",
]

CANONICAL_AMINO_ACIDS = set(
    "ACDEFGHIKLMNPQRSTVWY"
)


def calculate_sha256(path: Path) -> str:
    sha256 = hashlib.sha256()

    with path.open("rb") as file:
        for chunk in iter(
            lambda: file.read(1024 * 1024),
            b"",
        ):
            sha256.update(chunk)

    return sha256.hexdigest()


def validate_sequences(
    sequences: pd.DataFrame,
) -> None:
    invalid = []

    for sequence in sequences["sequence"]:
        invalid_characters = (
            set(sequence)
            - CANONICAL_AMINO_ACIDS
        )

        if invalid_characters:
            invalid.append(
                (
                    sequence,
                    invalid_characters,
                )
            )

    if invalid:
        sequence, characters = invalid[0]

        raise ValueError(
            "Non-canonical sequence found. "
            f"Example: {sequence} with characters "
            f"{sorted(characters)}"
        )


def mean_pool_residues(
    hidden_states: torch.Tensor,
    attention_mask: torch.Tensor,
    special_tokens_mask: torch.Tensor,
) -> tuple[
    torch.Tensor,
    torch.Tensor,
]:
    residue_mask = (
        attention_mask.bool()
        & ~special_tokens_mask.bool()
    )

    residue_counts = (
        residue_mask.sum(dim=1)
    )

    summed_embeddings = (
        hidden_states
        * residue_mask
        .unsqueeze(-1)
    ).sum(dim=1)

    pooled_embeddings = (
        summed_embeddings
        / residue_counts
        .clamp_min(1)
        .unsqueeze(-1)
    )

    return (
        pooled_embeddings,
        residue_counts,
    )


def resolve_device(
    requested_device: str,
) -> torch.device:
    if requested_device == "cuda":
        if not torch.cuda.is_available():
            raise RuntimeError(
                "CUDA was requested but "
                "no CUDA GPU is available."
            )

        return torch.device("cuda")

    if requested_device == "cpu":
        return torch.device("cpu")

    if requested_device == "auto":
        if torch.cuda.is_available():
            return torch.device("cuda")

        return torch.device("cpu")

    raise ValueError(
        f"Unknown device: {requested_device}"
    )


def determine_cpu_threads(
    requested_threads: int | None,
) -> int:
    if requested_threads is not None:
        if requested_threads < 1:
            raise ValueError(
                "--cpu-threads must be >= 1."
            )

        return requested_threads

    slurm_threads = os.environ.get(
        "SLURM_CPUS_PER_TASK"
    )

    if slurm_threads is not None:
        return max(
            1,
            int(slurm_threads),
        )

    return max(
        1,
        os.cpu_count() or 1,
    )


def configure_cpu(
    cpu_threads: int,
) -> None:
    torch.set_num_threads(
        cpu_threads
    )

    interop_threads = min(
        4,
        cpu_threads,
    )

    try:
        torch.set_num_interop_threads(
            interop_threads
        )
    except RuntimeError:
        # Can only be set before parallel work
        # has started. Safe to continue if the
        # runtime already initialized it.
        pass


def load_finetuned_backbone(
    checkpoint_path: Path,
    device: torch.device,
):
    if not checkpoint_path.exists():
        raise FileNotFoundError(
            "Fine-tuned checkpoint "
            f"not found: {checkpoint_path}"
        )

    checkpoint = torch.load(
        checkpoint_path,
        map_location="cpu",
        weights_only=False,
    )

    required_keys = {
        "trainable_state_dict",
        "model_name",
        "context",
        "unfreeze_last_n_layers",
    }

    missing_keys = (
        required_keys
        - set(checkpoint.keys())
    )

    if missing_keys:
        raise KeyError(
            "Checkpoint is missing "
            "required keys: "
            f"{sorted(missing_keys)}"
        )

    model_name = str(
        checkpoint["model_name"]
    )

    print(
        "\nLoading pretrained backbone:"
    )
    print(
        f"  {model_name}"
    )

    model = AutoModel.from_pretrained(
        model_name
    )

    model_state = (
        model.state_dict()
    )

    trainable_state = (
        checkpoint[
            "trainable_state_dict"
        ]
    )

    backbone_state = {}
    ignored_non_backbone = []

    for name, tensor in (
        trainable_state.items()
    ):
        if not name.startswith("esm."):
            ignored_non_backbone.append(
                name
            )
            continue

        backbone_name = (
            name.removeprefix("esm.")
        )

        if backbone_name not in model_state:
            raise KeyError(
                "Fine-tuned ESM parameter "
                "not found in reconstructed "
                f"backbone: {backbone_name}"
            )

        if (
            model_state[
                backbone_name
            ].shape
            != tensor.shape
        ):
            raise ValueError(
                "Shape mismatch for "
                f"{backbone_name}: "
                f"{tuple(model_state[backbone_name].shape)} "
                "vs "
                f"{tuple(tensor.shape)}"
            )

        backbone_state[
            backbone_name
        ] = tensor

    if not backbone_state:
        raise RuntimeError(
            "No ESM backbone parameters "
            "found in checkpoint."
        )

    load_result = (
        model.load_state_dict(
            backbone_state,
            strict=False,
        )
    )

    if load_result.unexpected_keys:
        raise RuntimeError(
            "Unexpected checkpoint "
            "parameters: "
            f"{load_result.unexpected_keys}"
        )

    model = model.to(device)

    model.eval()

    for parameter in model.parameters():
        parameter.requires_grad = False

    print(
        f"Fine-tune context: "
        f"{checkpoint['context']}"
    )

    print(
        "Unfrozen ESM layers during training: "
        f"{checkpoint['unfreeze_last_n_layers']}"
    )

    print(
        f"Restored ESM tensors: "
        f"{len(backbone_state):,}"
    )

    print(
        "Ignored non-backbone tensors: "
        f"{len(ignored_non_backbone):,}"
    )

    return (
        model,
        checkpoint,
        len(backbone_state),
        len(ignored_non_backbone),
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Generate mean-pooled ESM-2 "
            "embeddings from a MIC-fine-tuned "
            "ESM backbone."
        )
    )

    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
    )

    parser.add_argument(
        "--checkpoint-root",
        type=Path,
        default=DEFAULT_CHECKPOINT_ROOT,
    )

    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
    )

    parser.add_argument(
        "--context",
        choices=CONTEXTS,
        required=True,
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
        default=32,
    )

    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help=(
            "Optional number of unique "
            "sequences to process. "
            "Useful for smoke tests."
        ),
    )

    args = parser.parse_args()

    if args.batch_size < 1:
        raise ValueError(
            "--batch-size must be >= 1."
        )

    device = resolve_device(
        args.device
    )

    cpu_threads = (
        determine_cpu_threads(
            args.cpu_threads
        )
    )

    if device.type == "cpu":
        configure_cpu(
            cpu_threads
        )

    checkpoint_path = (
        args.checkpoint_root
        / args.context
        / "model.pt"
    )

    output_path = (
        args.output_root
        / (
            "esm2_t30_150M_"
            f"finetuned_{args.context}_"
            "mean.npz"
        )
    )

    print(
        "\nFine-tuned ESM-2 "
        "Embedding Generation"
    )
    print(
        "================================"
    )

    print(
        f"Context: {args.context}"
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
        f"PyTorch: {torch.__version__}"
    )

    print(
        f"Transformers: "
        f"{transformers.__version__}"
    )

    print(
        f"Checkpoint:\n  "
        f"{checkpoint_path}"
    )

    # --------------------------------------------------
    # Load unique sequences
    # --------------------------------------------------

    df = pd.read_csv(
        args.input,
        usecols=[
            "sequence",
            "sequence_length",
        ],
    )

    sequences = (
        df
        .drop_duplicates(
            subset="sequence"
        )
        .copy()
    )

    sequences["sequence"] = (
        sequences["sequence"]
        .astype(str)
    )

    calculated_lengths = (
        sequences["sequence"]
        .str.len()
    )

    if not np.array_equal(
        calculated_lengths.to_numpy(),
        sequences[
            "sequence_length"
        ].to_numpy(),
    ):
        raise ValueError(
            "Stored sequence_length "
            "does not match actual "
            "sequence length."
        )

    validate_sequences(
        sequences
    )

    sequences = (
        sequences
        .sort_values(
            [
                "sequence_length",
                "sequence",
            ]
        )
        .reset_index(
            drop=True
        )
    )

    if args.limit is not None:
        if args.limit <= 0:
            raise ValueError(
                "--limit must be "
                "greater than zero."
            )

        sequences = (
            sequences
            .head(args.limit)
            .copy()
        )

    n_sequences = len(
        sequences
    )

    print(
        f"\nUnique sequences: "
        f"{n_sequences:,}"
    )

    print(
        "Length range: "
        f"{sequences['sequence_length'].min()}"
        "–"
        f"{sequences['sequence_length'].max()}"
    )

    # --------------------------------------------------
    # Load fine-tuned ESM
    # --------------------------------------------------

    (
        model,
        checkpoint,
        restored_tensor_count,
        ignored_tensor_count,
    ) = load_finetuned_backbone(
        checkpoint_path=checkpoint_path,
        device=device,
    )

    model_name = str(
        checkpoint["model_name"]
    )

    if (
        str(checkpoint["context"])
        != args.context
    ):
        raise ValueError(
            "Requested context does not "
            "match checkpoint context."
        )

    tokenizer = (
        AutoTokenizer.from_pretrained(
            model_name
        )
    )

    embedding_dimension = int(
        model.config.hidden_size
    )

    print(
        f"Embedding dimension: "
        f"{embedding_dimension}"
    )

    max_positions = getattr(
        model.config,
        "max_position_embeddings",
        None,
    )

    if max_positions is not None:
        max_residue_length = (
            max_positions - 2
        )

        if (
            sequences[
                "sequence_length"
            ].max()
            > max_residue_length
        ):
            raise ValueError(
                "At least one sequence "
                "exceeds the ESM position limit."
            )

    # --------------------------------------------------
    # Generate embeddings
    # --------------------------------------------------

    embeddings = np.empty(
        (
            n_sequences,
            embedding_dimension,
        ),
        dtype=np.float32,
    )

    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats()

    print(
        f"\nBatch size: "
        f"{args.batch_size}"
    )

    start_time = (
        time.perf_counter()
    )

    for start in range(
        0,
        n_sequences,
        args.batch_size,
    ):
        end = min(
            start + args.batch_size,
            n_sequences,
        )

        batch = sequences.iloc[
            start:end
        ]

        batch_sequences = (
            batch["sequence"]
            .tolist()
        )

        expected_lengths = (
            torch.tensor(
                batch[
                    "sequence_length"
                ].to_numpy(),
                device=device,
                dtype=torch.long,
            )
        )

        encoded = tokenizer(
            batch_sequences,
            padding=True,
            truncation=False,
            add_special_tokens=True,
            return_special_tokens_mask=True,
            return_tensors="pt",
        )

        special_tokens_mask = (
            encoded.pop(
                "special_tokens_mask"
            )
            .to(device)
        )

        encoded = {
            key: value.to(device)
            for key, value
            in encoded.items()
        }

        with torch.inference_mode():
            outputs = model(
                **encoded
            )

            (
                pooled,
                residue_counts,
            ) = mean_pool_residues(
                hidden_states=(
                    outputs.last_hidden_state
                ),
                attention_mask=(
                    encoded[
                        "attention_mask"
                    ]
                ),
                special_tokens_mask=(
                    special_tokens_mask
                ),
            )

        if not torch.equal(
            residue_counts,
            expected_lengths,
        ):
            raise RuntimeError(
                "Tokenized residue counts "
                "do not match peptide "
                "sequence lengths."
            )

        embeddings[
            start:end
        ] = (
            pooled
            .float()
            .cpu()
            .numpy()
            .astype(
                np.float32,
                copy=False,
            )
        )

        if (
            end == n_sequences
            or end % 1000
            < args.batch_size
        ):
            elapsed = (
                time.perf_counter()
                - start_time
            )

            throughput = (
                end / elapsed
            )

            print(
                f"Embedded "
                f"{end:,}/{n_sequences:,} "
                f"| {throughput:.2f} seq/s"
            )

    elapsed_seconds = (
        time.perf_counter()
        - start_time
    )

    throughput = (
        n_sequences
        / elapsed_seconds
    )

    # --------------------------------------------------
    # Validation
    # --------------------------------------------------

    if not np.isfinite(
        embeddings
    ).all():
        raise RuntimeError(
            "Non-finite values detected "
            "in fine-tuned ESM embeddings."
        )

    peak_memory_gb = None

    if device.type == "cuda":
        peak_memory_gb = (
            torch.cuda
            .max_memory_allocated()
            / 1024**3
        )

    print(
        f"\nEmbedding matrix: "
        f"{embeddings.shape}"
    )

    print(
        f"Elapsed: "
        f"{elapsed_seconds / 60:.2f} min"
    )

    print(
        f"Throughput: "
        f"{throughput:.2f} seq/s"
    )

    if peak_memory_gb is not None:
        print(
            f"Peak CUDA memory: "
            f"{peak_memory_gb:.2f} GB"
        )

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    np.savez_compressed(
        output_path,
        sequences=(
            sequences["sequence"]
            .to_numpy(
                dtype=str
            )
        ),
        sequence_lengths=(
            sequences[
                "sequence_length"
            ]
            .to_numpy(
                dtype=np.int32
            )
        ),
        embeddings=embeddings,
    )

    metadata = {
        "representation": (
            "MIC-fine-tuned ESM-2 "
            "backbone"
        ),
        "fine_tune_context": (
            args.context
        ),
        "model_name": model_name,
        "pooling": (
            "mean residue embedding, "
            "excluding special tokens "
            "and padding"
        ),
        "embedding_dimension": (
            embedding_dimension
        ),
        "number_of_sequences": (
            n_sequences
        ),
        "batch_size": (
            args.batch_size
        ),
        "device": (
            device.type
        ),
        "cpu_threads": (
            cpu_threads
            if device.type == "cpu"
            else None
        ),
        "elapsed_seconds": (
            elapsed_seconds
        ),
        "throughput_sequences_per_second": (
            throughput
        ),
        "input_dataset": str(
            args.input
        ),
        "input_sha256": (
            calculate_sha256(
                args.input
            )
        ),
        "checkpoint": str(
            checkpoint_path
        ),
        "checkpoint_sha256": (
            calculate_sha256(
                checkpoint_path
            )
        ),
        "checkpoint_context": (
            checkpoint["context"]
        ),
        "unfreeze_last_n_layers": (
            checkpoint[
                "unfreeze_last_n_layers"
            ]
        ),
        "restored_backbone_tensors": (
            restored_tensor_count
        ),
        "ignored_non_backbone_tensors": (
            ignored_tensor_count
        ),
        "output_file": str(
            output_path
        ),
        "torch_version": (
            torch.__version__
        ),
        "cuda_runtime": (
            torch.version.cuda
        ),
        "transformers_version": (
            transformers.__version__
        ),
        "gpu": (
            torch.cuda.get_device_name(0)
            if device.type == "cuda"
            else None
        ),
        "peak_cuda_memory_gb": (
            peak_memory_gb
        ),
    }

    metadata_path = (
        output_path.with_suffix(
            ".metadata.json"
        )
    )

    with metadata_path.open(
        "w",
        encoding="utf-8",
    ) as file:
        json.dump(
            metadata,
            file,
            indent=2,
        )

    print(
        "\nSaved:"
    )

    print(
        f"  {output_path}"
    )

    print(
        f"  {metadata_path}"
    )

    print(
        f"  NPZ size: "
        f"{output_path.stat().st_size / 1024**2:.2f} MB"
    )


if __name__ == "__main__":
    main()