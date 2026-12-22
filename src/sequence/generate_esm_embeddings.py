import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import transformers
from transformers import AutoModel, AutoTokenizer


DEFAULT_INPUT = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)

DEFAULT_OUTPUT = Path(
    "artifacts/embeddings/esm2_t30_150M_mean.npz"
)

DEFAULT_MODEL = "facebook/esm2_t30_150M_UR50D"

CANONICAL_AMINO_ACIDS = set(
    "ACDEFGHIKLMNPQRSTVWY"
)


def calculate_sha256(
    path: Path,
) -> str:
    """
    Calculate SHA256 checksum of the input dataset.
    """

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
    """
    Validate that all sequences contain only the
    20 canonical amino acids.
    """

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
        example = invalid[0]

        raise ValueError(
            "Non-canonical sequence found. "
            f"Example: {example[0]} "
            f"with characters "
            f"{sorted(example[1])}"
        )


def mean_pool_residues(
    hidden_states: torch.Tensor,
    attention_mask: torch.Tensor,
    special_tokens_mask: torch.Tensor,
) -> tuple[torch.Tensor, torch.Tensor]:
    """
    Mean-pool amino-acid residue embeddings.

    Padding and all tokenizer special tokens are excluded.
    """

    residue_mask = (
        attention_mask.bool()
        & ~special_tokens_mask.bool()
    )

    expanded_mask = (
        residue_mask
        .unsqueeze(-1)
    )

    residue_counts = (
        residue_mask
        .sum(dim=1)
    )

    summed_embeddings = (
        hidden_states
        * expanded_mask
    ).sum(
        dim=1
    )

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


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Generate mean-pooled frozen ESM-2 "
            "embeddings for unique peptide sequences."
        )
    )

    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
    )

    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
    )

    parser.add_argument(
        "--model",
        type=str,
        default=DEFAULT_MODEL,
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
            "Optional number of unique sequences to process. "
            "Useful for smoke tests."
        ),
    )

    args = parser.parse_args()

    # --------------------------------------------------
    # Device
    # --------------------------------------------------

    if not torch.cuda.is_available():
        raise RuntimeError(
            "CUDA GPU not available. "
            "Run this script on a GPU node."
        )

    device = torch.device(
        "cuda"
    )

    print(
        "\nESM-2 Embedding Generation"
    )
    print(
        "--------------------------"
    )
    print(
        f"GPU: {torch.cuda.get_device_name(0)}"
    )
    print(
        f"PyTorch: {torch.__version__}"
    )
    print(
        f"CUDA runtime: {torch.version.cuda}"
    )
    print(
        f"Transformers: "
        f"{transformers.__version__}"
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
            "Stored sequence_length does not match "
            "the actual sequence length."
        )

    validate_sequences(
        sequences
    )

    # Sorting by length reduces padding within batches.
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
                "--limit must be greater than zero."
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
        f"Minimum length: "
        f"{sequences['sequence_length'].min()}"
    )
    print(
        f"Maximum length: "
        f"{sequences['sequence_length'].max()}"
    )

    # --------------------------------------------------
    # Load ESM-2
    # --------------------------------------------------

    print(
        f"\nLoading model:"
        f"\n  {args.model}"
    )

    tokenizer = (
        AutoTokenizer
        .from_pretrained(
            args.model
        )
    )

    model = (
        AutoModel
        .from_pretrained(
            args.model
        )
        .to(device)
    )

    model.eval()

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

        print(
            f"Approximate maximum residue length: "
            f"{max_residue_length}"
        )

        if (
            sequences["sequence_length"].max()
            > max_residue_length
        ):
            raise ValueError(
                "At least one sequence exceeds "
                "the model position limit."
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

    torch.cuda.reset_peak_memory_stats()

    print(
        f"\nBatch size: "
        f"{args.batch_size}"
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

        expected_lengths = torch.tensor(
            batch[
                "sequence_length"
            ].to_numpy(),
            device=device,
            dtype=torch.long,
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
            key: value.to(
                device
            )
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
                "Tokenized residue counts do not "
                "match peptide sequence lengths."
            )

        embeddings[
            start:end
        ] = (
            pooled
            .cpu()
            .numpy()
            .astype(
                np.float32
            )
        )

        if (
            end == n_sequences
            or end % 1000
            < args.batch_size
        ):
            print(
                f"Embedded "
                f"{end:,}/{n_sequences:,}"
            )

    # --------------------------------------------------
    # Final checks
    # --------------------------------------------------

    if not np.isfinite(
        embeddings
    ).all():
        raise RuntimeError(
            "Non-finite values detected "
            "in ESM embeddings."
        )

    peak_memory_gb = (
        torch.cuda.max_memory_allocated()
        / 1024**3
    )

    print(
        f"\nEmbedding matrix: "
        f"{embeddings.shape}"
    )
    print(
        f"Peak CUDA memory: "
        f"{peak_memory_gb:.2f} GB"
    )

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    args.output.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    np.savez_compressed(
        args.output,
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
        "model_name": args.model,
        "pooling": (
            "mean residue embedding, excluding "
            "special tokens and padding"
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
        "input_dataset": str(
            args.input
        ),
        "input_sha256": calculate_sha256(
            args.input
        ),
        "output_file": str(
            args.output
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
        ),
        "peak_cuda_memory_gb": (
            peak_memory_gb
        ),
    }

    metadata_path = (
        args.output
        .with_suffix(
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
        f"  {args.output}"
    )
    print(
        f"  {metadata_path}"
    )
    print(
        f"  NPZ size: "
        f"{args.output.stat().st_size / 1024**2:.2f} MB"
    )


if __name__ == "__main__":
    main()