from pathlib import Path

import numpy as np
import pandas as pd


INPUT_FILE = Path(
    "data/processed/mic_gram_canonical_grouped.csv"
)

OUTPUT_FILE = Path(
    "data/processed/mic_gram_canonical_sequence_split.csv"
)


RANDOM_SEED = 42

TRAIN_FRACTION = 0.80
VALIDATION_FRACTION = 0.10


def main():

    # --------------------------------------------------
    # Load grouped canonical dataset
    # --------------------------------------------------

    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    print(
        f"Input rows: "
        f"{len(df)}"
    )

    print(
        f"Unique sequences: "
        f"{df['sequence'].nunique()}"
    )

    print(
        f"Unique peptide groups: "
        f"{df['peptide_group_id'].nunique()}"
    )

    # --------------------------------------------------
    # Create sequence-level split
    #
    # All records sharing exactly the same amino-acid
    # sequence remain in the same split, even if their
    # terminal modifications or other peptide features
    # differ.
    #
    # This prevents exact sequence leakage into the
    # validation or test set.
    # --------------------------------------------------

    sequences = (
        df["sequence"]
        .dropna()
        .astype(str)
        .drop_duplicates()
        .to_numpy(
            dtype=object,
            copy=True,
        )
    )

    rng = np.random.default_rng(
        RANDOM_SEED
    )

    rng.shuffle(
        sequences
    )

    n_sequences = len(
        sequences
    )

    n_train = int(
        TRAIN_FRACTION
        * n_sequences
    )

    n_validation = int(
        VALIDATION_FRACTION
        * n_sequences
    )

    train_sequences = set(
        sequences[
            :n_train
        ]
    )

    validation_sequences = set(
        sequences[
            n_train:
            n_train + n_validation
        ]
    )

    test_sequences = set(
        sequences[
            n_train + n_validation:
        ]
    )

    # --------------------------------------------------
    # Map sequences to split
    # --------------------------------------------------

    split_mapping = {}

    for sequence in train_sequences:
        split_mapping[
            sequence
        ] = "train"

    for sequence in validation_sequences:
        split_mapping[
            sequence
        ] = "validation"

    for sequence in test_sequences:
        split_mapping[
            sequence
        ] = "test"

    df["split"] = (
        df["sequence"]
        .astype(str)
        .map(
            split_mapping
        )
    )

    # --------------------------------------------------
    # Basic QC
    # --------------------------------------------------

    if df["split"].isna().any():
        raise ValueError(
            "Some rows were not assigned to a split."
        )

    print(
        "\nRows by split:"
    )

    print(
        df["split"]
        .value_counts()
        .to_string()
    )

    print(
        "\nRow percentages:"
    )

    print(
        (
            df["split"]
            .value_counts(
                normalize=True
            )
            * 100
        )
        .round(2)
        .to_string()
    )

    print(
        "\nUnique sequences by split:"
    )

    print(
        df.groupby(
            "split"
        )[
            "sequence"
        ]
        .nunique()
        .to_string()
    )

    print(
        "\nUnique peptide groups by split:"
    )

    print(
        df.groupby(
            "split"
        )[
            "peptide_group_id"
        ]
        .nunique()
        .to_string()
    )

    print(
        "\nUnique DBAASP IDs by split:"
    )

    print(
        df.groupby(
            "split"
        )[
            "dbaasp_id"
        ]
        .nunique()
        .to_string()
    )

    # --------------------------------------------------
    # Verify that exact sequences never cross splits
    # --------------------------------------------------

    split_sequence_sets = {}

    for split_name in [
        "train",
        "validation",
        "test",
    ]:

        split_sequence_sets[
            split_name
        ] = set(
            df.loc[
                df["split"]
                == split_name,
                "sequence",
            ]
        )

    train_val_overlap = (
        split_sequence_sets["train"]
        &
        split_sequence_sets["validation"]
    )

    train_test_overlap = (
        split_sequence_sets["train"]
        &
        split_sequence_sets["test"]
    )

    val_test_overlap = (
        split_sequence_sets["validation"]
        &
        split_sequence_sets["test"]
    )

    print(
        "\nExact sequence overlap:"
    )

    print(
        f"  train / validation: "
        f"{len(train_val_overlap)}"
    )

    print(
        f"  train / test: "
        f"{len(train_test_overlap)}"
    )

    print(
        f"  validation / test: "
        f"{len(val_test_overlap)}"
    )

    # --------------------------------------------------
    # Verify peptide groups never cross splits
    # --------------------------------------------------

    group_split_counts = (
        df.groupby(
            "peptide_group_id"
        )[
            "split"
        ]
        .nunique()
    )

    leaking_groups = (
        group_split_counts[
            group_split_counts > 1
        ]
    )

    print(
        f"\nPeptide groups crossing splits: "
        f"{len(leaking_groups)}"
    )

    # --------------------------------------------------
    # Gram balance
    # --------------------------------------------------

    print(
        "\nGram distribution by split:"
    )

    gram_table = pd.crosstab(
        df["split"],
        df["gram_stain"],
    )

    print(
        gram_table.to_string()
    )

    print(
        "\nGram percentages within split:"
    )

    gram_percent = (
        gram_table.div(
            gram_table.sum(
                axis=1
            ),
            axis=0,
        )
        * 100
    )

    print(
        gram_percent
        .round(2)
        .to_string()
    )

    # --------------------------------------------------
    # MIC target distribution
    # --------------------------------------------------

    print(
        "\nlog10 MIC target by split:"
    )

    target_summary = (
        df.groupby(
            "split"
        )[
            "log10_mic_ug_ml"
        ]
        .agg(
            [
                "count",
                "mean",
                "std",
                "median",
                "min",
                "max",
            ]
        )
    )

    print(
        target_summary.to_string()
    )

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    OUTPUT_FILE.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    df.to_csv(
        OUTPUT_FILE,
        index=False,
    )

    print(
        f"\nSaved split dataset to:"
        f"\n  {OUTPUT_FILE}"
    )


if __name__ == "__main__":
    main()