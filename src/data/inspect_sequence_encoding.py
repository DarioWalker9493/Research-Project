from pathlib import Path

import pandas as pd


INPUT_FILE = Path(
    "data/processed/mic_gram_species_pairs.csv"
)

STANDARD_AA = set(
    "ACDEFGHIKLMNPQRSTVWY"
)


def classify_sequence(sequence):
    """
    Classify DBAASP peptide sequence representation.

    Categories:
      canonical
          Only the 20 standard uppercase amino acids.

      contains_lowercase
          Contains lowercase residue codes.

      contains_X
          Contains X placeholder(s), but no lowercase residues.

      contains_X_and_lowercase
          Contains both X and lowercase residues.

      other_noncanonical
          Contains other symbols not covered above.
    """

    if not isinstance(sequence, str):
        return "missing"

    sequence = sequence.strip()

    if not sequence:
        return "missing"

    chars = set(sequence)

    has_x = "X" in chars
    has_lowercase = any(
        char.islower()
        for char in sequence
    )

    if chars.issubset(
        STANDARD_AA
    ):
        return "canonical"

    if has_x and has_lowercase:
        return "contains_X_and_lowercase"

    if has_x:
        return "contains_X"

    if has_lowercase:
        return "contains_lowercase"

    return "other_noncanonical"


def main():
    # --------------------------------------------------
    # Load model dataset
    # --------------------------------------------------

    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    # One row per peptide
    peptides = (
        df[
            [
                "dbaasp_id",
                "sequence",
                "sequence_length",
            ]
        ]
        .drop_duplicates(
            subset="dbaasp_id"
        )
        .copy()
    )

    peptides["sequence_class"] = (
        peptides["sequence"]
        .apply(
            classify_sequence
        )
    )

    # Map class back to model rows
    class_mapping = dict(
        zip(
            peptides["dbaasp_id"],
            peptides["sequence_class"],
        )
    )

    df["sequence_class"] = (
        df["dbaasp_id"]
        .map(
            class_mapping
        )
    )

    # --------------------------------------------------
    # Peptide-level distribution
    # --------------------------------------------------

    print(
        f"Unique peptides: "
        f"{len(peptides)}"
    )

    print(
        "\nSequence classes by unique peptide:"
    )

    peptide_counts = (
        peptides[
            "sequence_class"
        ]
        .value_counts()
    )

    print(
        peptide_counts.to_string()
    )

    print(
        "\nSequence classes by unique peptide (%):"
    )

    print(
        (
            peptide_counts
            / len(peptides)
            * 100
        )
        .round(2)
        .to_string()
    )

    # --------------------------------------------------
    # Model-row distribution
    # --------------------------------------------------

    print(
        "\nSequence classes by peptide-species row:"
    )

    row_counts = (
        df[
            "sequence_class"
        ]
        .value_counts()
    )

    print(
        row_counts.to_string()
    )

    print(
        "\nSequence classes by peptide-species row (%):"
    )

    print(
        (
            row_counts
            / len(df)
            * 100
        )
        .round(2)
        .to_string()
    )

    # --------------------------------------------------
    # X statistics
    # --------------------------------------------------

    peptides["x_count"] = (
        peptides["sequence"]
        .fillna("")
        .str.count("X")
    )

    peptides["x_fraction"] = (
        peptides["x_count"]
        /
        peptides[
            "sequence_length"
        ].replace(
            0,
            pd.NA,
        )
    )

    with_x = peptides[
        peptides["x_count"] > 0
    ]

    print(
        f"\nPeptides containing X: "
        f"{len(with_x)}"
    )

    if len(with_x) > 0:

        print(
            "\nFraction of sequence represented by X:"
        )

        print(
            with_x[
                "x_fraction"
            ]
            .describe()
            .to_string()
        )

        all_x = with_x[
            with_x[
                "x_fraction"
            ] == 1
        ]

        print(
            f"\nPeptides consisting entirely of X: "
            f"{len(all_x)}"
        )

    # --------------------------------------------------
    # Exact duplicate sequences:
    # canonical versus noncanonical
    # --------------------------------------------------

    sequence_counts = (
        peptides
        .groupby(
            "sequence"
        )[
            "dbaasp_id"
        ]
        .nunique()
    )

    duplicated_sequences = set(
        sequence_counts[
            sequence_counts > 1
        ].index
    )

    peptides[
        "exact_sequence_duplicate"
    ] = (
        peptides[
            "sequence"
        ]
        .isin(
            duplicated_sequences
        )
    )

    print(
        "\nExact duplicate peptide IDs by sequence class:"
    )

    duplicate_summary = (
        peptides[
            peptides[
                "exact_sequence_duplicate"
            ]
        ]
        .groupby(
            "sequence_class"
        )
        .size()
        .sort_values(
            ascending=False
        )
    )

    print(
        duplicate_summary.to_string()
    )

    # --------------------------------------------------
    # Character alphabet
    # --------------------------------------------------

    characters = {}

    for sequence in (
        peptides["sequence"]
        .dropna()
    ):
        for char in sequence:
            characters[char] = (
                characters.get(
                    char,
                    0,
                )
                + 1
            )

    print(
        "\nCharacters observed across sequences:"
    )

    for char, count in sorted(
        characters.items(),
        key=lambda item: (
            -item[1],
            item[0],
        ),
    ):
        print(
            f"  {repr(char)}: {count}"
        )


if __name__ == "__main__":
    main()