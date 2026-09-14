from pathlib import Path

import pandas as pd


INPUT_FILE = Path(
    "data/processed/mic_gram_species_pairs.csv"
)


def main():
    # --------------------------------------------------
    # Load peptide-species dataset
    # --------------------------------------------------

    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    print(
        f"Peptide-species rows: "
        f"{len(df)}"
    )

    print(
        f"Unique DBAASP peptide IDs: "
        f"{df['dbaasp_id'].nunique()}"
    )

    print(
        f"Unique sequences: "
        f"{df['sequence'].nunique()}"
    )

    # --------------------------------------------------
    # One row per peptide ID
    # --------------------------------------------------

    peptides = (
        df[
            [
                "dbaasp_id",
                "peptide_name",
                "sequence",
                "sequence_length",
            ]
        ]
        .drop_duplicates(
            subset=[
                "dbaasp_id",
            ]
        )
        .copy()
    )

    # --------------------------------------------------
    # Count how many DBAASP IDs share each sequence
    # --------------------------------------------------

    sequence_summary = (
        peptides
        .groupby(
            "sequence",
            dropna=False,
        )
        .agg(
            dbaasp_id_count=(
                "dbaasp_id",
                "nunique",
            ),
            peptide_name_count=(
                "peptide_name",
                "nunique",
            ),
        )
        .reset_index()
    )

    duplicated_sequences = (
        sequence_summary[
            sequence_summary[
                "dbaasp_id_count"
            ] > 1
        ]
        .copy()
    )

    print(
        f"\nSequences represented by >1 DBAASP ID: "
        f"{len(duplicated_sequences)}"
    )

    # --------------------------------------------------
    # Peptides involved in exact sequence duplicates
    # --------------------------------------------------

    duplicate_sequence_set = set(
        duplicated_sequences[
            "sequence"
        ]
    )

    duplicate_peptides = peptides[
        peptides[
            "sequence"
        ].isin(
            duplicate_sequence_set
        )
    ]

    print(
        f"DBAASP peptide IDs involved in exact "
        f"sequence duplicates: "
        f"{duplicate_peptides['dbaasp_id'].nunique()}"
    )

    print(
        f"Fraction of peptide IDs affected: "
        f"{duplicate_peptides['dbaasp_id'].nunique() / peptides['dbaasp_id'].nunique() * 100:.2f}%"
    )

    # --------------------------------------------------
    # Dataset rows affected
    # --------------------------------------------------

    affected_rows = df[
        df[
            "sequence"
        ].isin(
            duplicate_sequence_set
        )
    ]

    print(
        f"\nPeptide-species rows involving duplicated "
        f"sequences: "
        f"{len(affected_rows)}"
    )

    print(
        f"Fraction of model rows affected: "
        f"{len(affected_rows) / len(df) * 100:.2f}%"
    )

    # --------------------------------------------------
    # Largest exact sequence duplicate groups
    # --------------------------------------------------

    top = (
        duplicated_sequences
        .sort_values(
            "dbaasp_id_count",
            ascending=False,
        )
        .head(20)
    )

    print(
        "\nLargest exact-sequence duplicate groups:"
    )

    print(
        top[
            [
                "sequence",
                "dbaasp_id_count",
                "peptide_name_count",
            ]
        ]
        .to_string(
            index=False
        )
    )

    # --------------------------------------------------
    # Check whether one DBAASP ID ever has multiple
    # different sequences in the processed dataset.
    # --------------------------------------------------

    id_sequence_counts = (
        df.groupby(
            "dbaasp_id"
        )["sequence"]
        .nunique()
    )

    inconsistent_ids = (
        id_sequence_counts[
            id_sequence_counts > 1
        ]
    )

    print(
        "\nDBAASP IDs associated with >1 sequence:"
    )

    print(
        f"  {len(inconsistent_ids)}"
    )


if __name__ == "__main__":
    main()