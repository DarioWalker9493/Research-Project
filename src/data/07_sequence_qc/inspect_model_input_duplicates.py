from pathlib import Path

import pandas as pd


INPUT_FILE = Path(
    "data/processed/mic_gram_canonical_features.csv"
)


def main():

    # --------------------------------------------------
    # Load canonical feature dataset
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
    # One row per DBAASP peptide
    # --------------------------------------------------

    peptide_columns = [
        "dbaasp_id",
        "sequence",
        "n_terminus_name",
        "c_terminus_name",
        "n_terminal_modified",
        "c_terminal_modified",
        "c_terminal_amidated",
        "c_terminal_other",
        "intrachain_bond_count",
        "disulfide_bond_count",
        "other_intrachain_bond_count",
        "coordination_bond_count",
        "cycle_types",
    ]

    peptides = (
        df[peptide_columns]
        .drop_duplicates(
            subset="dbaasp_id"
        )
        .copy()
    )

    # --------------------------------------------------
    # Normalize missing categorical values
    #
    # This makes grouping deterministic.
    # --------------------------------------------------

    categorical_columns = [
        "n_terminus_name",
        "c_terminus_name",
        "cycle_types",
    ]

    for column in categorical_columns:
        peptides[column] = (
            peptides[column]
            .fillna("None")
            .astype(str)
        )

    # --------------------------------------------------
    # Define the model-visible peptide signature
    #
    # Two peptides with the same values here would be
    # indistinguishable to our planned sequence +
    # modification-feature model.
    # --------------------------------------------------

    signature_columns = [
        "sequence",
        "n_terminus_name",
        "c_terminus_name",
        "intrachain_bond_count",
        "disulfide_bond_count",
        "other_intrachain_bond_count",
        "coordination_bond_count",
        "cycle_types",
    ]

    signature_summary = (
        peptides
        .groupby(
            signature_columns,
            dropna=False,
        )
        .agg(
            dbaasp_id_count=(
                "dbaasp_id",
                "nunique",
            )
        )
        .reset_index()
    )

    print(
        f"\nUnique model-input signatures: "
        f"{len(signature_summary)}"
    )

    duplicated_signatures = (
        signature_summary[
            signature_summary[
                "dbaasp_id_count"
            ] > 1
        ]
        .copy()
    )

    print(
        f"Model-input signatures represented by "
        f">1 DBAASP ID: "
        f"{len(duplicated_signatures)}"
    )

    # --------------------------------------------------
    # Map signatures back to peptides
    # --------------------------------------------------

    peptides = peptides.merge(
        signature_summary,
        on=signature_columns,
        how="left",
        validate="many_to_one",
    )

    duplicated_peptides = peptides[
        peptides[
            "dbaasp_id_count"
        ] > 1
    ]

    print(
        f"DBAASP IDs involved in duplicated "
        f"model inputs: "
        f"{len(duplicated_peptides)}"
    )

    print(
        f"Fraction of peptide IDs affected: "
        f"{len(duplicated_peptides) / len(peptides) * 100:.2f}%"
    )

    # --------------------------------------------------
    # Compare with sequence-only duplicates
    # --------------------------------------------------

    sequence_counts = (
        peptides
        .groupby("sequence")[
            "dbaasp_id"
        ]
        .nunique()
    )

    sequence_duplicate_ids = set(
        sequence_counts[
            sequence_counts > 1
        ].index
    )

    sequence_duplicate_peptides = (
        peptides[
            peptides[
                "sequence"
            ].isin(
                sequence_duplicate_ids
            )
        ]
    )

    print(
        f"\nDBAASP IDs involved in "
        f"sequence-only duplicates: "
        f"{len(sequence_duplicate_peptides)}"
    )

    print(
        f"DBAASP IDs still duplicated after "
        f"including modification features: "
        f"{len(duplicated_peptides)}"
    )

    # --------------------------------------------------
    # Largest duplicate model-input groups
    # --------------------------------------------------

    print(
        "\nLargest duplicated model-input signatures:"
    )

    top = (
        duplicated_signatures
        .sort_values(
            "dbaasp_id_count",
            ascending=False,
        )
        .head(20)
    )

    print(
        top[
            [
                "sequence",
                "n_terminus_name",
                "c_terminus_name",
                "disulfide_bond_count",
                "other_intrachain_bond_count",
                "dbaasp_id_count",
            ]
        ]
        .to_string(
            index=False
        )
    )

    # --------------------------------------------------
    # Dataset rows affected
    # --------------------------------------------------

    duplicate_ids = set(
        duplicated_peptides[
            "dbaasp_id"
        ]
    )

    affected_rows = df[
        df[
            "dbaasp_id"
        ].isin(
            duplicate_ids
        )
    ]

    print(
        f"\nPeptide-species rows involving "
        f"duplicated model inputs: "
        f"{len(affected_rows)}"
    )

    print(
        f"Fraction of model rows affected: "
        f"{len(affected_rows) / len(df) * 100:.2f}%"
    )


if __name__ == "__main__":
    main()