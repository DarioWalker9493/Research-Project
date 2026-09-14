from pathlib import Path

import pandas as pd


INPUT_FILE = Path(
    "data/processed/mic_gram_canonical_features.csv"
)

OUTPUT_FILE = Path(
    "data/processed/mic_gram_canonical_grouped.csv"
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
        f"Input rows: "
        f"{len(df)}"
    )

    # --------------------------------------------------
    # Normalize categorical modification features
    #
    # Missing values must be represented consistently
    # before defining peptide-input groups.
    # --------------------------------------------------

    categorical_columns = [
        "n_terminus_name",
        "c_terminus_name",
        "cycle_types",
    ]

    for column in categorical_columns:

        df[column] = (
            df[column]
            .fillna("None")
            .astype(str)
        )

    # --------------------------------------------------
    # Define model-visible peptide signature
    #
    # Peptides with the same signature are
    # indistinguishable to the planned model and must
    # therefore always remain in the same data split.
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

    # --------------------------------------------------
    # Assign stable integer group ID
    # --------------------------------------------------

    signatures = (
        df[
            signature_columns
        ]
        .drop_duplicates()
        .sort_values(
            signature_columns
        )
        .reset_index(
            drop=True
        )
    )

    signatures[
        "peptide_group_id"
    ] = range(
        len(signatures)
    )

    df = df.merge(
        signatures,
        on=signature_columns,
        how="left",
        validate="many_to_one",
    )

    # --------------------------------------------------
    # QC
    # --------------------------------------------------

    print(
        f"Unique DBAASP IDs: "
        f"{df['dbaasp_id'].nunique()}"
    )

    print(
        f"Unique sequences: "
        f"{df['sequence'].nunique()}"
    )

    print(
        f"Unique peptide groups: "
        f"{df['peptide_group_id'].nunique()}"
    )

    # How many groups contain multiple DBAASP IDs?
    group_summary = (
        df[
            [
                "peptide_group_id",
                "dbaasp_id",
            ]
        ]
        .drop_duplicates()
        .groupby(
            "peptide_group_id"
        )
        .agg(
            dbaasp_id_count=(
                "dbaasp_id",
                "nunique",
            )
        )
    )

    duplicated_groups = (
        group_summary[
            group_summary[
                "dbaasp_id_count"
            ] > 1
        ]
    )

    print(
        f"\nGroups containing >1 DBAASP ID: "
        f"{len(duplicated_groups)}"
    )

    print(
        f"DBAASP IDs in those groups: "
        f"{duplicated_groups['dbaasp_id_count'].sum()}"
    )

    # --------------------------------------------------
    # Verify one DBAASP ID never spans multiple groups
    # --------------------------------------------------

    id_group_counts = (
        df.groupby(
            "dbaasp_id"
        )[
            "peptide_group_id"
        ]
        .nunique()
    )

    inconsistent_ids = (
        id_group_counts[
            id_group_counts > 1
        ]
    )

    print(
        f"\nDBAASP IDs assigned to >1 peptide group: "
        f"{len(inconsistent_ids)}"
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
        f"\nSaved grouped dataset to:"
        f"\n  {OUTPUT_FILE}"
    )


if __name__ == "__main__":
    main()