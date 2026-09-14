from pathlib import Path

import pandas as pd


INPUT_FILE = Path(
    "data/interim/mic_monomer_bacteria.csv"
)


def main():
    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    print(
        f"Bacterial MIC rows: "
        f"{len(df)}"
    )

    print(
        f"Unique NCBI species: "
        f"{df['ncbi_species'].nunique()}"
    )

    # --------------------------------------------------
    # Missing taxonomy
    # --------------------------------------------------

    print("\nMissing taxonomy values:")

    for column in [
        "phylum",
        "class",
        "order",
        "family",
        "genus",
        "ncbi_species",
    ]:
        missing = df[column].isna().sum()

        print(
            f"  {column}: "
            f"{missing}"
        )

    # --------------------------------------------------
    # Phylum-level distribution by MIC rows
    # --------------------------------------------------

    print(
        "\nMIC rows by phylum:"
    )

    phylum_rows = (
        df["phylum"]
        .value_counts(
            dropna=False
        )
    )

    print(
        phylum_rows.to_string()
    )

    # --------------------------------------------------
    # Unique species per phylum
    # --------------------------------------------------

    print(
        "\nUnique NCBI species by phylum:"
    )

    species_per_phylum = (
        df[
            [
                "phylum",
                "ncbi_species",
            ]
        ]
        .drop_duplicates()
        .groupby(
            "phylum",
            dropna=False,
        )["ncbi_species"]
        .nunique()
        .sort_values(
            ascending=False
        )
    )

    print(
        species_per_phylum.to_string()
    )

    # --------------------------------------------------
    # Summary table
    # --------------------------------------------------

    summary = (
        df.groupby(
            "phylum",
            dropna=False,
        )
        .agg(
            mic_rows=(
                "activity_id",
                "size",
            ),
            unique_species=(
                "ncbi_species",
                "nunique",
            ),
            unique_peptides=(
                "dbaasp_id",
                "nunique",
            ),
        )
        .reset_index()
        .sort_values(
            "mic_rows",
            ascending=False,
        )
    )

    print(
        "\nPhylum summary:"
    )

    print(
        summary.to_string(
            index=False
        )
    )


if __name__ == "__main__":
    main()