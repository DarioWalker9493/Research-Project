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

    # --------------------------------------------------
    # Keep Actinomycetota only
    # --------------------------------------------------

    actino = df[
        df["phylum"] == "Actinomycetota"
    ].copy()

    print(
        f"Actinomycetota MIC rows: "
        f"{len(actino)}"
    )

    print(
        f"Unique species: "
        f"{actino['ncbi_species'].nunique()}"
    )

    # --------------------------------------------------
    # Order distribution
    # --------------------------------------------------

    print(
        "\nMIC rows by order:"
    )

    print(
        actino["order"]
        .value_counts(
            dropna=False
        )
        .to_string()
    )

    print(
        "\nUnique species by order:"
    )

    species_by_order = (
        actino[
            [
                "order",
                "ncbi_species",
            ]
        ]
        .drop_duplicates()
        .groupby(
            "order",
            dropna=False,
        )["ncbi_species"]
        .nunique()
        .sort_values(
            ascending=False
        )
    )

    print(
        species_by_order.to_string()
    )

    # --------------------------------------------------
    # Inspect species belonging to each major order
    # --------------------------------------------------

    summary = (
        actino
        .groupby(
            [
                "order",
                "genus",
                "ncbi_species",
            ],
            dropna=False,
        )
        .agg(
            mic_rows=(
                "activity_id",
                "size",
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
        "\nTop Actinomycetota species with order:"
    )

    print(
        summary
        .head(60)
        .to_string(
            index=False
        )
    )


if __name__ == "__main__":
    main()