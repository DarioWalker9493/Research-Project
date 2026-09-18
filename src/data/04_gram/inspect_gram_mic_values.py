from pathlib import Path

import pandas as pd


INPUT_FILE = Path(
    "data/interim/mic_monomer_gram.csv"
)


def main():
    # --------------------------------------------------
    # Load curated Gram dataset
    # --------------------------------------------------

    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    print(
        f"Total Gram MIC rows: "
        f"{len(df)}"
    )

    # --------------------------------------------------
    # Gram distribution
    # --------------------------------------------------

    print(
        "\nGram distribution:"
    )

    print(
        df["gram_stain"]
        .value_counts()
        .to_string()
    )

    # --------------------------------------------------
    # Units
    # --------------------------------------------------

    print(
        "\nMIC units:"
    )

    print(
        df["unit"]
        .value_counts(
            dropna=False
        )
        .to_string()
    )

    print(
        "\nMIC units by Gram class:"
    )

    unit_by_gram = pd.crosstab(
        df["gram_stain"],
        df["unit"],
        dropna=False,
    )

    print(
        unit_by_gram.to_string()
    )

    # --------------------------------------------------
    # MIC value types
    # --------------------------------------------------

    print(
        "\nMIC value types:"
    )

    print(
        df["value_type"]
        .value_counts(
            dropna=False
        )
        .to_string()
    )

    print(
        "\nMIC value types by Gram class:"
    )

    value_type_by_gram = pd.crosstab(
        df["gram_stain"],
        df["value_type"],
        dropna=False,
    )

    print(
        value_type_by_gram.to_string()
    )

    # --------------------------------------------------
    # Unit x value type
    # --------------------------------------------------

    print(
        "\nMIC value types by unit:"
    )

    unit_value_type = pd.crosstab(
        df["unit"],
        df["value_type"],
        dropna=False,
    )

    print(
        unit_value_type.to_string()
    )

    # --------------------------------------------------
    # Simple quantitative baseline candidate
    #
    # For the first regression we are interested in:
    #
    #   - molar concentrations (uM)
    #   - exact MIC values
    #   - mean ± uncertainty values
    #
    # No data are removed here. This is only an
    # inspection of the potential baseline subset.
    # --------------------------------------------------

    baseline = df[
        (df["unit"] == "uM")
        &
        (
            df["value_type"].isin(
                [
                    "exact",
                    "mean_with_uncertainty",
                ]
            )
        )
        &
        (
            df["mic_value"].notna()
        )
    ].copy()

    print(
        "\nPotential simple regression baseline "
        "(uM, exact + mean_with_uncertainty):"
    )

    print(
        f"  MIC rows: "
        f"{len(baseline)}"
    )

    print(
        f"  Unique peptides: "
        f"{baseline['dbaasp_id'].nunique()}"
    )

    print(
        f"  Unique NCBI species: "
        f"{baseline['ncbi_species'].nunique()}"
    )

    print(
        "\n  Rows by Gram class:"
    )

    print(
        baseline["gram_stain"]
        .value_counts()
        .to_string()
    )

    print(
        "\n  Unique peptides by Gram class:"
    )

    print(
        baseline
        .groupby("gram_stain")[
            "dbaasp_id"
        ]
        .nunique()
        .to_string()
    )

    print(
        "\n  Unique species by Gram class:"
    )

    species_gram = (
        baseline[
            [
                "ncbi_species_taxid",
                "gram_stain",
            ]
        ]
        .drop_duplicates()
    )

    print(
        species_gram["gram_stain"]
        .value_counts()
        .to_string()
    )

    # --------------------------------------------------
    # MIC range in uM
    # --------------------------------------------------

    print(
        "\nBaseline MIC value summary (uM):"
    )

    print(
        baseline["mic_value"]
        .describe()
        .to_string()
    )


if __name__ == "__main__":
    main()