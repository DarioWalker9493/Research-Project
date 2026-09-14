from pathlib import Path

import pandas as pd


# --------------------------------------------------
# Input files
# --------------------------------------------------

TRAIT_FILE = Path(
    "data/raw/traits/condensed_species_NCBI.csv.gz"
)

BACTERIA_FILE = Path(
    "data/interim/mic_monomer_bacteria.csv"
)


def build_gram_mapping(traits):
    """
    Create one Gram-stain annotation per NCBI species TaxID.

    Only TaxIDs with exactly one non-missing Gram annotation
    are retained.
    """

    traits = traits.copy()

    traits["species_tax_id"] = pd.to_numeric(
        traits["species_tax_id"],
        errors="coerce",
    ).astype("Int64")

    grouped = (
        traits
        .groupby("species_tax_id")["gram_stain"]
        .apply(
            lambda values: sorted(
                set(
                    values
                    .dropna()
                    .astype(str)
                )
            )
        )
    )

    mapping = (
        grouped
        .apply(
            lambda values:
            values[0]
            if len(values) == 1
            else None
        )
        .rename("gram_stain")
        .reset_index()
    )

    return mapping


def main():
    # --------------------------------------------------
    # Load data
    # --------------------------------------------------

    traits = pd.read_csv(
        TRAIT_FILE,
        compression="gzip",
        low_memory=False,
    )

    bacteria = pd.read_csv(
        BACTERIA_FILE,
        low_memory=False,
    )

    bacteria["ncbi_species_taxid"] = pd.to_numeric(
        bacteria["ncbi_species_taxid"],
        errors="coerce",
    ).astype("Int64")

    # --------------------------------------------------
    # Build Gram mapping
    # --------------------------------------------------

    gram_mapping = build_gram_mapping(
        traits
    )

    # --------------------------------------------------
    # Merge Gram stain onto MIC dataset
    # --------------------------------------------------

    df = bacteria.merge(
        gram_mapping,
        left_on="ncbi_species_taxid",
        right_on="species_tax_id",
        how="left",
        validate="many_to_one",
    )

    # --------------------------------------------------
    # Build species-level summary
    # --------------------------------------------------

    species = (
        df.groupby(
            [
                "ncbi_species_taxid",
                "ncbi_species",
                "genus",
                "phylum",
                "gram_stain",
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
    )

    # --------------------------------------------------
    # Mycoplasmatota
    # --------------------------------------------------

    print(
        "\n=================================================="
    )

    print(
        "MYCOPLASMATOTA"
    )

    print(
        "=================================================="
    )

    mycoplasma = (
        species[
            species["phylum"]
            == "Mycoplasmatota"
        ]
        .sort_values(
            "mic_rows",
            ascending=False,
        )
    )

    print(
        mycoplasma[
            [
                "ncbi_species",
                "genus",
                "gram_stain",
                "mic_rows",
                "unique_peptides",
            ]
        ]
        .to_string(
            index=False
        )
    )

    # --------------------------------------------------
    # Actinomycetota
    # --------------------------------------------------

    print(
        "\n=================================================="
    )

    print(
        "ACTINOMYCETOTA"
    )

    print(
        "=================================================="
    )

    actino = (
        species[
            species["phylum"]
            == "Actinomycetota"
        ]
        .sort_values(
            "mic_rows",
            ascending=False,
        )
    )

    print(
        actino[
            [
                "ncbi_species",
                "genus",
                "gram_stain",
                "mic_rows",
                "unique_peptides",
            ]
        ]
        .head(50)
        .to_string(
            index=False
        )
    )

    # --------------------------------------------------
    # Specifically inspect Mycobacterium-like taxa
    # --------------------------------------------------

    print(
        "\n=================================================="
    )

    print(
        "MYCOBACTERIUM-LIKE TAXA"
    )

    print(
        "=================================================="
    )

    mycobacterium_like = (
        species[
            species["genus"]
            .fillna("")
            .str.contains(
                "Mycobacter",
                case=False,
            )
        ]
        .sort_values(
            "mic_rows",
            ascending=False,
        )
    )

    if len(mycobacterium_like) == 0:
        print("None")

    else:
        print(
            mycobacterium_like[
                [
                    "ncbi_species",
                    "genus",
                    "phylum",
                    "gram_stain",
                    "mic_rows",
                    "unique_peptides",
                ]
            ]
            .to_string(
                index=False
            )
        )

    # --------------------------------------------------
    # Gram-negative Bacillota
    # --------------------------------------------------

    print(
        "\n=================================================="
    )

    print(
        "GRAM-NEGATIVE BACILLOTA"
    )

    print(
        "=================================================="
    )

    negative_bacillota = (
        species[
            (
                species["phylum"]
                == "Bacillota"
            )
            &
            (
                species["gram_stain"]
                == "negative"
            )
        ]
        .sort_values(
            "mic_rows",
            ascending=False,
        )
    )

    if len(negative_bacillota) == 0:
        print("None")

    else:
        print(
            negative_bacillota[
                [
                    "ncbi_species",
                    "genus",
                    "gram_stain",
                    "mic_rows",
                    "unique_peptides",
                ]
            ]
            .to_string(
                index=False
            )
        )


if __name__ == "__main__":
    main()