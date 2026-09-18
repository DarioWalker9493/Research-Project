from pathlib import Path

import pandas as pd


# --------------------------------------------------
# Gram-stain trait source
# --------------------------------------------------
#
# Gram-stain annotations were obtained from the
# Madin et al. microbial trait dataset.
#
# Download:
#
#   New-Item -ItemType Directory -Force `
#       data\raw\traits | Out-Null
#
#   curl.exe -L `
#       -o data\raw\traits\condensed_species_NCBI.csv.gz `
#       "https://erda.ku.dk/archives/f5d4b1d41f74ba3d6f73b212dbb11591/ampliconTraits/condensed_species_NCBI.csv.gz"
#
# The file contains species-level microbial traits linked
# to NCBI taxonomy identifiers, including gram_stain.
#
# The raw trait file is not tracked in Git and can be
# reproduced using the command above.
# --------------------------------------------------


TRAIT_FILE = Path(
    "data/raw/traits/condensed_species_NCBI.csv.gz"
)

BACTERIA_FILE = Path(
    "data/interim/mic_monomer_bacteria.csv"
)


def resolve_gram_annotations(traits):
    """
    Create exactly one Gram-stain annotation per NCBI TaxID.

    If a TaxID has:
        one non-missing value -> keep it
        no non-missing values -> missing
        >1 different values -> conflict / missing
    """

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

    conflicting = grouped[
        grouped.apply(len) > 1
    ]

    gram_mapping = (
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

    return gram_mapping, conflicting


def main():
    # --------------------------------------------------
    # Load trait database
    # --------------------------------------------------

    traits = pd.read_csv(
        TRAIT_FILE,
        compression="gzip",
        low_memory=False,
    )

    print(
        f"Trait database rows: "
        f"{len(traits)}"
    )

    # --------------------------------------------------
    # Check required columns
    # --------------------------------------------------

    required_columns = {
        "species_tax_id",
        "gram_stain",
    }

    missing_columns = (
        required_columns
        - set(traits.columns)
    )

    if missing_columns:
        print(
            "\nMissing expected columns:"
        )

        for column in sorted(
            missing_columns
        ):
            print(f"  {column}")

        return

    # --------------------------------------------------
    # Normalize TaxIDs
    # --------------------------------------------------

    traits["species_tax_id"] = pd.to_numeric(
        traits["species_tax_id"],
        errors="coerce",
    ).astype("Int64")

    # --------------------------------------------------
    # Trait database overview
    # --------------------------------------------------

    print(
        "\nGram stain values "
        "in trait database:"
    )

    print(
        traits["gram_stain"]
        .value_counts(
            dropna=False
        )
        .to_string()
    )

    # --------------------------------------------------
    # Resolve one Gram annotation per TaxID
    # --------------------------------------------------

    gram_mapping, conflicting = (
        resolve_gram_annotations(
            traits
        )
    )

    print(
        f"\nTrait TaxIDs with conflicting "
        f"Gram assignments: "
        f"{len(conflicting)}"
    )

    # --------------------------------------------------
    # Load bacterial MIC dataset
    # --------------------------------------------------

    bacteria = pd.read_csv(
        BACTERIA_FILE,
        low_memory=False,
    )

    bacteria[
        "ncbi_species_taxid"
    ] = pd.to_numeric(
        bacteria[
            "ncbi_species_taxid"
        ],
        errors="coerce",
    ).astype("Int64")

    print(
        f"\nBacterial MIC rows: "
        f"{len(bacteria)}"
    )

    # --------------------------------------------------
    # Build one row per NCBI species in our dataset
    # --------------------------------------------------

    our_species = (
        bacteria
        .groupby(
            [
                "ncbi_species_taxid",
                "ncbi_species",
                "phylum",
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

    print(
        f"Unique NCBI species: "
        f"{len(our_species)}"
    )

    # --------------------------------------------------
    # Merge Gram traits onto species
    # --------------------------------------------------

    matched_species = (
        our_species.merge(
            gram_mapping,
            left_on="ncbi_species_taxid",
            right_on="species_tax_id",
            how="left",
            validate="one_to_one",
        )
    )

    # --------------------------------------------------
    # Species-level coverage
    # --------------------------------------------------

    species_with_gram = (
        matched_species[
            "gram_stain"
        ]
        .notna()
        .sum()
    )

    species_without_gram = (
        matched_species[
            "gram_stain"
        ]
        .isna()
        .sum()
    )

    print(
        f"\nSpecies with Gram annotation: "
        f"{species_with_gram}"
    )

    print(
        f"Species without Gram annotation: "
        f"{species_without_gram}"
    )

    print(
        f"Species-level coverage: "
        f"{species_with_gram / len(matched_species) * 100:.2f}%"
    )

    # --------------------------------------------------
    # MIC-row-level coverage
    # --------------------------------------------------

    rows_with_gram = (
        matched_species.loc[
            matched_species[
                "gram_stain"
            ].notna(),
            "mic_rows",
        ]
        .sum()
    )

    rows_without_gram = (
        matched_species.loc[
            matched_species[
                "gram_stain"
            ].isna(),
            "mic_rows",
        ]
        .sum()
    )

    total_rows = (
        matched_species[
            "mic_rows"
        ]
        .sum()
    )

    print(
        f"\nMIC rows with Gram annotation: "
        f"{rows_with_gram}"
    )

    print(
        f"MIC rows without Gram annotation: "
        f"{rows_without_gram}"
    )

    print(
        f"MIC-row coverage: "
        f"{rows_with_gram / total_rows * 100:.2f}%"
    )

    # --------------------------------------------------
    # Gram distribution by species
    # --------------------------------------------------

    print(
        "\nGram distribution "
        "by species:"
    )

    print(
        matched_species[
            "gram_stain"
        ]
        .value_counts(
            dropna=False
        )
        .to_string()
    )

    # --------------------------------------------------
    # Gram distribution by MIC rows
    # --------------------------------------------------

    print(
        "\nGram distribution "
        "by MIC rows:"
    )

    print(
        matched_species
        .groupby(
            "gram_stain",
            dropna=False,
        )["mic_rows"]
        .sum()
        .sort_values(
            ascending=False
        )
        .to_string()
    )

    # --------------------------------------------------
    # Gram distribution by phylum
    # --------------------------------------------------

    print(
        "\nSpecies by phylum and Gram stain:"
    )

    species_phylum_gram = (
        matched_species
        .groupby(
            [
                "phylum",
                "gram_stain",
            ],
            dropna=False,
        )
        .size()
        .rename(
            "species_count"
        )
    )

    print(
        species_phylum_gram
        .to_string()
    )

    print(
        "\nMIC rows by phylum and Gram stain:"
    )

    rows_phylum_gram = (
        matched_species
        .groupby(
            [
                "phylum",
                "gram_stain",
            ],
            dropna=False,
        )["mic_rows"]
        .sum()
        .sort_values(
            ascending=False
        )
    )

    print(
        rows_phylum_gram
        .to_string()
    )

    # --------------------------------------------------
    # Species without Gram annotation
    # --------------------------------------------------

    unmatched = (
        matched_species[
            matched_species[
                "gram_stain"
            ].isna()
        ][
            [
                "ncbi_species",
                "ncbi_species_taxid",
                "phylum",
                "mic_rows",
                "unique_peptides",
            ]
        ]
        .sort_values(
            "mic_rows",
            ascending=False,
        )
    )

    print(
        "\nSpecies without Gram annotation "
        "ranked by MIC rows:"
    )

    if len(unmatched) == 0:
        print("  None")

    else:
        print(
            unmatched
            .to_string(
                index=False
            )
        )


if __name__ == "__main__":
    main()