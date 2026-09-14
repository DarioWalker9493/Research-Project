from pathlib import Path

import pandas as pd


# --------------------------------------------------
# Input / output files
# --------------------------------------------------

BACTERIA_FILE = Path(
    "data/interim/mic_monomer_bacteria.csv"
)

TRAIT_FILE = Path(
    "data/raw/traits/condensed_species_NCBI.csv.gz"
)

OUTPUT_FILE = Path(
    "data/interim/mic_monomer_gram.csv"
)

EXCLUDED_FILE = Path(
    "data/interim/mic_monomer_gram_excluded.csv"
)


# --------------------------------------------------
# Gram-dataset inclusion rules
# --------------------------------------------------
#
# The first Gram-positive vs Gram-negative baseline uses
# experimentally compiled Gram-stain annotations from the
# Madin et al. microbial trait dataset.
#
# We exclude:
#
# 1. Species without a Gram-stain annotation.
#
# 2. Mycoplasmatota:
#    These organisms lack a conventional peptidoglycan
#    cell wall, making a binary Gram classification
#    mechanistically inappropriate for this project.
#
# 3. Mycobacteriales:
#    Members frequently possess mycolic-acid-rich,
#    acid-fast cell envelopes that differ substantially
#    from classical Gram-positive cell envelopes.
#
# We do NOT infer Gram status from phylum alone.
# Therefore Gram-negative species within Bacillota are
# retained when supported by the external trait database.
# --------------------------------------------------


def build_gram_mapping(traits):
    """
    Create one Gram-stain annotation per NCBI species TaxID.

    TaxIDs with no annotation or conflicting non-missing
    annotations are returned without a usable Gram label.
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


def assign_exclusion_reason(row):
    """
    Assign the reason why a MIC row is excluded from the
    binary Gram-positive / Gram-negative baseline.
    """

    gram = row["gram_stain"]

    if pd.isna(gram):
        return "missing_gram_annotation"

    if row["phylum"] == "Mycoplasmatota":
        return "atypical_envelope_mycoplasmatota"

    if row["order"] == "Mycobacteriales":
        return "atypical_envelope_mycobacteriales"

    if gram not in {
        "positive",
        "negative",
    }:
        return "unsupported_gram_label"

    return None


def main():
    # --------------------------------------------------
    # Load bacterial MIC data
    # --------------------------------------------------

    bacteria = pd.read_csv(
        BACTERIA_FILE,
        low_memory=False,
    )

    bacteria["ncbi_species_taxid"] = pd.to_numeric(
        bacteria["ncbi_species_taxid"],
        errors="coerce",
    ).astype("Int64")

    # --------------------------------------------------
    # Load external Gram traits
    # --------------------------------------------------

    traits = pd.read_csv(
        TRAIT_FILE,
        compression="gzip",
        low_memory=False,
    )

    gram_mapping = build_gram_mapping(
        traits
    )

    # --------------------------------------------------
    # Merge Gram annotation
    # --------------------------------------------------

    df = bacteria.merge(
        gram_mapping,
        left_on="ncbi_species_taxid",
        right_on="species_tax_id",
        how="left",
        validate="many_to_one",
    )

    # --------------------------------------------------
    # Determine inclusion / exclusion
    # --------------------------------------------------

    df["exclusion_reason"] = (
        df.apply(
            assign_exclusion_reason,
            axis=1,
        )
    )

    df["gram_dataset_included"] = (
        df["exclusion_reason"].isna()
    )

    included = (
        df[
            df["gram_dataset_included"]
        ]
        .copy()
        .reset_index(drop=True)
    )

    excluded = (
        df[
            ~df["gram_dataset_included"]
        ]
        .copy()
        .reset_index(drop=True)
    )

    # --------------------------------------------------
    # Add convenient binary label
    #
    # negative = 0
    # positive = 1
    # --------------------------------------------------

    included["gram_label"] = (
        included["gram_stain"]
        .map(
            {
                "negative": 0,
                "positive": 1,
            }
        )
        .astype("Int64")
    )

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    OUTPUT_FILE.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    included.to_csv(
        OUTPUT_FILE,
        index=False,
    )

    excluded.to_csv(
        EXCLUDED_FILE,
        index=False,
    )

    # --------------------------------------------------
    # Summary
    # --------------------------------------------------

    print(
        f"Bacterial MIC rows before Gram filtering: "
        f"{len(df)}"
    )

    print(
        f"Included MIC rows: "
        f"{len(included)}"
    )

    print(
        f"Excluded MIC rows: "
        f"{len(excluded)}"
    )

    print(
        f"Dataset retention: "
        f"{len(included) / len(df) * 100:.2f}%"
    )

    print(
        "\nExclusion reasons:"
    )

    print(
        excluded["exclusion_reason"]
        .value_counts()
        .to_string()
    )

    print(
        "\nGram distribution by MIC rows:"
    )

    print(
        included["gram_stain"]
        .value_counts()
        .to_string()
    )

    print(
        "\nGram distribution by unique NCBI species:"
    )

    species_gram = (
        included[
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

    print(
        "\nUnique peptides by Gram class:"
    )

    print(
        included
        .groupby("gram_stain")[
            "dbaasp_id"
        ]
        .nunique()
        .to_string()
    )

    print(
        f"\nSaved Gram dataset to:"
        f"\n  {OUTPUT_FILE}"
    )

    print(
        f"\nSaved excluded rows to:"
        f"\n  {EXCLUDED_FILE}"
    )


if __name__ == "__main__":
    main()