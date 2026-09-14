from pathlib import Path

import pandas as pd


MIC_FILE = Path(
    "data/interim/mic_monomer_species.csv"
)

TAXONOMY_FILE = Path(
    "data/interim/species_taxonomy_mapping.csv"
)

OUTPUT_FILE = Path(
    "data/interim/mic_monomer_bacteria.csv"
)


def main():
    # --------------------------------------------------
    # Load MIC dataset
    # --------------------------------------------------

    mic = pd.read_csv(
        MIC_FILE,
        low_memory=False,
    )

    # --------------------------------------------------
    # Load species taxonomy mapping
    # --------------------------------------------------

    taxonomy = pd.read_csv(
        TAXONOMY_FILE,
        low_memory=False,
    )

    # Keep only taxonomy columns needed downstream
    taxonomy_columns = [
        "species_name",
        "ncbi_taxid",
        "ncbi_current_name",
        "domain",
        "kingdom",
        "phylum",
        "class",
        "order",
        "family",
        "genus",
        "ncbi_species",
        "ncbi_species_taxid",
        "taxonomy_resolved",
    ]

    taxonomy = taxonomy[
        taxonomy_columns
    ].copy()

    # --------------------------------------------------
    # Merge taxonomy onto MIC measurements
    # --------------------------------------------------

    df = mic.merge(
        taxonomy,
        on="species_name",
        how="left",
        validate="many_to_one",
    )

    # --------------------------------------------------
    # Dataset overview before filtering
    # --------------------------------------------------

    print(
        f"Total MIC rows before taxonomy filter: "
        f"{len(df)}"
    )

    print("\nRows by domain:")

    print(
        df["domain"]
        .value_counts(
            dropna=False
        )
        .to_string()
    )

    # --------------------------------------------------
    # Keep Bacteria only
    # --------------------------------------------------

    bacteria = df[
        df["domain"] == "Bacteria"
    ].copy()

    # --------------------------------------------------
    # Sort for easier inspection
    # --------------------------------------------------

    bacteria = bacteria.sort_values(
        [
            "species_name",
            "dbaasp_id",
            "activity_id",
        ]
    ).reset_index(
        drop=True
    )

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    OUTPUT_FILE.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    bacteria.to_csv(
        OUTPUT_FILE,
        index=False,
    )

    # --------------------------------------------------
    # Summary
    # --------------------------------------------------

    print(
        f"\nBacterial MIC rows: "
        f"{len(bacteria)}"
    )

    print(
        f"Unique bacterial species names: "
        f"{bacteria['species_name'].nunique()}"
    )

    print(
        f"Unique NCBI species: "
        f"{bacteria['ncbi_species'].nunique()}"
    )

    print(
        f"Unique peptides: "
        f"{bacteria['dbaasp_id'].nunique()}"
    )

    print(
        "\nTop 20 bacterial species:"
    )

    print(
        bacteria["ncbi_species"]
        .value_counts()
        .head(20)
        .to_string()
    )

    print(
        f"\nSaved bacterial MIC dataset to:"
        f"\n  {OUTPUT_FILE}"
    )


if __name__ == "__main__":
    main()