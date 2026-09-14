from pathlib import Path

import pandas as pd


INPUT_FILE = Path(
    "data/interim/mic_monomer_species.csv"
)

SUMMARY_FILE = Path(
    "data/interim/species_summary.csv"
)

NCBI_INPUT_FILE = Path(
    "data/interim/species_taxonomy_input.txt"
)


def main():
    # --------------------------------------------------
    # Load normalized MIC dataset
    # --------------------------------------------------

    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    # --------------------------------------------------
    # Keep rows with resolved species names
    # --------------------------------------------------

    resolved = df[
        df["species_name"].notna()
    ].copy()

    # --------------------------------------------------
    # Build one row per species
    # --------------------------------------------------

    species_summary = (
        resolved
        .groupby("species_name")
        .agg(
            mic_rows=(
                "activity_id",
                "size",
            ),
            unique_peptides=(
                "dbaasp_id",
                "nunique",
            ),
            unique_raw_targets=(
                "target_name_raw",
                "nunique",
            ),
        )
        .reset_index()
    )

    # --------------------------------------------------
    # Add fraction of total MIC measurements
    # --------------------------------------------------

    total_resolved_mic_rows = len(resolved)

    species_summary[
        "mic_fraction"
    ] = (
        species_summary["mic_rows"]
        / total_resolved_mic_rows
    )

    # Largest datasets first
    species_summary = (
        species_summary
        .sort_values(
            "mic_rows",
            ascending=False,
        )
        .reset_index(drop=True)
    )

    # --------------------------------------------------
    # Save species summary
    # --------------------------------------------------

    SUMMARY_FILE.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    species_summary.to_csv(
        SUMMARY_FILE,
        index=False,
    )

    # --------------------------------------------------
    # Create NCBI taxonomy input file
    #
    # One scientific species name per line
    # --------------------------------------------------

    ncbi_species = (
        species_summary["species_name"]
        .sort_values()
    )

    NCBI_INPUT_FILE.write_text(
        "\n".join(ncbi_species)
        + "\n",
        encoding="utf-8",
    )

    # --------------------------------------------------
    # Summary
    # --------------------------------------------------

    print(
        f"Resolved MIC rows: "
        f"{total_resolved_mic_rows}"
    )

    print(
        f"Unique species: "
        f"{len(species_summary)}"
    )

    print(
        f"\nSaved species summary to:"
        f"\n  {SUMMARY_FILE}"
    )

    print(
        f"\nSaved NCBI taxonomy input to:"
        f"\n  {NCBI_INPUT_FILE}"
    )

    print(
        "\nTop 20 species:"
    )

    print(
        species_summary[
            [
                "species_name",
                "mic_rows",
                "unique_peptides",
            ]
        ]
        .head(20)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()