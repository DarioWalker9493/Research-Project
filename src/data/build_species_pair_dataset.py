from pathlib import Path

import numpy as np
import pandas as pd


INPUT_FILE = Path(
    "data/interim/mic_gram_standardized.csv"
)

OUTPUT_FILE = Path(
    "data/processed/mic_gram_species_pairs.csv"
)


def main():
    # --------------------------------------------------
    # Load standardized measurement-level dataset
    # --------------------------------------------------

    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    print(
        f"Input MIC measurements: "
        f"{len(df)}"
    )

    # --------------------------------------------------
    # Ensure log10 MIC exists
    # --------------------------------------------------

    df["log10_mic_ug_ml"] = np.log10(
        df["mic_ug_ml"]
    )

    # --------------------------------------------------
    # Aggregate peptide × species
    #
    # The median on the log scale is used because MIC
    # spans several orders of magnitude and biological
    # variation is naturally multiplicative.
    #
    # We retain variability metadata so that highly
    # heterogeneous pairs can later be identified or
    # excluded in sensitivity analyses.
    # --------------------------------------------------

    pairs = (
        df.groupby(
            [
                "dbaasp_id",
                "ncbi_species_taxid",
            ],
            dropna=False,
        )
        .agg(
            peptide_name=(
                "peptide_name",
                "first",
            ),
            sequence=(
                "sequence",
                "first",
            ),
            sequence_length=(
                "sequence_length",
                "first",
            ),
            ncbi_species=(
                "ncbi_species",
                "first",
            ),
            gram_stain=(
                "gram_stain",
                "first",
            ),
            gram_label=(
                "gram_label",
                "first",
            ),

            # Main regression target
            log10_mic_ug_ml=(
                "log10_mic_ug_ml",
                "median",
            ),

            # Descriptive MIC values
            median_mic_ug_ml=(
                "mic_ug_ml",
                "median",
            ),
            min_mic_ug_ml=(
                "mic_ug_ml",
                "min",
            ),
            max_mic_ug_ml=(
                "mic_ug_ml",
                "max",
            ),

            # Number of measurements
            measurement_count=(
                "mic_ug_ml",
                "size",
            ),

            # Experimental heterogeneity
            raw_target_count=(
                "target_name_raw",
                "nunique",
            ),
            medium_count=(
                "medium",
                "nunique",
            ),
            reference_count=(
                "reference",
                "nunique",
            ),
        )
        .reset_index()
    )

    # --------------------------------------------------
    # MIC variability
    # --------------------------------------------------

    pairs["log10_range"] = (
        np.log10(
            pairs["max_mic_ug_ml"]
        )
        -
        np.log10(
            pairs["min_mic_ug_ml"]
        )
    )

    pairs[
        "tenfold_or_more_variation"
    ] = (
        pairs["log10_range"] >= 1
    )

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    OUTPUT_FILE.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    pairs.to_csv(
        OUTPUT_FILE,
        index=False,
    )

    # --------------------------------------------------
    # Summary
    # --------------------------------------------------

    print(
        f"\nPeptide-species pairs: "
        f"{len(pairs)}"
    )

    print(
        f"Unique peptides: "
        f"{pairs['dbaasp_id'].nunique()}"
    )

    print(
        f"Unique species: "
        f"{pairs['ncbi_species'].nunique()}"
    )

    print(
        "\nGram distribution:"
    )

    print(
        pairs[
            "gram_stain"
        ]
        .value_counts()
        .to_string()
    )

    print(
        "\nMeasurements represented per pair:"
    )

    print(
        pairs[
            "measurement_count"
        ]
        .describe()
        .to_string()
    )

    print(
        "\nPairs with >=10-fold experimental variation:"
    )

    print(
        f"  "
        f"{pairs['tenfold_or_more_variation'].sum()} / "
        f"{len(pairs)} "
        f"("
        f"{pairs['tenfold_or_more_variation'].mean() * 100:.2f}%"
        f")"
    )

    print(
        "\nAggregated log10 MIC target:"
    )

    print(
        pairs[
            "log10_mic_ug_ml"
        ]
        .describe()
        .to_string()
    )

    print(
        f"\nSaved to:"
        f"\n  {OUTPUT_FILE}"
    )


if __name__ == "__main__":
    main()