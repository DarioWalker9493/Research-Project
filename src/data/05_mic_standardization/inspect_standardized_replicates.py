from pathlib import Path

import numpy as np
import pandas as pd


INPUT_FILE = Path(
    "data/interim/mic_gram_standardized.csv"
)


def main():

    # --------------------------------------------------
    # Load standardized MIC dataset
    # --------------------------------------------------

    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    print(
        f"Standardized MIC rows: "
        f"{len(df)}"
    )

    # --------------------------------------------------
    # Peptide-species pairs
    # --------------------------------------------------

    pair_columns = [
        "dbaasp_id",
        "ncbi_species_taxid",
    ]

    pair_summary = (
        df.groupby(
            pair_columns,
            dropna=False,
        )
        .agg(
            measurement_count=(
                "mic_ug_ml",
                "size",
            ),
            min_mic=(
                "mic_ug_ml",
                "min",
            ),
            median_mic=(
                "mic_ug_ml",
                "median",
            ),
            max_mic=(
                "mic_ug_ml",
                "max",
            ),
            raw_targets=(
                "target_name_raw",
                "nunique",
            ),
            media=(
                "medium",
                "nunique",
            ),
            references=(
                "reference",
                "nunique",
            ),
        )
        .reset_index()
    )

    # --------------------------------------------------
    # MIC variation on log10 scale
    # --------------------------------------------------

    pair_summary[
        "log10_range"
    ] = (
        np.log10(
            pair_summary["max_mic"]
        )
        -
        np.log10(
            pair_summary["min_mic"]
        )
    )

    repeated = pair_summary[
        pair_summary[
            "measurement_count"
        ] > 1
    ].copy()

    print(
        f"\nUnique peptide-species pairs: "
        f"{len(pair_summary)}"
    )

    print(
        f"Pairs with >1 measurement: "
        f"{len(repeated)}"
    )

    print(
        f"Fraction of pairs repeated: "
        f"{len(repeated) / len(pair_summary) * 100:.2f}%"
    )

    # --------------------------------------------------
    # Rows represented by repeated pairs
    # --------------------------------------------------

    repeated_rows = (
        repeated[
            "measurement_count"
        ]
        .sum()
    )

    print(
        f"\nMIC rows belonging to repeated pairs: "
        f"{repeated_rows}"
    )

    print(
        f"Fraction of MIC rows in repeated pairs: "
        f"{repeated_rows / len(df) * 100:.2f}%"
    )

    # --------------------------------------------------
    # Number of measurements per pair
    # --------------------------------------------------

    print(
        "\nMeasurements per peptide-species pair:"
    )

    print(
        pair_summary[
            "measurement_count"
        ]
        .describe()
        .to_string()
    )

    # --------------------------------------------------
    # Variation between measurements
    # --------------------------------------------------

    print(
        "\nLog10 MIC range within repeated pairs:"
    )

    print(
        repeated[
            "log10_range"
        ]
        .describe()
        .to_string()
    )

    # --------------------------------------------------
    # Large disagreement
    # --------------------------------------------------

    tenfold = repeated[
        repeated[
            "log10_range"
        ] >= 1
    ]

    print(
        "\nRepeated pairs differing by >=10-fold:"
    )

    print(
        f"  {len(tenfold)} / "
        f"{len(repeated)} "
        f"({len(tenfold) / len(repeated) * 100:.2f}%)"
    )

    # --------------------------------------------------
    # Possible sources of variation
    # --------------------------------------------------

    multiple_targets = repeated[
        repeated[
            "raw_targets"
        ] > 1
    ]

    multiple_media = repeated[
        repeated[
            "media"
        ] > 1
    ]

    multiple_references = repeated[
        repeated[
            "references"
        ] > 1
    ]

    print(
        "\nRepeated pairs containing multiple "
        "raw target names / strains:"
    )

    print(
        f"  {len(multiple_targets)}"
    )

    print(
        "\nRepeated pairs containing multiple media:"
    )

    print(
        f"  {len(multiple_media)}"
    )

    print(
        "\nRepeated pairs coming from multiple references:"
    )

    print(
        f"  {len(multiple_references)}"
    )

    # --------------------------------------------------
    # Most frequently measured pairs
    # --------------------------------------------------

    pair_info = (
        df[
            [
                "dbaasp_id",
                "peptide_name",
                "ncbi_species_taxid",
                "ncbi_species",
            ]
        ]
        .drop_duplicates(
            subset=[
                "dbaasp_id",
                "ncbi_species_taxid",
            ]
        )
    )

    top_pairs = (
        pair_summary
        .sort_values(
            "measurement_count",
            ascending=False,
        )
        .head(20)
        .merge(
            pair_info,
            on=[
                "dbaasp_id",
                "ncbi_species_taxid",
            ],
            how="left",
        )
    )

    print(
        "\nMost frequently measured "
        "peptide-species pairs:"
    )

    print(
        top_pairs[
            [
                "dbaasp_id",
                "peptide_name",
                "ncbi_species",
                "measurement_count",
                "min_mic",
                "median_mic",
                "max_mic",
                "log10_range",
            ]
        ]
        .to_string(
            index=False
        )
    )


if __name__ == "__main__":
    main()