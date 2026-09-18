import json
from pathlib import Path

import numpy as np
import pandas as pd


# --------------------------------------------------
# Input / output
# --------------------------------------------------

INPUT_FILE = Path(
    "data/interim/mic_monomer_gram.csv"
)

PEPTIDE_DIR = Path(
    "data/raw/dbaasp/peptides"
)

OUTPUT_FILE = Path(
    "data/interim/mic_gram_standardized.csv"
)

EXCLUDED_FILE = Path(
    "data/interim/mic_gram_standardization_excluded.csv"
)


# --------------------------------------------------
# Standardization strategy
# --------------------------------------------------
#
# DBAASP exposes a standardized activity value in µg/mL.
#
# For measurements originally reported in µg/mL:
#     -> use the original parsed MIC value directly
#
# For measurements originally reported in µM:
#     -> use DBAASP's standardized activity value
#
# This avoids unnecessary conversion of already mass-based
# measurements and protects against rare DBAASP activity-field
# inconsistencies.
#
# For µM-derived conversions, conservative QC is applied:
#
# 1. The implied molecular weight must be physically plausible
#    relative to peptide sequence length.
#
# 2. For peptides with repeated µM measurements, the implied
#    molecular weight should remain consistent across records.
#
# Only exact and mean-with-uncertainty measurements are used
# for this first quantitative regression dataset.
# --------------------------------------------------


def load_dbaasp_activity(peptide_ids):
    """
    Map DBAASP activity IDs to the standardized activity value.
    """

    activity_lookup = {}

    for file_path in PEPTIDE_DIR.glob("*.json"):

        with file_path.open(
            "r",
            encoding="utf-8",
        ) as file:
            peptide = json.load(file)

        dbaasp_id = str(
            peptide.get("dbaaspId")
        )

        if dbaasp_id not in peptide_ids:
            continue

        for activity in (
            peptide.get("targetActivities")
            or []
        ):
            activity_lookup[
                activity.get("id")
            ] = activity.get("activity")

    return activity_lookup


def main():
    # --------------------------------------------------
    # Load Gram dataset
    # --------------------------------------------------

    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    # --------------------------------------------------
    # Keep first quantitative regression candidates
    # --------------------------------------------------

    candidates = df[
        df["value_type"].isin(
            [
                "exact",
                "mean_with_uncertainty",
            ]
        )
        &
        df["unit"].isin(
            [
                "uM",
                "ug/mL",
            ]
        )
        &
        df["mic_value"].notna()
        &
        (df["mic_value"] > 0)
    ].copy()

    print(
        f"Quantitative candidate rows: "
        f"{len(candidates)}"
    )

    # --------------------------------------------------
    # Load DBAASP standardized activity
    # --------------------------------------------------

    peptide_ids = set(
        candidates["dbaasp_id"]
        .dropna()
        .astype(str)
    )

    activity_lookup = load_dbaasp_activity(
        peptide_ids
    )

    candidates["dbaasp_activity"] = (
        candidates["activity_id"]
        .map(activity_lookup)
    )

    # --------------------------------------------------
    # Original µg/mL measurements
    # --------------------------------------------------

    direct = candidates[
        candidates["unit"] == "ug/mL"
    ].copy()

    direct["mic_ug_ml"] = (
        direct["mic_value"]
    )

    direct["normalization_method"] = (
        "original_ug_ml"
    )

    direct["implied_mw"] = np.nan
    direct["conversion_qc_pass"] = True
    direct["exclusion_reason"] = None

    # --------------------------------------------------
    # Original µM measurements
    # --------------------------------------------------

    converted = candidates[
        candidates["unit"] == "uM"
    ].copy()

    # DBAASP activity is treated as standardized µg/mL
    converted["mic_ug_ml"] = (
        converted["dbaasp_activity"]
    )

    converted["normalization_method"] = (
        "dbaasp_activity_from_uM"
    )

    # --------------------------------------------------
    # Implied molecular weight
    #
    # µg/mL = µM * MW / 1000
    #
    # therefore:
    #
    # MW = activity * 1000 / MIC_uM
    # --------------------------------------------------

    converted["implied_mw"] = (
        converted["dbaasp_activity"]
        * 1000
        / converted["mic_value"]
    )

    # --------------------------------------------------
    # Molecular-weight plausibility relative to length
    #
    # These limits are deliberately broad.
    #
    # Typical amino-acid residues are ~57-186 Da.
    # Allowing 50-1000 Da per sequence position permits
    # substantial modifications while rejecting obvious
    # conversion failures.
    # --------------------------------------------------

    converted["mw_per_position"] = (
        converted["implied_mw"]
        / converted["sequence_length"]
    )

    converted["mw_plausible"] = (
        converted["mw_per_position"]
        .between(
            50,
            1000,
            inclusive="both",
        )
    )

    # --------------------------------------------------
    # Peptide-level consistency
    # --------------------------------------------------

    peptide_mw_summary = (
        converted
        .groupby("dbaasp_id")
        .agg(
            mw_measurements=(
                "implied_mw",
                "size",
            ),
            min_implied_mw=(
                "implied_mw",
                "min",
            ),
            max_implied_mw=(
                "implied_mw",
                "max",
            ),
            median_implied_mw=(
                "implied_mw",
                "median",
            ),
        )
        .reset_index()
    )

    peptide_mw_summary[
        "relative_mw_range"
    ] = (
        (
            peptide_mw_summary[
                "max_implied_mw"
            ]
            -
            peptide_mw_summary[
                "min_implied_mw"
            ]
        )
        /
        peptide_mw_summary[
            "median_implied_mw"
        ]
    )

    # Repeated measurements should imply essentially
    # the same peptide molecular weight.
    peptide_mw_summary[
        "mw_consistent"
    ] = (
        (
            peptide_mw_summary[
                "mw_measurements"
            ] == 1
        )
        |
        (
            peptide_mw_summary[
                "relative_mw_range"
            ] <= 0.01
        )
    )

    converted = converted.merge(
        peptide_mw_summary[
            [
                "dbaasp_id",
                "mw_measurements",
                "median_implied_mw",
                "relative_mw_range",
                "mw_consistent",
            ]
        ],
        on="dbaasp_id",
        how="left",
        validate="many_to_one",
    )

    # --------------------------------------------------
    # Conversion QC
    # --------------------------------------------------

    converted[
        "conversion_qc_pass"
    ] = (
        converted[
            "dbaasp_activity"
        ].notna()
        &
        (
            converted[
                "dbaasp_activity"
            ] > 0
        )
        &
        converted[
            "mw_plausible"
        ]
        &
        converted[
            "mw_consistent"
        ]
    )

    def exclusion_reason(row):

        if pd.isna(
            row["dbaasp_activity"]
        ):
            return "missing_dbaasp_activity"

        if row["dbaasp_activity"] <= 0:
            return "nonpositive_dbaasp_activity"

        if not row["mw_plausible"]:
            return "implausible_implied_mw"

        if not row["mw_consistent"]:
            return "inconsistent_implied_mw"

        return None

    converted[
        "exclusion_reason"
    ] = converted.apply(
        exclusion_reason,
        axis=1,
    )

    # --------------------------------------------------
    # Separate accepted and rejected µM conversions
    # --------------------------------------------------

    converted_good = (
        converted[
            converted[
                "conversion_qc_pass"
            ]
        ]
        .copy()
    )

    converted_bad = (
        converted[
            ~converted[
                "conversion_qc_pass"
            ]
        ]
        .copy()
    )

    # --------------------------------------------------
    # Combine direct µg/mL and accepted converted µM
    # --------------------------------------------------

    standardized = pd.concat(
        [
            direct,
            converted_good,
        ],
        ignore_index=True,
        sort=False,
    )

    # --------------------------------------------------
    # Log-transform target
    # --------------------------------------------------

    standardized[
        "log10_mic_ug_ml"
    ] = np.log10(
        standardized[
            "mic_ug_ml"
        ]
    )

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    OUTPUT_FILE.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    standardized.to_csv(
        OUTPUT_FILE,
        index=False,
    )

    converted_bad.to_csv(
        EXCLUDED_FILE,
        index=False,
    )

    # --------------------------------------------------
    # Summary
    # --------------------------------------------------

    print(
        f"\nOriginal ug/mL rows retained: "
        f"{len(direct)}"
    )

    print(
        f"uM rows before conversion QC: "
        f"{len(converted)}"
    )

    print(
        f"uM rows passing conversion QC: "
        f"{len(converted_good)}"
    )

    print(
        f"uM rows excluded by conversion QC: "
        f"{len(converted_bad)}"
    )

    print(
        "\nConversion exclusion reasons:"
    )

    if len(converted_bad) == 0:
        print("None")

    else:
        print(
            converted_bad[
                "exclusion_reason"
            ]
            .value_counts()
            .to_string()
        )

    print(
        f"\nFinal standardized MIC rows: "
        f"{len(standardized)}"
    )

    print(
        f"Unique peptides: "
        f"{standardized['dbaasp_id'].nunique()}"
    )

    print(
        f"Unique NCBI species: "
        f"{standardized['ncbi_species'].nunique()}"
    )

    print(
        "\nGram distribution:"
    )

    print(
        standardized[
            "gram_stain"
        ]
        .value_counts()
        .to_string()
    )

    print(
        "\nNormalization methods:"
    )

    print(
        standardized[
            "normalization_method"
        ]
        .value_counts()
        .to_string()
    )

    print(
        "\nStandardized MIC summary (µg/mL):"
    )

    print(
        standardized[
            "mic_ug_ml"
        ]
        .describe()
        .to_string()
    )

    print(
        f"\nSaved standardized dataset to:"
        f"\n  {OUTPUT_FILE}"
    )

    print(
        f"\nSaved conversion-QC exclusions to:"
        f"\n  {EXCLUDED_FILE}"
    )


if __name__ == "__main__":
    main()