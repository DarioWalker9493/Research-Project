import json
from pathlib import Path

import numpy as np
import pandas as pd


GRAM_FILE = Path(
    "data/interim/mic_monomer_gram.csv"
)

PEPTIDE_DIR = Path(
    "data/raw/dbaasp/peptides"
)


def main():
    # --------------------------------------------------
    # Load curated Gram MIC dataset
    # --------------------------------------------------

    df = pd.read_csv(
        GRAM_FILE,
        low_memory=False,
    )

    print(
        f"Gram MIC rows: "
        f"{len(df)}"
    )

    # --------------------------------------------------
    # Read DBAASP activity field from raw JSON files
    # --------------------------------------------------

    needed_peptides = set(
        df["dbaasp_id"]
        .dropna()
        .astype(str)
    )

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

        if dbaasp_id not in needed_peptides:
            continue

        for activity in (
            peptide.get("targetActivities")
            or []
        ):
            activity_id = activity.get("id")

            activity_lookup[
                activity_id
            ] = activity.get("activity")

    # --------------------------------------------------
    # Add DBAASP standardized activity
    # --------------------------------------------------

    df["dbaasp_activity"] = (
        df["activity_id"]
        .map(activity_lookup)
    )

    print(
        f"Rows with DBAASP activity value: "
        f"{df['dbaasp_activity'].notna().sum()}"
    )

    print(
        f"Rows without DBAASP activity value: "
        f"{df['dbaasp_activity'].isna().sum()}"
    )

    # --------------------------------------------------
    # Exact MIC measurements only
    # --------------------------------------------------

    exact = df[
        (df["value_type"] == "exact")
        &
        (df["mic_value"] > 0)
        &
        (df["dbaasp_activity"].notna())
    ].copy()

    # --------------------------------------------------
    # Test original µg/mL measurements
    #
    # If DBAASP activity is standardized to µg/mL,
    # these should be identical.
    # --------------------------------------------------

    ug = exact[
        exact["unit"] == "ug/mL"
    ].copy()

    ug["difference"] = (
        ug["dbaasp_activity"]
        - ug["mic_value"]
    ).abs()

    ug["matches"] = np.isclose(
        ug["dbaasp_activity"],
        ug["mic_value"],
        rtol=1e-6,
        atol=1e-9,
    )

    print(
        "\nExact original ug/mL measurements:"
    )

    print(
        f"  Rows: {len(ug)}"
    )

    print(
        f"  DBAASP activity equals original value: "
        f"{ug['matches'].sum()}"
    )

    if len(ug) > 0:
        print(
            f"  Match rate: "
            f"{ug['matches'].mean() * 100:.3f}%"
        )

    # --------------------------------------------------
    # Test original µM measurements
    #
    # Assuming:
    #
    #   activity = concentration_uM * MW / 1000
    #
    # then:
    #
    #   MW = activity * 1000 / concentration_uM
    # --------------------------------------------------

    um = exact[
        exact["unit"] == "uM"
    ].copy()

    um["implied_mw"] = (
        um["dbaasp_activity"]
        * 1000
        / um["mic_value"]
    )

    print(
        "\nExact original uM measurements:"
    )

    print(
        f"  Rows: {len(um)}"
    )

    print(
        "\nImplied molecular weight (g/mol):"
    )

    print(
        um["implied_mw"]
        .describe()
        .to_string()
    )

    # --------------------------------------------------
    # Most important validation:
    #
    # For the same peptide, implied MW should remain
    # constant across different uM MIC measurements.
    # --------------------------------------------------

    peptide_mw = (
        um.groupby("dbaasp_id")
        .agg(
            measurements=(
                "implied_mw",
                "size",
            ),
            min_mw=(
                "implied_mw",
                "min",
            ),
            max_mw=(
                "implied_mw",
                "max",
            ),
            mean_mw=(
                "implied_mw",
                "mean",
            ),
        )
        .reset_index()
    )

    repeated = peptide_mw[
        peptide_mw["measurements"] > 1
    ].copy()

    repeated["relative_range"] = (
        (
            repeated["max_mw"]
            - repeated["min_mw"]
        )
        /
        repeated["mean_mw"]
    )

    print(
        "\nPeptides with multiple exact uM measurements:"
    )

    print(
        f"  {len(repeated)}"
    )

    if len(repeated) > 0:

        print(
            "\nRelative variation in implied MW "
            "within the same peptide:"
        )

        print(
            repeated["relative_range"]
            .describe()
            .to_string()
        )

        consistent = (
            repeated[
                "relative_range"
            ] < 0.001
        ).sum()

        print(
            f"\nPeptides with <0.1% implied-MW "
            f"variation: "
            f"{consistent}/{len(repeated)} "
            f"({consistent / len(repeated) * 100:.2f}%)"
        )


if __name__ == "__main__":
    main()