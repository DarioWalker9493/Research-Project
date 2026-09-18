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


def load_activity_lookup(peptide_ids):
    """
    Load DBAASP standardized activity values from raw JSON files.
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
        GRAM_FILE,
        low_memory=False,
    )

    peptide_ids = set(
        df["dbaasp_id"]
        .dropna()
        .astype(str)
    )

    activity_lookup = load_activity_lookup(
        peptide_ids
    )

    df["dbaasp_activity"] = (
        df["activity_id"]
        .map(activity_lookup)
    )

    # --------------------------------------------------
    # Exact measurements only
    # --------------------------------------------------

    exact = df[
        (df["value_type"] == "exact")
        &
        (df["mic_value"] > 0)
        &
        (df["dbaasp_activity"].notna())
    ].copy()

    # ==================================================
    # 1. µg/mL mismatches
    # ==================================================

    ug = exact[
        exact["unit"] == "ug/mL"
    ].copy()

    ug["matches"] = np.isclose(
        ug["dbaasp_activity"],
        ug["mic_value"],
        rtol=1e-6,
        atol=1e-9,
    )

    mismatches = (
        ug[
            ~ug["matches"]
        ]
        .copy()
    )

    print(
        "=============================================="
    )

    print(
        "EXACT ug/mL MISMATCHES"
    )

    print(
        "=============================================="
    )

    print(
        f"Mismatch rows: "
        f"{len(mismatches)}"
    )

    if len(mismatches) == 0:
        print("None")

    else:
        print(
            mismatches[
                [
                    "dbaasp_id",
                    "peptide_name",
                    "ncbi_species",
                    "concentration_raw",
                    "mic_value",
                    "dbaasp_activity",
                    "unit",
                    "activity_id",
                ]
            ]
            .to_string(
                index=False
            )
        )

    # ==================================================
    # 2. µM implied molecular weights
    # ==================================================

    um = exact[
        exact["unit"] == "uM"
    ].copy()

    um["implied_mw"] = (
        um["dbaasp_activity"]
        * 1000
        / um["mic_value"]
    )

    peptide_summary = (
        um.groupby(
            "dbaasp_id"
        )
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

    repeated = peptide_summary[
        peptide_summary[
            "measurements"
        ] > 1
    ].copy()

    repeated[
        "relative_range"
    ] = (
        (
            repeated["max_mw"]
            - repeated["min_mw"]
        )
        /
        repeated["mean_mw"]
    )

    inconsistent_ids = set(
        repeated.loc[
            repeated[
                "relative_range"
            ] >= 0.001,
            "dbaasp_id",
        ]
    )

    inconsistent = (
        um[
            um["dbaasp_id"]
            .isin(
                inconsistent_ids
            )
        ]
        .sort_values(
            [
                "dbaasp_id",
                "activity_id",
            ]
        )
    )

    print(
        "\n=============================================="
    )

    print(
        "INCONSISTENT IMPLIED MOLECULAR WEIGHTS"
    )

    print(
        "=============================================="
    )

    print(
        f"Peptides: "
        f"{len(inconsistent_ids)}"
    )

    if len(inconsistent) == 0:
        print("None")

    else:
        print(
            inconsistent[
                [
                    "dbaasp_id",
                    "peptide_name",
                    "ncbi_species",
                    "concentration_raw",
                    "mic_value",
                    "dbaasp_activity",
                    "implied_mw",
                    "activity_id",
                ]
            ]
            .to_string(
                index=False
            )
        )

    # ==================================================
    # 3. Implausibly small / large implied MW
    # ==================================================

    unusual_mw = (
        um[
            (um["implied_mw"] < 100)
            |
            (um["implied_mw"] > 20000)
        ]
        .copy()
    )

    print(
        "\n=============================================="
    )

    print(
        "EXTREME IMPLIED MOLECULAR WEIGHTS"
    )

    print(
        "=============================================="
    )

    print(
        f"Rows: "
        f"{len(unusual_mw)}"
    )

    if len(unusual_mw) == 0:
        print("None")

    else:
        print(
            unusual_mw[
                [
                    "dbaasp_id",
                    "peptide_name",
                    "sequence_length",
                    "ncbi_species",
                    "mic_value",
                    "dbaasp_activity",
                    "implied_mw",
                ]
            ]
            .drop_duplicates()
            .sort_values(
                "implied_mw"
            )
            .to_string(
                index=False
            )
        )


if __name__ == "__main__":
    main()