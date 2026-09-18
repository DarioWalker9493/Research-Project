#clean_data.py

#cleaning data
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import re


RAW_DIR = Path("data/raw/dbaasp/exploration")
OUTPUT_DIR = Path("data/interim")


def load_json_files() -> list[dict]:
    records: list[dict] = []

    for path in RAW_DIR.glob("DBAASP*.json"):
        with path.open("r", encoding="utf-8") as file:
            data = json.load(file)

        records.append(data)

    return records

def parse_concentration(raw_value: object) -> dict[str, object]:
    """Parse common concentration formats from DBAASP."""

    if raw_value is None:
        return {
            "value_type": "missing",
            "central_value": None,
            "lower_bound": None,
            "upper_bound": None,
            "uncertainty": None,
        }

    raw = str(raw_value).strip()

    if not raw:
        return {
            "value_type": "missing",
            "central_value": None,
            "lower_bound": None,
            "upper_bound": None,
            "uncertainty": None,
        }

    normalized = (
        raw.replace(",", ".")
        .replace("–", "-")
        .replace("—", "-")
        .replace(" ", "")
    )

    if normalized.lower() in {"na", "n/a", "nan", "none", "-"}:
        return {
            "value_type": "missing",
            "central_value": None,
            "lower_bound": None,
            "upper_bound": None,
            "uncertainty": None,
        }




    # Exact value, e.g. 14.5
    if re.fullmatch(r"\d+(?:\.\d+)?", normalized):
        value = float(normalized)

        return {
            "value_type": "exact",
            "central_value": value,
            "lower_bound": value,
            "upper_bound": value,
            "uncertainty": None,
        }

    # Right- or left-censored, e.g. >100, <=2
    match = re.fullmatch(r"(>=|<=|>|<)(\d+(?:\.\d+)?)", normalized)
    if match:
        relation, number = match.groups()
        value = float(number)

        if relation in {">", ">="}:
            return {
                "value_type": "right_censored",
                "central_value": None,
                "lower_bound": value,
                "upper_bound": None,
                "uncertainty": None,
            }

        return {
            "value_type": "left_censored",
            "central_value": None,
            "lower_bound": None,
            "upper_bound": value,
            "uncertainty": None,
        }

    # Range, e.g. 0.73-11.68
    match = re.fullmatch(
        r"(\d+(?:\.\d+)?)-(\d+(?:\.\d+)?)",
        normalized,
    )
    if match:
        lower, upper = map(float, match.groups())

        return {
            "value_type": "range",
            "central_value": (lower + upper) / 2,
            "lower_bound": lower,
            "upper_bound": upper,
            "uncertainty": None,
        }

    # Mean ± uncertainty, e.g. 2.33±0.24
    match = re.fullmatch(
        r"(\d+(?:\.\d+)?)±(\d+(?:\.\d+)?)",
        normalized,
    )
    if match:
        mean, uncertainty = map(float, match.groups())

        return {
            "value_type": "mean_with_uncertainty",
            "central_value": mean,
            "lower_bound": None,
            "upper_bound": None,
            "uncertainty": uncertainty,
        }

    return {
        "value_type": "unparsed",
        "central_value": None,
        "lower_bound": None,
        "upper_bound": None,
        "uncertainty": None,
    }

def normalize_unit(raw_unit: object) -> str | None:
    """Standardize common concentration units from DBAASP."""

    if raw_unit is None:
        return None

    unit = str(raw_unit).strip()

    if not unit:
        return None

    normalized = (
        unit.lower()
        .replace("μ", "µ")
        .replace(" ", "")
    )

    aliases = {
        "µm": "uM",
        "um": "uM",
        "nm": "nM",
        "µg/ml": "ug/mL",
        "ug/ml": "ug/mL",
        "mg/l": "ug/mL",
    }

    return aliases.get(normalized, unit)



def extract_target_activities(peptides: list[dict]) -> pd.DataFrame:
    rows: list[dict] = []

    for peptide in peptides:
        peptide_id = peptide.get("id")
        dbaasp_id = peptide.get("dbaaspId")
        sequence = peptide.get("sequence")
        peptide_name = peptide.get("name")
        monomers = peptide.get("monomers", [])
        complexity = (
                peptide.get("complexity") or {}
        ).get("name")

        for activity in peptide.get("targetActivities", []):
            target_species = activity.get("targetSpecies") or {}
            measure_group = activity.get("activityMeasureGroup") or {}
            unit = activity.get("unit") or {}
            medium = activity.get("medium") or {}

            rows.append(
                {
                    "peptide_id": peptide_id,
                    "dbaasp_id": dbaasp_id,
                    "peptide_name": peptide_name,
                    "sequence": sequence,
                    "monomers_raw": monomers,
                    "activity_id": activity.get("id"),
                    "target_species_raw": target_species.get("name"),
                    "measure_type": measure_group.get("name"),
                    "concentration_raw": activity.get("concentration"),
                    "unit_raw": unit.get("name"),
                    "medium_raw": medium.get("name"),
                    "reference": activity.get("reference"),
                    "note": activity.get("note"),
                    "complexity": complexity,
                    
                }
            )

    return pd.DataFrame(rows)


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    peptides = load_json_files()
    activities = extract_target_activities(peptides)


    missing_sequences = activities["sequence"].isna().sum()

    empty_sequences = (
        activities["sequence"]
        .fillna("")
        .str.strip()
        .eq("")
        .sum()
    )

    print()
    print("Sequence quality:")
    print(f"Missing sequences: {missing_sequences}")
    print(f"Empty sequences: {empty_sequences}")


    sequence_missing_mask = (
        activities["sequence"]
        .fillna("")
        .str.strip()
        .eq("")
    )

    peptides_without_sequence = (
        activities.loc[
            sequence_missing_mask,
            [
                "peptide_id",
                "dbaasp_id",
                "peptide_name",
            ],
        ]
        .drop_duplicates()
    )

    print()
    print("Peptides without a sequence:")
    print(peptides_without_sequence.to_string(index=False))


    print()
    print("Peptides without a sequence and their monomers:")

    print(
        activities.loc[
            sequence_missing_mask,
            [
                "peptide_id",
                "dbaasp_id",
                "peptide_name",
                "monomers_raw",
            ],
        ]
        .drop_duplicates(subset=["peptide_id"])
        .to_string(index=False)
    )


    parsed = activities["concentration_raw"].apply(parse_concentration)
    parsed_df = pd.DataFrame(parsed.tolist())

    activities = pd.concat(
        [
            activities.reset_index(drop=True),
            parsed_df.reset_index(drop=True),
        ],
        axis=1,
    )

    activities["unit_normalized"] = activities["unit_raw"].apply(
        normalize_unit
    )

    activities["is_mic"] = (
        activities["measure_type"]
        .fillna("")
        .str.strip()
        .str.upper()
        .eq("MIC")
    )

    mic_rows = activities[activities["is_mic"]].copy()

    print()
    print("MIC units:")
    print(mic_rows["unit_normalized"].value_counts(dropna=False))

    print()
    print("MIC value types:")
    print(mic_rows["value_type"].value_counts(dropna=False))




    print()
    print("Activity measure types:")
    print(activities["measure_type"].value_counts(dropna=False))

    print()
    print("MIC rows:")
    print(activities["is_mic"].value_counts(dropna=False))
    
    print()
    print("Concentration value types:")
    print(activities["value_type"].value_counts(dropna=False))

    print()
    print("Normalized units:")
    print(activities["unit_normalized"].value_counts(dropna=False))

    print()
    print("Complexity:")
    print(
        activities
        .groupby("dbaasp_id")
        .first()["complexity"]
        .value_counts(dropna=False)
    )




    unparsed_values = (
        activities.loc[
            activities["value_type"] == "unparsed",
            "concentration_raw",
        ]
        .dropna()
        .drop_duplicates()
        .sort_values()
    )

    print()
    print("Unparsed concentration values:")
    print(unparsed_values.to_string(index=False))

    output_path = OUTPUT_DIR / "target_activities_exploration.csv"
    activities.to_csv(output_path, index=False)

    print(f"Loaded peptides: {len(peptides)}")
    print(f"Extracted target activities: {len(activities)}")
    print(f"Saved: {output_path}")
    print()
    print(activities.head())


if __name__ == "__main__":
    main()