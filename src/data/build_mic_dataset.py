import json
import re
from pathlib import Path

import pandas as pd


PEPTIDE_DIR = Path("data/raw/dbaasp/peptides")
OUTPUT_DIR = Path("data/interim")
OUTPUT_FILE = OUTPUT_DIR / "mic_monomer_raw.csv"


def get_name(value):
    """
    Extract the 'name' field from DBAASP objects.

    Examples:
        {"name": "µM"} -> "µM"
        {"name": "Escherichia coli ATCC 25922"} ->
            "Escherichia coli ATCC 25922"
    """
    if isinstance(value, dict):
        return value.get("name")

    if isinstance(value, str):
        return value

    return None


def normalize_unit(unit):
    """
    Normalize common MIC concentration units.
    """
    if unit is None:
        return None

    unit = str(unit).strip()

    unit = unit.replace("μ", "µ")

    normalized = unit.lower()

    if normalized in {
        "µm",
        "um",
    }:
        return "uM"

    if normalized in {
        "µg/ml",
        "ug/ml",
        "mg/l",
    }:
        return "ug/mL"

    if normalized == "nm":
        return "nM"

    return unit


def parse_concentration(raw_value):
    """
    Parse DBAASP MIC concentration values.

    Returns:
        value_type
        value
        lower
        upper
        uncertainty
    """

    result = {
        "value_type": None,
        "value": None,
        "lower": None,
        "upper": None,
        "uncertainty": None,
    }

    if raw_value is None:
        result["value_type"] = "missing"
        return result

    text = str(raw_value).strip()

    if text.lower() in {
        "",
        "na",
        "n/a",
        "nan",
        "none",
        "-",
    }:
        result["value_type"] = "missing"
        return result

    # Normalize formatting
    text = text.replace(",", ".")
    text = text.replace("–", "-")
    text = text.replace("—", "-")
    text = text.replace("−", "-")
    text = re.sub(r"\s+", "", text)

    # ----------------------------------------
    # Mean ± uncertainty
    # Example: 2.33±0.24
    # ----------------------------------------

    match = re.fullmatch(
        r"([0-9]*\.?[0-9]+)±([0-9]*\.?[0-9]+)",
        text,
    )

    if match:
        value = float(match.group(1))
        uncertainty = float(match.group(2))

        result["value_type"] = "mean_with_uncertainty"
        result["value"] = value
        result["uncertainty"] = uncertainty

        return result

    # ----------------------------------------
    # Right censored
    # Example: >100 or >=100
    # ----------------------------------------

    match = re.fullmatch(
        r">=?([0-9]*\.?[0-9]+)",
        text,
    )

    if match:
        value = float(match.group(1))

        result["value_type"] = "right_censored"
        result["lower"] = value

        return result

    # ----------------------------------------
    # Left censored
    # Example: <1 or <=1
    # ----------------------------------------

    match = re.fullmatch(
        r"<=?([0-9]*\.?[0-9]+)",
        text,
    )

    if match:
        value = float(match.group(1))

        result["value_type"] = "left_censored"
        result["upper"] = value

        return result

    # ----------------------------------------
    # Range
    # Example: 11-15
    # ----------------------------------------

    match = re.fullmatch(
        r"([0-9]*\.?[0-9]+)-([0-9]*\.?[0-9]+)",
        text,
    )

    if match:
        lower = float(match.group(1))
        upper = float(match.group(2))

        result["value_type"] = "range"
        result["lower"] = lower
        result["upper"] = upper
        result["value"] = (lower + upper) / 2

        return result

    # ----------------------------------------
    # Exact numeric value
    # ----------------------------------------

    match = re.fullmatch(
        r"[0-9]*\.?[0-9]+",
        text,
    )

    if match:
        value = float(text)

        result["value_type"] = "exact"
        result["value"] = value
        result["lower"] = value
        result["upper"] = value

        return result

    # ----------------------------------------
    # Anything not recognized
    # ----------------------------------------

    result["value_type"] = "unparsed"

    return result


def main():
    rows = []

    files = list(PEPTIDE_DIR.glob("*.json"))

    for file_path in files:

        with file_path.open(
            "r",
            encoding="utf-8",
        ) as file:
            peptide = json.load(file)

        # ----------------------------------------
        # Keep monomers only
        # ----------------------------------------

        complexity = peptide.get("complexity")

        complexity_name = get_name(complexity)

        if complexity_name != "Monomer":
            continue

        sequence = peptide.get("sequence")

        if not sequence:
            continue

        sequence = sequence.strip()

        # ----------------------------------------
        # Peptide information
        # ----------------------------------------

        peptide_id = peptide.get("id")
        dbaasp_id = peptide.get("dbaaspId")
        peptide_name = peptide.get("name")

        # ----------------------------------------
        # Activity records
        # ----------------------------------------

        target_activities = (
            peptide.get("targetActivities")
            or []
        )

        for activity in target_activities:

            measure = activity.get(
                "activityMeasureValue"
            )

            if not isinstance(measure, str):
                continue

            if measure.strip().upper() != "MIC":
                continue

            # ----------------------------------------
            # Target
            # ----------------------------------------

            target_species = activity.get(
                "targetSpecies"
            )

            target_name = get_name(
                target_species
            )

            # ----------------------------------------
            # Unit
            # ----------------------------------------

            unit_raw = get_name(
                activity.get("unit")
            )

            unit = normalize_unit(unit_raw)

            # ----------------------------------------
            # Concentration
            # ----------------------------------------

            concentration_raw = activity.get(
                "concentration"
            )

            concentration = parse_concentration(
                concentration_raw
            )

            # ----------------------------------------
            # Row
            # ----------------------------------------

            row = {
                "peptide_id": peptide_id,
                "dbaasp_id": dbaasp_id,
                "peptide_name": peptide_name,
                "sequence": sequence,
                "sequence_length": len(sequence),

                "activity_id": activity.get("id"),

                "target_name_raw": target_name,

                "concentration_raw": concentration_raw,

                "value_type": concentration[
                    "value_type"
                ],

                "mic_value": concentration[
                    "value"
                ],

                "mic_lower": concentration[
                    "lower"
                ],

                "mic_upper": concentration[
                    "upper"
                ],

                "mic_uncertainty": concentration[
                    "uncertainty"
                ],

                "unit_raw": unit_raw,
                "unit": unit,

                "medium": get_name(
                    activity.get("medium")
                ),

                "ph": activity.get("ph"),

                "reference": activity.get(
                    "reference"
                ),

                "note": activity.get("note"),
            }

            rows.append(row)

    # ----------------------------------------
    # DataFrame
    # ----------------------------------------

    df = pd.DataFrame(rows)

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    df.to_csv(
        OUTPUT_FILE,
        index=False,
    )

    # ----------------------------------------
    # Summary
    # ----------------------------------------

    print(f"MIC rows: {len(df)}")

    print(
        f"Unique peptides: "
        f"{df['dbaasp_id'].nunique()}"
    )

    print(
        f"Unique raw targets: "
        f"{df['target_name_raw'].nunique()}"
    )

    print("\nUnits:")

    print(
        df["unit"]
        .value_counts(dropna=False)
    )

    print("\nMIC value types:")

    print(
        df["value_type"]
        .value_counts(dropna=False)
    )

    print(
        f"\nSaved to: {OUTPUT_FILE}"
    )


if __name__ == "__main__":
    main()