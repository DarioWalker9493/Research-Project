import re
from pathlib import Path

import pandas as pd


INPUT_FILE = Path("data/interim/mic_monomer_raw.csv")


def extract_species_name(target_name):
    """
    First conservative attempt to extract a canonical species name.

    Examples:
        Escherichia coli ATCC 25922
            -> Escherichia coli

        Staphylococcus aureus
            -> Staphylococcus aureus

        Bacillus subtilis subsp. spizizenii DSM 347
            -> Bacillus subtilis

        Salmonella enterica subsp. enterica serovar Typhimurium
            -> Salmonella enterica

    Returns None if the beginning of the target name does not look
    like a standard binomial species name.
    """

    if pd.isna(target_name):
        return None

    target_name = str(target_name).strip()

    if not target_name:
        return None

    # Standard binomial form:
    # Genus starts uppercase
    # species starts lowercase
    match = re.match(
        r"^([A-Z][A-Za-z.-]+)\s+([a-z][A-Za-z.-]+)",
        target_name,
    )

    if not match:
        return None

    genus = match.group(1)
    species = match.group(2)

    return f"{genus} {species}"


def main():
    df = pd.read_csv(INPUT_FILE)

    # One copy of each raw target name
    targets = (
        df["target_name_raw"]
        .dropna()
        .drop_duplicates()
        .copy()
    )

    parsed_species = targets.apply(
        extract_species_name
    )

    parsed_count = parsed_species.notna().sum()
    unparsed_count = parsed_species.isna().sum()

    print(
        f"Unique raw target names: {len(targets)}"
    )

    print(
        f"Parsed as Genus species: {parsed_count}"
    )

    print(
        f"Could not parse: {unparsed_count}"
    )

    print(
        f"Parsing coverage: "
        f"{parsed_count / len(targets) * 100:.2f}%"
    )

    # --------------------------------------------------
    # How many canonical species would remain?
    # --------------------------------------------------

    print(
        f"\nUnique parsed species: "
        f"{parsed_species.nunique()}"
    )

    # --------------------------------------------------
    # Most common species across MIC measurements
    # --------------------------------------------------

    df["species_first_pass"] = (
        df["target_name_raw"]
        .apply(extract_species_name)
    )

    print("\nTop 30 parsed species by MIC rows:")

    print(
        df["species_first_pass"]
        .value_counts()
        .head(30)
        .to_string()
    )

    # --------------------------------------------------
    # Inspect values that could not be parsed
    # --------------------------------------------------

    unparsed_targets = targets[
        parsed_species.isna()
    ]

    print(
        "\nFirst 100 target names "
        "that could not be parsed:"
    )

    for target in unparsed_targets.head(100):
        print(f"  {target}")


if __name__ == "__main__":
    main()