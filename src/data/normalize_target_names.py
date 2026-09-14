import re
from pathlib import Path

import pandas as pd


INPUT_FILE = Path("data/interim/mic_monomer_raw.csv")

OUTPUT_FILE = Path(
    "data/interim/mic_monomer_species.csv"
)

MAPPING_FILE = Path(
    "data/interim/target_species_mapping.csv"
)


# --------------------------------------------------
# Explicit corrections for clearly malformed
# DBAASP target names
# --------------------------------------------------

MANUAL_CORRECTIONS = {
    "Haemophilus Influenzae":
        "Haemophilus influenzae",

    "Acinetobacter Junii DSMZ 14968":
        "Acinetobacter junii",

    "hotobacterium damselae subsp. damselae MT1415":
        "Photobacterium damselae",

    "hotobacterium damselae subsp. damselae":
        "Photobacterium damselae",

    "hotobacterium damselae subsp. damselae EPOY8803 II":
        "Photobacterium damselae",
}


def extract_species_name(target_name):
    """
    Extract a conservative canonical Genus species name.

    Examples
    --------
    Escherichia coli ATCC 25922
        -> Escherichia coli

    Staphylococcus aureus
        -> Staphylococcus aureus

    Bacillus subtilis subsp. spizizenii DSM 347
        -> Bacillus subtilis

    Salmonella enterica subsp. enterica serovar Typhimurium
        -> Salmonella enterica

    Malformed names that can be corrected with high
    confidence are handled using MANUAL_CORRECTIONS.

    Ambiguous names remain missing rather than being guessed.
    """

    if pd.isna(target_name):
        return None

    target_name = str(target_name).strip()

    if not target_name:
        return None

    # ----------------------------------------------
    # Known explicit corrections
    # ----------------------------------------------

    if target_name in MANUAL_CORRECTIONS:
        return MANUAL_CORRECTIONS[target_name]

    # ----------------------------------------------
    # Standard binomial nomenclature
    # ----------------------------------------------

    match = re.match(
        r"^([A-Z][A-Za-z.-]+)\s+"
        r"([a-z][A-Za-z.-]+)",
        target_name,
    )

    if not match:
        return None

    genus = match.group(1)
    species = match.group(2)

    return f"{genus} {species}"


def main():

    # low_memory=False prevents mixed-type warnings
    # for columns such as pH.
    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    # --------------------------------------------------
    # Add normalized species column
    # --------------------------------------------------

    df["species_name"] = (
        df["target_name_raw"]
        .apply(extract_species_name)
    )

    # --------------------------------------------------
    # Build raw-target -> species mapping table
    # --------------------------------------------------

    mapping = (
        df[
            [
                "target_name_raw",
                "species_name",
            ]
        ]
        .drop_duplicates()
        .sort_values(
            "target_name_raw",
            na_position="last",
        )
        .reset_index(drop=True)
    )

    # Add parsing status
    mapping["species_parsed"] = (
        mapping["species_name"]
        .notna()
    )

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    OUTPUT_FILE.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    df.to_csv(
        OUTPUT_FILE,
        index=False,
    )

    mapping.to_csv(
        MAPPING_FILE,
        index=False,
    )

    # --------------------------------------------------
    # Summary
    # --------------------------------------------------

    print(
        f"Total MIC rows: {len(df)}"
    )

    print(
        f"Unique raw targets: "
        f"{df['target_name_raw'].nunique()}"
    )

    print(
        f"Unique normalized species: "
        f"{df['species_name'].nunique()}"
    )

    parsed_rows = (
        df["species_name"]
        .notna()
        .sum()
    )

    unresolved_rows = (
        df["species_name"]
        .isna()
        .sum()
    )

    print(
        f"MIC rows with normalized species: "
        f"{parsed_rows}"
    )

    print(
        f"MIC rows without normalized species: "
        f"{unresolved_rows}"
    )

    print(
        f"Row-level coverage: "
        f"{parsed_rows / len(df) * 100:.3f}%"
    )

    # --------------------------------------------------
    # Unresolved targets
    # --------------------------------------------------

    unresolved = (
        df.loc[
            df["species_name"].isna(),
            "target_name_raw",
        ]
        .value_counts(
            dropna=False
        )
    )

    print(
        "\nUnresolved target names:"
    )

    if len(unresolved) == 0:
        print("  None")
    else:
        print(
            unresolved.to_string()
        )

    print(
        f"\nSaved normalized dataset to:"
        f"\n  {OUTPUT_FILE}"
    )

    print(
        f"\nSaved target mapping to:"
        f"\n  {MAPPING_FILE}"
    )


if __name__ == "__main__":
    main()