from pathlib import Path

import pandas as pd


INPUT_FILE = Path("data/interim/mic_monomer_raw.csv")


def main():
    df = pd.read_csv(INPUT_FILE)

    unparsed = df[df["value_type"] == "unparsed"].copy()
    missing = df[df["value_type"] == "missing"].copy()

    print(f"Total MIC rows: {len(df)}")
    print(f"Unparsed rows: {len(unparsed)}")
    print(f"Missing rows: {len(missing)}")

    print("\nUnique unparsed concentration values:")
    print(
        unparsed["concentration_raw"]
        .value_counts(dropna=False)
        .to_string()
    )

    print("\nMissing concentration values:")
    print(
        missing["concentration_raw"]
        .value_counts(dropna=False)
        .to_string()
    )


if __name__ == "__main__":
    main()