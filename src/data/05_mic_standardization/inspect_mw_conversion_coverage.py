import json
from pathlib import Path

import pandas as pd


# --------------------------------------------------
# Input files
# --------------------------------------------------

GRAM_FILE = Path(
    "data/interim/mic_monomer_gram.csv"
)

PEPTIDE_DIR = Path(
    "data/raw/dbaasp/peptides"
)


# --------------------------------------------------
# Canonical amino acids
# --------------------------------------------------

STANDARD_AMINO_ACIDS = set(
    "ACDEFGHIKLMNPQRSTVWY"
)


def is_standard_linear_peptide(peptide):
    """
    Return True only if the peptide can conservatively be
    treated as a standard unmodified linear peptide.

    Requirements:
      - sequence contains only the 20 canonical amino acids
      - uppercase sequence only
      - no unusual amino acids
      - no N-terminal modification
      - no C-terminal modification
      - no intra-chain bonds
      - no inter-chain bonds
      - no coordination bonds

    This is intentionally conservative. Peptides excluded
    here may still be convertible later using structural
    information such as SMILES.
    """

    sequence = peptide.get("sequence")

    if not isinstance(sequence, str):
        return False

    sequence = sequence.strip()

    if not sequence:
        return False

    # Only canonical uppercase amino acids
    if not set(sequence).issubset(
        STANDARD_AMINO_ACIDS
    ):
        return False

    # No terminal modifications
    if peptide.get("nTerminus") is not None:
        return False

    if peptide.get("cTerminus") is not None:
        return False

    # No unusual amino acids
    if peptide.get("unusualAminoAcids"):
        return False

    # No non-standard bonds / cyclization
    if peptide.get("intrachainBonds"):
        return False

    if peptide.get("interchainBonds"):
        return False

    if peptide.get("coordinationBonds"):
        return False

    return True


def main():
    # --------------------------------------------------
    # Load Gram MIC dataset
    # --------------------------------------------------

    df = pd.read_csv(
        GRAM_FILE,
        low_memory=False,
    )

    # --------------------------------------------------
    # Keep µg/mL MIC measurements
    # --------------------------------------------------

    ug_ml = df[
        df["unit"] == "ug/mL"
    ].copy()

    print(
        f"Total ug/mL MIC rows: "
        f"{len(ug_ml)}"
    )

    print(
        f"Unique peptides with ug/mL MICs: "
        f"{ug_ml['dbaasp_id'].nunique()}"
    )

    # --------------------------------------------------
    # Peptide IDs needed from raw DBAASP
    # --------------------------------------------------

    peptide_ids = set(
        ug_ml["dbaasp_id"]
        .dropna()
        .astype(str)
    )

    peptide_status = {}

    # --------------------------------------------------
    # Inspect raw peptide records
    # --------------------------------------------------

    for file_path in PEPTIDE_DIR.glob(
        "*.json"
    ):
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

        peptide_status[dbaasp_id] = (
            is_standard_linear_peptide(
                peptide
            )
        )

    # --------------------------------------------------
    # Map conversion eligibility onto MIC rows
    # --------------------------------------------------

    ug_ml[
        "sequence_mw_convertible"
    ] = (
        ug_ml["dbaasp_id"]
        .astype(str)
        .map(peptide_status)
        .fillna(False)
        .astype(bool)
    )

    convertible = ug_ml[
        ug_ml[
            "sequence_mw_convertible"
        ]
    ]

    non_convertible = ug_ml[
        ~ug_ml[
            "sequence_mw_convertible"
        ]
    ]

    # --------------------------------------------------
    # Overall coverage
    # --------------------------------------------------

    print(
        f"\nConvertible ug/mL MIC rows: "
        f"{len(convertible)}"
    )

    print(
        f"Non-convertible ug/mL MIC rows: "
        f"{len(non_convertible)}"
    )

    print(
        f"Row-level conversion coverage: "
        f"{len(convertible) / len(ug_ml) * 100:.2f}%"
    )

    # --------------------------------------------------
    # Peptide-level coverage
    # --------------------------------------------------

    convertible_peptides = (
        convertible[
            "dbaasp_id"
        ]
        .nunique()
    )

    total_peptides = (
        ug_ml[
            "dbaasp_id"
        ]
        .nunique()
    )

    print(
        f"\nConvertible unique peptides: "
        f"{convertible_peptides}"
    )

    print(
        f"Non-convertible unique peptides: "
        f"{total_peptides - convertible_peptides}"
    )

    print(
        f"Peptide-level conversion coverage: "
        f"{convertible_peptides / total_peptides * 100:.2f}%"
    )

    # --------------------------------------------------
    # Coverage by MIC value type
    # --------------------------------------------------

    print(
        "\nConvertible rows by MIC value type:"
    )

    print(
        convertible[
            "value_type"
        ]
        .value_counts(
            dropna=False
        )
        .to_string()
    )

    print(
        "\nNon-convertible rows by MIC value type:"
    )

    print(
        non_convertible[
            "value_type"
        ]
        .value_counts(
            dropna=False
        )
        .to_string()
    )

    # --------------------------------------------------
    # Simple regression subset
    #
    # Exact + mean_with_uncertainty only
    # --------------------------------------------------

    regression_convertible = (
        convertible[
            convertible[
                "value_type"
            ].isin(
                [
                    "exact",
                    "mean_with_uncertainty",
                ]
            )
        ]
    )

    print(
        "\nConvertible simple-regression rows "
        "(exact + mean_with_uncertainty):"
    )

    print(
        f"  MIC rows: "
        f"{len(regression_convertible)}"
    )

    print(
        f"  Unique peptides: "
        f"{regression_convertible['dbaasp_id'].nunique()}"
    )

    print(
        f"  Unique species: "
        f"{regression_convertible['ncbi_species'].nunique()}"
    )

    print(
        "\n  Gram distribution:"
    )

    print(
        regression_convertible[
            "gram_stain"
        ]
        .value_counts()
        .to_string()
    )


if __name__ == "__main__":
    main()