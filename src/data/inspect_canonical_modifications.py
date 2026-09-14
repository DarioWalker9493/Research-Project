import json
from pathlib import Path

import pandas as pd


INPUT_FILE = Path(
    "data/processed/mic_gram_species_pairs.csv"
)

PEPTIDE_DIR = Path(
    "data/raw/dbaasp/peptides"
)

STANDARD_AA = set(
    "ACDEFGHIKLMNPQRSTVWY"
)


def is_canonical_sequence(sequence):
    """
    True if the sequence consists only of the
    20 standard uppercase amino-acid letters.
    """

    if not isinstance(sequence, str):
        return False

    sequence = sequence.strip()

    if not sequence:
        return False

    return set(sequence).issubset(
        STANDARD_AA
    )


def main():

    # --------------------------------------------------
    # Load processed dataset
    # --------------------------------------------------

    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    df["canonical_sequence"] = (
        df["sequence"]
        .apply(
            is_canonical_sequence
        )
    )

    canonical_rows = df[
        df["canonical_sequence"]
    ].copy()

    canonical_ids = set(
        canonical_rows[
            "dbaasp_id"
        ]
        .astype(str)
    )

    print(
        f"Canonical peptide-species rows: "
        f"{len(canonical_rows)}"
    )

    print(
        f"Canonical unique peptides: "
        f"{len(canonical_ids)}"
    )

    # --------------------------------------------------
    # Inspect raw DBAASP structural annotations
    # --------------------------------------------------

    records = []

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

        if dbaasp_id not in canonical_ids:
            continue

        has_n_terminal_mod = (
            peptide.get("nTerminus")
            is not None
        )

        has_c_terminal_mod = (
            peptide.get("cTerminus")
            is not None
        )

        has_unusual_aa = bool(
            peptide.get(
                "unusualAminoAcids"
            )
        )

        has_intrachain_bond = bool(
            peptide.get(
                "intrachainBonds"
            )
        )

        has_interchain_bond = bool(
            peptide.get(
                "interchainBonds"
            )
        )

        has_coordination_bond = bool(
            peptide.get(
                "coordinationBonds"
            )
        )

        plain_linear = not any(
            [
                has_n_terminal_mod,
                has_c_terminal_mod,
                has_unusual_aa,
                has_intrachain_bond,
                has_interchain_bond,
                has_coordination_bond,
            ]
        )

        records.append(
            {
                "dbaasp_id": dbaasp_id,
                "has_n_terminal_mod": (
                    has_n_terminal_mod
                ),
                "has_c_terminal_mod": (
                    has_c_terminal_mod
                ),
                "has_unusual_aa": (
                    has_unusual_aa
                ),
                "has_intrachain_bond": (
                    has_intrachain_bond
                ),
                "has_interchain_bond": (
                    has_interchain_bond
                ),
                "has_coordination_bond": (
                    has_coordination_bond
                ),
                "plain_linear": (
                    plain_linear
                ),
            }
        )

    annotations = pd.DataFrame(
        records
    )

    print(
        f"\nRaw records found: "
        f"{len(annotations)}"
    )

    # --------------------------------------------------
    # Peptide-level results
    # --------------------------------------------------

    print(
        "\nCanonical peptides with annotations:"
    )

    columns = [
        "has_n_terminal_mod",
        "has_c_terminal_mod",
        "has_unusual_aa",
        "has_intrachain_bond",
        "has_interchain_bond",
        "has_coordination_bond",
    ]

    for column in columns:

        count = int(
            annotations[column].sum()
        )

        print(
            f"  {column}: "
            f"{count} "
            f"({count / len(annotations) * 100:.2f}%)"
        )

    plain_count = int(
        annotations[
            "plain_linear"
        ].sum()
    )

    print(
        f"\nPlain linear canonical peptides: "
        f"{plain_count}"
    )

    print(
        f"Fraction plain linear: "
        f"{plain_count / len(annotations) * 100:.2f}%"
    )

    # --------------------------------------------------
    # Map structural status back to model rows
    # --------------------------------------------------

    status = dict(
        zip(
            annotations[
                "dbaasp_id"
            ],
            annotations[
                "plain_linear"
            ],
        )
    )

    canonical_rows[
        "plain_linear"
    ] = (
        canonical_rows[
            "dbaasp_id"
        ]
        .astype(str)
        .map(status)
        .fillna(False)
    )

    plain_rows = canonical_rows[
        canonical_rows[
            "plain_linear"
        ]
    ]

    print(
        f"\nPlain linear canonical "
        f"peptide-species rows: "
        f"{len(plain_rows)}"
    )

    print(
        f"Fraction of full model dataset: "
        f"{len(plain_rows) / len(df) * 100:.2f}%"
    )

    print(
        "\nGram distribution "
        "of plain linear canonical rows:"
    )

    print(
        plain_rows[
            "gram_stain"
        ]
        .value_counts()
        .to_string()
    )


if __name__ == "__main__":
    main()