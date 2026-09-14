import json
from pathlib import Path

import pandas as pd


INPUT_FILE = Path(
    "data/processed/mic_gram_species_pairs.csv"
)

PEPTIDE_DIR = Path(
    "data/raw/dbaasp/peptides"
)

OUTPUT_FILE = Path(
    "data/processed/mic_gram_canonical_features.csv"
)


STANDARD_AA = set(
    "ACDEFGHIKLMNPQRSTVWY"
)


def is_canonical(sequence):
    """
    Return True if sequence contains only the
    20 canonical uppercase amino acids.
    """

    if not isinstance(sequence, str):
        return False

    sequence = sequence.strip()

    if not sequence:
        return False

    return set(sequence).issubset(
        STANDARD_AA
    )


def get_name(obj):
    """
    Safely extract the DBAASP annotation name.
    """

    if obj is None:
        return None

    if isinstance(obj, dict):
        return obj.get("name")

    return str(obj)


def extract_modification_features(peptide):
    """
    Extract simple, interpretable modification features.

    These features complement the amino-acid sequence
    representation because a protein language model does
    not directly encode terminal modifications,
    disulfide bonds, or other chemical cyclizations.
    """

    # --------------------------------------------------
    # Terminal modifications
    # --------------------------------------------------

    n_terminus = get_name(
        peptide.get("nTerminus")
    )

    c_terminus = get_name(
        peptide.get("cTerminus")
    )

    n_terminal_modified = (
        n_terminus is not None
    )

    c_terminal_modified = (
        c_terminus is not None
    )

    c_terminal_amidated = (
        c_terminus == "AMD"
    )

    c_terminal_other = (
        c_terminal_modified
        and not c_terminal_amidated
    )

    # --------------------------------------------------
    # Intrachain bonds
    # --------------------------------------------------

    intrachain_bonds = (
        peptide.get("intrachainBonds")
        or []
    )

    disulfide_bond_count = 0
    other_intrachain_bond_count = 0

    cycle_types = []

    for bond in intrachain_bonds:

        bond_type = get_name(
            bond.get("type")
        )

        cycle_type = get_name(
            bond.get("cycleType")
        )

        if bond_type == "DSB":
            disulfide_bond_count += 1
        else:
            other_intrachain_bond_count += 1

        if cycle_type:
            cycle_types.append(
                cycle_type
            )

    intrachain_bond_count = (
        len(intrachain_bonds)
    )

    has_disulfide = (
        disulfide_bond_count > 0
    )

    has_other_intrachain_bond = (
        other_intrachain_bond_count > 0
    )

    # --------------------------------------------------
    # Coordination bonds
    # --------------------------------------------------

    coordination_bonds = (
        peptide.get("coordinationBonds")
        or []
    )

    coordination_bond_count = (
        len(coordination_bonds)
    )

    # --------------------------------------------------
    # Overall simple modification flag
    # --------------------------------------------------

    plain_linear = not any(
        [
            n_terminal_modified,
            c_terminal_modified,
            intrachain_bond_count > 0,
            coordination_bond_count > 0,
        ]
    )

    return {
        "n_terminus_name": n_terminus,
        "c_terminus_name": c_terminus,

        "n_terminal_modified": (
            n_terminal_modified
        ),

        "c_terminal_modified": (
            c_terminal_modified
        ),

        "c_terminal_amidated": (
            c_terminal_amidated
        ),

        "c_terminal_other": (
            c_terminal_other
        ),

        "intrachain_bond_count": (
            intrachain_bond_count
        ),

        "disulfide_bond_count": (
            disulfide_bond_count
        ),

        "other_intrachain_bond_count": (
            other_intrachain_bond_count
        ),

        "has_disulfide": (
            has_disulfide
        ),

        "has_other_intrachain_bond": (
            has_other_intrachain_bond
        ),

        "coordination_bond_count": (
            coordination_bond_count
        ),

        "cycle_types": "|".join(
            sorted(
                set(
                    cycle_types
                )
            )
        ),

        "plain_linear": (
            plain_linear
        ),
    }


def main():

    # --------------------------------------------------
    # Load peptide-species dataset
    # --------------------------------------------------

    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    print(
        f"Full peptide-species dataset: "
        f"{len(df)}"
    )

    # --------------------------------------------------
    # Keep canonical sequences
    # --------------------------------------------------

    canonical = df[
        df["sequence"].apply(
            is_canonical
        )
    ].copy()

    print(
        f"Canonical peptide-species rows: "
        f"{len(canonical)}"
    )

    print(
        f"Canonical unique peptides: "
        f"{canonical['dbaasp_id'].nunique()}"
    )

    canonical_ids = set(
        canonical[
            "dbaasp_id"
        ]
        .astype(str)
    )

    # --------------------------------------------------
    # Extract raw DBAASP modification annotations
    # --------------------------------------------------

    feature_rows = []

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

        features = (
            extract_modification_features(
                peptide
            )
        )

        features[
            "dbaasp_id"
        ] = dbaasp_id

        feature_rows.append(
            features
        )

    features = pd.DataFrame(
        feature_rows
    )

    print(
        f"Raw peptide records with features: "
        f"{len(features)}"
    )

    # --------------------------------------------------
    # Merge onto model rows
    # --------------------------------------------------

    canonical[
        "dbaasp_id"
    ] = canonical[
        "dbaasp_id"
    ].astype(str)

    canonical = canonical.merge(
        features,
        on="dbaasp_id",
        how="left",
        validate="many_to_one",
    )

    # --------------------------------------------------
    # Check missing annotations
    # --------------------------------------------------

    missing_features = (
        canonical[
            "plain_linear"
        ]
        .isna()
        .sum()
    )

    print(
        f"Rows missing modification features: "
        f"{missing_features}"
    )

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    OUTPUT_FILE.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    canonical.to_csv(
        OUTPUT_FILE,
        index=False,
    )

    # --------------------------------------------------
    # Summary
    # --------------------------------------------------

    print(
        f"\nFinal canonical feature rows: "
        f"{len(canonical)}"
    )

    print(
        f"Unique peptides: "
        f"{canonical['dbaasp_id'].nunique()}"
    )

    print(
        f"Unique sequences: "
        f"{canonical['sequence'].nunique()}"
    )

    print(
        f"Unique species: "
        f"{canonical['ncbi_species'].nunique()}"
    )

    print(
        "\nGram distribution:"
    )

    print(
        canonical[
            "gram_stain"
        ]
        .value_counts()
        .to_string()
    )

    print(
        "\nC-terminal amidation:"
    )

    print(
        canonical[
            "c_terminal_amidated"
        ]
        .value_counts()
        .to_string()
    )

    print(
        "\nRows with disulfide bonds:"
    )

    print(
        canonical[
            "has_disulfide"
        ]
        .value_counts()
        .to_string()
    )

    print(
        "\nDisulfide bond count:"
    )

    print(
        canonical[
            "disulfide_bond_count"
        ]
        .value_counts()
        .sort_index()
        .head(15)
        .to_string()
    )

    print(
        "\nPlain linear rows:"
    )

    print(
        canonical[
            "plain_linear"
        ]
        .value_counts()
        .to_string()
    )

    print(
        f"\nSaved to:"
        f"\n  {OUTPUT_FILE}"
    )


if __name__ == "__main__":
    main()