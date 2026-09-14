import json
from collections import Counter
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


def is_canonical(sequence):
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
    Safely retrieve a DBAASP annotation name.
    """

    if obj is None:
        return None

    if isinstance(obj, dict):
        return obj.get("name")

    return str(obj)


def main():

    # --------------------------------------------------
    # Load processed dataset
    # --------------------------------------------------

    df = pd.read_csv(
        INPUT_FILE,
        low_memory=False,
    )

    canonical = df[
        df["sequence"].apply(
            is_canonical
        )
    ].copy()

    canonical_ids = set(
        canonical["dbaasp_id"]
        .astype(str)
    )

    print(
        f"Canonical unique peptides: "
        f"{len(canonical_ids)}"
    )

    # --------------------------------------------------
    # Counters
    # --------------------------------------------------

    n_terminal = Counter()
    c_terminal = Counter()

    intrachain_types = Counter()
    intrachain_cycle_types = Counter()

    peptide_annotations = []

    # --------------------------------------------------
    # Inspect raw DBAASP records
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

        if dbaasp_id not in canonical_ids:
            continue

        # ----------------------------------------------
        # Terminal modifications
        # ----------------------------------------------

        n_term = get_name(
            peptide.get("nTerminus")
        )

        c_term = get_name(
            peptide.get("cTerminus")
        )

        if n_term:
            n_terminal[n_term] += 1

        if c_term:
            c_terminal[c_term] += 1

        # ----------------------------------------------
        # Intrachain bonds
        # ----------------------------------------------

        bonds = (
            peptide.get(
                "intrachainBonds"
            )
            or []
        )

        bond_types_this_peptide = []
        cycle_types_this_peptide = []

        for bond in bonds:

            bond_type = get_name(
                bond.get("type")
            )

            cycle_type = get_name(
                bond.get("cycleType")
            )

            if bond_type:
                intrachain_types[
                    bond_type
                ] += 1

                bond_types_this_peptide.append(
                    bond_type
                )

            if cycle_type:
                intrachain_cycle_types[
                    cycle_type
                ] += 1

                cycle_types_this_peptide.append(
                    cycle_type
                )

        peptide_annotations.append(
            {
                "dbaasp_id": dbaasp_id,
                "n_terminus": n_term,
                "c_terminus": c_term,
                "intrachain_bond_count": (
                    len(bonds)
                ),
                "has_n_terminal_mod": (
                    n_term is not None
                ),
                "has_c_terminal_mod": (
                    c_term is not None
                ),
                "has_intrachain_bond": (
                    len(bonds) > 0
                ),
                "bond_types": "|".join(
                    sorted(
                        set(
                            bond_types_this_peptide
                        )
                    )
                ),
                "cycle_types": "|".join(
                    sorted(
                        set(
                            cycle_types_this_peptide
                        )
                    )
                ),
            }
        )

    annotations = pd.DataFrame(
        peptide_annotations
    )

    # --------------------------------------------------
    # N-terminal modifications
    # --------------------------------------------------

    print(
        "\nN-terminal modification types:"
    )

    if not n_terminal:
        print("None")

    else:
        for name, count in (
            n_terminal.most_common(20)
        ):
            print(
                f"  {name}: {count}"
            )

    # --------------------------------------------------
    # C-terminal modifications
    # --------------------------------------------------

    print(
        "\nC-terminal modification types:"
    )

    if not c_terminal:
        print("None")

    else:
        for name, count in (
            c_terminal.most_common(20)
        ):
            print(
                f"  {name}: {count}"
            )

    # --------------------------------------------------
    # Intrachain bond types
    # --------------------------------------------------

    print(
        "\nIntrachain bond types:"
    )

    if not intrachain_types:
        print("None")

    else:
        for name, count in (
            intrachain_types.most_common(20)
        ):
            print(
                f"  {name}: {count}"
            )

    print(
        "\nIntrachain cycle types:"
    )

    if not intrachain_cycle_types:
        print("None")

    else:
        for name, count in (
            intrachain_cycle_types
            .most_common(20)
        ):
            print(
                f"  {name}: {count}"
            )

    # --------------------------------------------------
    # Modification combinations
    # --------------------------------------------------

    annotations[
        "modification_pattern"
    ] = (
        annotations[
            [
                "has_n_terminal_mod",
                "has_c_terminal_mod",
                "has_intrachain_bond",
            ]
        ]
        .astype(int)
        .astype(str)
        .agg(
            "-".join,
            axis=1,
        )
    )

    print(
        "\nModification combinations "
        "(N-term / C-term / intrachain):"
    )

    print(
        annotations[
            "modification_pattern"
        ]
        .value_counts()
        .to_string()
    )

    # --------------------------------------------------
    # Map annotations back to model rows
    # --------------------------------------------------

    canonical = canonical.merge(
        annotations,
        on="dbaasp_id",
        how="left",
        validate="many_to_one",
    )

    print(
        "\nCanonical model rows by "
        "C-terminal modification:"
    )

    print(
        canonical[
            "c_terminus"
        ]
        .fillna(
            "None"
        )
        .value_counts()
        .head(20)
        .to_string()
    )

    print(
        "\nCanonical model rows with "
        "intrachain bonds:"
    )

    print(
        canonical[
            "has_intrachain_bond"
        ]
        .value_counts(
            dropna=False
        )
        .to_string()
    )


if __name__ == "__main__":
    main()