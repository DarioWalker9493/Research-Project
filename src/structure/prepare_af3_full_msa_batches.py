#!/usr/bin/env python3

import argparse
import json
import re
import shutil
from pathlib import Path

import pandas as pd


CANONICAL_AA_PATTERN = re.compile(
    r"^[ACDEFGHIKLMNPQRSTVWY]+$"
)


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Prepare batched AlphaFold 3 full-MSA JSON "
            "inputs from the AF3 structure manifest."
        )
    )

    parser.add_argument(
        "--manifest",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--output-root",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--batch-manifest",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--batch-size",
        type=int,
        default=10,
    )

    parser.add_argument(
        "--overwrite",
        action="store_true",
    )

    return parser.parse_args()


def safe_name(value: str) -> str:
    value = re.sub(
        r"[^A-Za-z0-9_.-]+",
        "_",
        str(value),
    )

    return value.strip("_")


def main():
    args = parse_args()

    if args.batch_size < 1:
        raise ValueError(
            "--batch-size must be at least 1."
        )

    df = pd.read_csv(
        args.manifest,
        low_memory=False,
    )

    required = {
        "dbaasp_id",
        "sequence",
        "sequence_length",
        "af3_group",
        "af3_mode",
        "chemistry_exact",
        "has_disulfide",
        "disulfide_bond_count",
    }

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            f"Manifest is missing columns: "
            f"{sorted(missing)}"
        )

    full_msa = (
        df.loc[
            df["af3_mode"] == "full_msa"
        ]
        .copy()
        .reset_index(drop=True)
    )

    if full_msa.empty:
        raise RuntimeError(
            "No full_msa rows found."
        )

    if len(full_msa) != 1482:
        raise RuntimeError(
            f"Expected 1482 full_msa rows, "
            f"found {len(full_msa)}."
        )

    unexpected_groups = (
        full_msa.loc[
            full_msa["af3_group"]
            != "disulfide"
        ]
    )

    if not unexpected_groups.empty:
        raise RuntimeError(
            "Found full_msa rows outside "
            "the disulfide group."
        )

    if (
        full_msa["sequence"]
        .duplicated()
        .any()
    ):
        raise RuntimeError(
            "Duplicate sequences found in "
            "full_msa subset."
        )

    invalid = full_msa.loc[
        ~full_msa["sequence"]
        .astype(str)
        .str.match(CANONICAL_AA_PATTERN)
    ]

    if not invalid.empty:
        print(
            invalid[
                [
                    "dbaasp_id",
                    "sequence",
                ]
            ].to_string(index=False)
        )

        raise RuntimeError(
            f"Found {len(invalid)} sequences with "
            "non-canonical residue symbols."
        )

    if args.output_root.exists():
        has_content = any(
            args.output_root.iterdir()
        )

        if has_content and not args.overwrite:
            raise RuntimeError(
                f"Output directory is not empty: "
                f"{args.output_root}\n"
                "Use --overwrite to recreate it."
            )

        if args.overwrite:
            shutil.rmtree(
                args.output_root
            )

    args.output_root.mkdir(
        parents=True,
        exist_ok=True,
    )

    args.batch_manifest.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    id_counts = (
        full_msa["dbaasp_id"]
        .astype(str)
        .value_counts()
    )

    records = []

    for index, row in full_msa.iterrows():
        dbaasp_id = safe_name(
            row["dbaasp_id"]
        )

        if id_counts[str(row["dbaasp_id"])] == 1:
            af3_name = dbaasp_id
        else:
            af3_name = (
                f"{dbaasp_id}_seq_{index:05d}"
            )

        batch_number = (
            index // args.batch_size
        )

        batch_name = (
            f"batch_{batch_number:04d}"
        )

        batch_dir = (
            args.output_root
            / batch_name
        )

        batch_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        json_path = (
            batch_dir
            / f"{af3_name}.json"
        )

        # Full-MSA mode:
        #
        # Do NOT provide empty unpairedMsa,
        # pairedMsa, or templates fields.
        #
        # Their absence tells AlphaFold 3 to run
        # the normal data pipeline and generate
        # MSA/template features.
        payload = {
            "name": af3_name,
            "sequences": [
                {
                    "protein": {
                        "id": ["A"],
                        "sequence": str(
                            row["sequence"]
                        ),
                    }
                }
            ],
            "modelSeeds": [1],
            "dialect": "alphafold3",
            "version": 1,
        }

        with json_path.open(
            "w",
            encoding="utf-8",
        ) as handle:
            json.dump(
                payload,
                handle,
                indent=2,
            )

            handle.write("\n")

        records.append(
            {
                "batch_number": batch_number,
                "batch_name": batch_name,
                "af3_name": af3_name,
                "dbaasp_id": row["dbaasp_id"],
                "sequence": row["sequence"],
                "sequence_length": row[
                    "sequence_length"
                ],
                "af3_group": row[
                    "af3_group"
                ],
                "af3_mode": row[
                    "af3_mode"
                ],
                "chemistry_exact": row[
                    "chemistry_exact"
                ],
                "has_disulfide": row[
                    "has_disulfide"
                ],
                "disulfide_bond_count": row[
                    "disulfide_bond_count"
                ],
                "json_path": str(
                    json_path
                ),
            }
        )

    batch_df = pd.DataFrame(
        records
    )

    batch_df.to_csv(
        args.batch_manifest,
        index=False,
    )

    n_batches = (
        batch_df["batch_number"]
        .nunique()
    )

    exact = int(
        batch_df["chemistry_exact"]
        .astype(bool)
        .sum()
    )

    approximate = (
        len(batch_df) - exact
    )

    print(
        f"Full-MSA sequences: {len(batch_df)}"
    )
    print(
        f"Batches:            {n_batches}"
    )
    print(
        f"Batch size:         {args.batch_size}"
    )
    print(
        f"Chemistry exact:    {exact}"
    )
    print(
        f"Chemistry approx.:  {approximate}"
    )
    print()
    print(
        f"Input root:         "
        f"{args.output_root}"
    )
    print(
        f"Batch manifest:     "
        f"{args.batch_manifest}"
    )


if __name__ == "__main__":
    main()
