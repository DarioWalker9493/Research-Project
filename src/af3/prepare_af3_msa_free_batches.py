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
            "Prepare batched AlphaFold 3 MSA-free JSON "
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
        default=100,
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

    df = pd.read_csv(args.manifest)

    required = {
        "dbaasp_id",
        "sequence",
        "sequence_length",
        "af3_group",
        "af3_mode",
        "chemistry_exact",
    }

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            f"Manifest is missing columns: "
            f"{sorted(missing)}"
        )

    msa_free = (
        df.loc[df["af3_mode"] == "msa_free"]
        .copy()
        .reset_index(drop=True)
    )

    if msa_free.empty:
        raise RuntimeError(
            "No msa_free rows found."
        )

    if (
        msa_free["sequence"]
        .duplicated()
        .any()
    ):
        raise RuntimeError(
            "Duplicate sequences found in msa_free subset."
        )

    invalid = msa_free.loc[
        ~msa_free["sequence"]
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
        msa_free["dbaasp_id"]
        .astype(str)
        .value_counts()
    )

    records = []

    for index, row in msa_free.iterrows():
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

        payload = {
            "name": af3_name,
            "sequences": [
                {
                    "protein": {
                        "id": ["A"],
                        "sequence": str(
                            row["sequence"]
                        ),
                        "unpairedMsa": "",
                        "pairedMsa": "",
                        "templates": [],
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
                "chemistry_exact": row[
                    "chemistry_exact"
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
        f"MSA-free sequences: {len(batch_df)}"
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
