#!/usr/bin/env python3

"""Independently audit cross-partition sequence identity."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path("artifacts/homology_split/v1")
PAIRWISE = ROOT / "pairwise_identity"
PARTITION = ROOT / "partition_identity60"
OUTPUT = PARTITION / "validation"

OBSERVATIONS = Path(
    "data/processed/mic_gram_canonical_homology_v1_population.csv"
)

MODEL = Path(
    "data/processed/mic_gram_canonical_homology_v1_split60.csv"
)

THRESHOLD = 60
SPLITS = ("train", "val", "test")


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():

    require(not OUTPUT.exists(), "Validation already exists")

    merge_path = PAIRWISE / "pairwise_merge_summary.json"
    split_path = PARTITION / "split_summary.json"

    qc = json.loads(merge_path.read_text())
    split_qc = json.loads(split_path.read_text())

    require(qc["status"] == "PASS", "Pairwise QC missing")
    require(split_qc["status"] == "PASS", "Split QC missing")

    require(
        split_qc["identity_threshold_pct"] == THRESHOLD,
        "Identity threshold mismatch",
    )

    for path, digest in split_qc["source_sha256"].items():
        require(
            sha256(Path(path)) == digest,
            f"Source checksum mismatch: {path}",
        )

    for path, digest in split_qc["output_sha256"].items():
        require(
            sha256(Path(path)) == digest,
            f"Split checksum mismatch: {path}",
        )

    require(
        sha256(MODEL) == split_qc["model_output_sha256"],
        "Model dataset checksum mismatch",
    )

    seq_path = PAIRWISE / "sequence_table.csv"
    chunk_path = PAIRWISE / "chunks/chunk_manifest.csv"

    require(
        sha256(seq_path) == qc["sequence_table_sha256"],
        "Sequence table checksum mismatch",
    )

    require(
        sha256(chunk_path) == qc["chunk_manifest_sha256"],
        "Chunk manifest checksum mismatch",
    )

    seq = pd.read_csv(seq_path)
    chunks = pd.read_csv(chunk_path)

    manifest = pd.read_csv(
        PARTITION / "peptide_split_manifest.csv"
    )

    require(len(seq) == len(manifest) == 8982, "Population mismatch")

    require(
        seq["peptide_id"].is_unique
        and manifest["peptide_id"].is_unique,
        "Duplicate peptide IDs",
    )

    require(
        set(manifest["split"]) == set(SPLITS),
        "Invalid split labels",
    )

    mapping = seq.merge(
        manifest[["peptide_id", "sequence", "split"]],
        on=["peptide_id", "sequence"],
        validate="one_to_one",
    ).sort_values("seq_idx")

    n = len(mapping)

    require(n == 8982, "Mapping population mismatch")

    require(
        np.array_equal(mapping["seq_idx"], np.arange(n)),
        "Sequence index mismatch",
    )

    codes = mapping["split"].map(
        dict(zip(SPLITS, range(3)))
    ).to_numpy(dtype=np.int8)

    row_starts = (
        np.arange(n, dtype=np.int64)
        * (2 * n - np.arange(n) - 1)
        // 2
    )

    pairs = [(0, 1), (0, 2), (1, 2)]

    stats = {
        (a, b): {
            "pairs": 0,
            "violations": 0,
            "max_identity": 0.0,
        }
        for a, b in pairs
    }

    expected_files = set(qc["chunk_sha256"])

    actual_files = {
        p.name for p in
        (PAIRWISE / "results").glob("chunk_*.npy")
    }

    require(
        expected_files == actual_files,
        "Chunk population mismatch",
    )

    total_pairs = 0

    for row in chunks.itertuples(index=False):

        path = (
            PAIRWISE / "results"
            / f"chunk_{int(row.chunk_id):05d}.npy"
        )

        require(
            sha256(path) == qc["chunk_sha256"][path.name],
            f"Chunk checksum mismatch: {path}",
        )

        data = np.load(path, allow_pickle=False)

        require(
            data.shape == (int(row.pair_count), 3)
            and data.dtype == np.uint16,
            f"Invalid chunk: {path}",
        )

        require(
            int(row.start_pair_id) == total_pairs,
            "Non-contiguous pair ranges",
        )

        pair_ids = np.arange(
            int(row.start_pair_id),
            int(row.end_pair_id) + 1,
            dtype=np.int64,
        )

        require(
            len(pair_ids) == len(data),
            "Pair count mismatch",
        )

        i = np.searchsorted(
            row_starts, pair_ids, side="right"
        ) - 1

        j = i + 1 + pair_ids - row_starts[i]

        length = data[:, 0].astype(np.int32)
        identical = data[:, 1].astype(np.int32)

        require((length > 0).all(), "Invalid alignment length")

        violates = 100 * identical >= THRESHOLD * length

        identity = identical / length

        for a, b in pairs:

            mask = (
                ((codes[i] == a) & (codes[j] == b))
                | ((codes[i] == b) & (codes[j] == a))
            )

            result = stats[(a, b)]

            result["pairs"] += int(mask.sum())

            result["violations"] += int(
                (mask & violates).sum()
            )

            if mask.any():

                result["max_identity"] = max(
                    result["max_identity"],
                    float(identity[mask].max()),
                )

        total_pairs += len(data)

        if (int(row.chunk_id) + 1) % 20 == 0:
            print(
                f"Audited {int(row.chunk_id)+1}"
                f"/{len(chunks)} chunks",
                flush=True,
            )

    require(
        total_pairs == qc["pair_count"] == n * (n - 1) // 2,
        "Total pair count mismatch",
    )

    split_counts = np.bincount(codes, minlength=3)

    rows = []

    for a, b in pairs:

        result = stats[(a, b)]

        expected = int(split_counts[a] * split_counts[b])

        require(
            result["pairs"] == expected,
            "Cross-partition pair count mismatch",
        )

        rows.append({
            "partition_a": SPLITS[a],
            "partition_b": SPLITS[b],
            "cross_partition_pairs": result["pairs"],
            "identity_violations": result["violations"],
            "max_global_identity_pct":
                100 * result["max_identity"],
        })

    leakage = pd.DataFrame(rows)

    require(
        leakage["identity_violations"].sum() == 0,
        "HOMOLOGY LEAKAGE DETECTED",
    )

    # Independently validate model observation mapping.

    obs = pd.read_csv(OBSERVATIONS)
    model = pd.read_csv(MODEL)

    expected_model = obs.merge(
        manifest[[
            "peptide_id",
            "homology_cluster_id",
            "split",
        ]],
        left_on="dbaasp_id",
        right_on="peptide_id",
        validate="many_to_one",
    ).drop(columns=["peptide_id"])

    pd.testing.assert_frame_equal(
        model.reset_index(drop=True),
        expected_model.reset_index(drop=True),
    )

    require(len(model) == len(obs) == 34746, "Observation loss")

    require(
        model.groupby("dbaasp_id")["split"]
        .nunique().eq(1).all(),
        "Peptide leakage",
    )

    require(
        model.groupby("homology_cluster_id")["split"]
        .nunique().eq(1).all(),
        "Cluster leakage",
    )

    train_species = set(
        model.loc[model["split"] == "train", "ncbi_species"]
    )

    all_species = set(model["ncbi_species"])

    require(
        train_species == all_species and len(all_species) == 301,
        "Training species coverage failure",
    )

    OUTPUT.mkdir(parents=True, exist_ok=False)

    leakage_path = OUTPUT / "cross_partition_identity_audit.csv"

    leakage.to_csv(leakage_path, index=False)

    summary = {
        "status": "PASS",
        "identity_threshold_pct": THRESHOLD,
        "identity_threshold_operator": ">=",
        "peptides": n,
        "mic_observations": len(model),
        "total_pairs_audited": total_pairs,
        "cross_partition_pairs": int(
            leakage["cross_partition_pairs"].sum()
        ),
        "identity_violations": 0,
        "max_cross_partition_identity_pct": float(
            leakage["max_global_identity_pct"].max()
        ),
        "training_species_count": len(train_species),
        "total_species_count": len(all_species),
        "excluded_peptides": 0,
        "excluded_observations": 0,
        "dft_final_qc": "PENDING",
        "split_summary_sha256": sha256(split_path),
        "pairwise_merge_summary_sha256": sha256(merge_path),
        "model_dataset_sha256": sha256(MODEL),
        "leakage_audit_sha256": sha256(leakage_path),
    }

    (OUTPUT / "validation_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print("\n===== CROSS-PARTITION IDENTITY =====")
    print(leakage.to_string(index=False))

    print("\n===== SPECIES COVERAGE =====")
    print(f"Training: {len(train_species)}/{len(all_species)}")

    print("\nHOMOLOGY_SPLIT_VALIDATION: PASS")


if __name__ == "__main__":
    main()
