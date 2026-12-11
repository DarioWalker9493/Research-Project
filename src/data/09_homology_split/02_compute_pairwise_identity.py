import argparse
import json
import math
import hashlib
import numpy as np
from pathlib import Path

import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.Align import substitution_matrices


MASTER_INPUT = Path(
    "artifacts/homology_split/v1/master_population.csv"
)

OUTPUT_DIR = Path(
    "artifacts/homology_split/v1/pairwise_identity"
)

CHUNK_DIR = OUTPUT_DIR / "chunks"
RESULT_DIR = OUTPUT_DIR / "results"

SEQUENCE_TABLE = OUTPUT_DIR / "sequence_table.csv"
PAIR_INDEX = OUTPUT_DIR / "pair_index.csv"
PREP_SUMMARY = OUTPUT_DIR / "pairwise_prepare_summary.json"
MERGE_SUMMARY = OUTPUT_DIR / "pairwise_merge_summary.json"
MERGED_OUTPUT = OUTPUT_DIR / "pairwise_identity_all.csv"

DEFAULT_CHUNK_SIZE = 200000


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def load_unique_sequences():
    df = pd.read_csv(MASTER_INPUT)

    require(
        {"peptide_id", "sequence"}.issubset(df.columns),
        "master_population.csv missing required columns",
    )

    seq_df = (
        df[["peptide_id", "sequence"]]
        .drop_duplicates()
        .sort_values("peptide_id")
        .reset_index(drop=True)
    )

    require(
        len(seq_df) == seq_df["sequence"].nunique(),
        "Expected one unique sequence per peptide",
    )

    seq_df["seq_idx"] = range(len(seq_df))
    return seq_df[["seq_idx", "peptide_id", "sequence"]]


def build_pair_index(n_sequences, chunk_size):
    rows = []
    pair_id = 0

    for i in range(n_sequences):
        n_pairs_i = n_sequences - i - 1
        if n_pairs_i <= 0:
            continue

        start_pair_id = pair_id
        end_pair_id = pair_id + n_pairs_i - 1

        start_chunk = start_pair_id // chunk_size
        end_chunk = end_pair_id // chunk_size

        rows.append(
            {
                "seq_idx": i,
                "start_pair_id": start_pair_id,
                "end_pair_id": end_pair_id,
                "pair_count": n_pairs_i,
                "start_chunk": start_chunk,
                "end_chunk": end_chunk,
            }
        )

        pair_id += n_pairs_i

    return pd.DataFrame(rows), pair_id


def pair_id_to_ij(pair_id, n):
    remaining = pair_id
    for i in range(n - 1):
        count_i = n - i - 1
        if remaining < count_i:
            j = i + 1 + remaining
            return i, j
        remaining -= count_i
    raise ValueError(f"Invalid pair_id {pair_id}")


def make_aligner():
    aligner = PairwiseAligner()
    aligner.mode = "global"

    aligner.substitution_matrix = (
        substitution_matrices.load("BLOSUM62")
    )

    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    return aligner


def compute_pair_metrics(seq_a, seq_b, aligner):
    aln = aligner.align(seq_a, seq_b)[0]

    a_aln = aln[0]
    b_aln = aln[1]

    alignment_length = len(a_aln)
    identical = 0
    aligned_non_gap = 0
    gap_columns = 0

    for aa, bb in zip(a_aln, b_aln):
        if aa == "-" or bb == "-":
            gap_columns += 1
        else:
            aligned_non_gap += 1
            if aa == bb:
                identical += 1

    len_a = len(seq_a)
    len_b = len(seq_b)
    shorter = min(len_a, len_b)
    longer = max(len_a, len_b)

    global_identity = identical / alignment_length if alignment_length else 0.0
    shorter_identity = identical / shorter if shorter else 0.0
    longer_identity = identical / longer if longer else 0.0

    coverage_shorter = aligned_non_gap / shorter if shorter else 0.0
    coverage_longer = aligned_non_gap / longer if longer else 0.0

    return {
        "alignment_length": alignment_length,
        "identical_positions": identical,
        "aligned_non_gap_positions": aligned_non_gap,
        "gap_columns": gap_columns,
        "global_identity": global_identity,
        "shorter_identity": shorter_identity,
        "longer_identity": longer_identity,
        "coverage_shorter": coverage_shorter,
        "coverage_longer": coverage_longer,
    }


def prepare(chunk_size):
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    CHUNK_DIR.mkdir(parents=True, exist_ok=True)
    RESULT_DIR.mkdir(parents=True, exist_ok=True)

    seq_df = load_unique_sequences()
    seq_df.to_csv(SEQUENCE_TABLE, index=False)

    pair_index_df, total_pairs = build_pair_index(
        n_sequences=len(seq_df),
        chunk_size=chunk_size,
    )

    pair_index_df.to_csv(PAIR_INDEX, index=False)

    n_chunks = math.ceil(total_pairs / chunk_size)

    chunk_rows = []
    for chunk_id in range(n_chunks):
        start_pair_id = chunk_id * chunk_size
        end_pair_id = min(total_pairs, (chunk_id + 1) * chunk_size) - 1
        chunk_rows.append(
            {
                "chunk_id": chunk_id,
                "start_pair_id": start_pair_id,
                "end_pair_id": end_pair_id,
                "pair_count": end_pair_id - start_pair_id + 1,
            }
        )

    chunk_df = pd.DataFrame(chunk_rows)
    chunk_df.to_csv(CHUNK_DIR / "chunk_manifest.csv", index=False)

    summary = {
        "sequence_count": int(len(seq_df)),
        "pair_count": int(total_pairs),
        "chunk_size": int(chunk_size),
        "chunk_count": int(n_chunks),
    }

    PREP_SUMMARY.write_text(json.dumps(summary, indent=2) + "\n")

    print(json.dumps(summary, indent=2))
    print("PREPARE: PASS")


def worker(chunk_id):

    seq_df = pd.read_csv(SEQUENCE_TABLE)

    chunk_manifest = pd.read_csv(
        CHUNK_DIR / "chunk_manifest.csv"
    )

    row = chunk_manifest.loc[
        chunk_manifest["chunk_id"] == chunk_id
    ]

    require(
        len(row) == 1,
        f"Invalid chunk {chunk_id}",
    )

    row = row.iloc[0]

    start_pair_id = int(row["start_pair_id"])
    pair_count = int(row["pair_count"])

    sequences = seq_df["sequence"].tolist()
    n = len(sequences)

    aligner = make_aligner()

    # Columns:
    # 0: Alignment length
    # 1: Identical positions
    # 2: Aligned non-gap positions

    results = np.empty(
        (pair_count, 3),
        dtype=np.uint16,
    )

    i, j = pair_id_to_ij(start_pair_id, n)

    out_path = RESULT_DIR / f"chunk_{chunk_id:05d}.npy"

    require(
        not out_path.exists(),
        f"Chunk already exists: {out_path}",
    )

    for k in range(pair_count):

        metrics = compute_pair_metrics(
            sequences[i],
            sequences[j],
            aligner,
        )

        results[k] = (
            metrics["alignment_length"],
            metrics["identical_positions"],
            metrics["aligned_non_gap_positions"],
        )

        j += 1

        if j == n:
            i += 1
            j = i + 1

        if (k + 1) % 50000 == 0:
            print(
                f"Chunk {chunk_id}: "
                f"{k + 1}/{pair_count}",
                flush=True,
            )

    temporary = out_path.with_suffix(".tmp")

    with temporary.open("wb") as handle:
        np.save(handle, results, allow_pickle=False)

    temporary.replace(out_path)

    print(
        f"WORKER: PASS chunk={chunk_id} "
        f"pairs={pair_count} output={out_path}"
    )


def merge():

    chunk_manifest = pd.read_csv(
        CHUNK_DIR / "chunk_manifest.csv"
    )

    seq_df = pd.read_csv(SEQUENCE_TABLE)

    lengths = (
        seq_df["sequence"].str.len()
        .to_numpy(dtype=np.int64)
    )

    n = len(lengths)

    row_starts = (
        np.arange(n, dtype=np.int64)
        * (2 * n - np.arange(n) - 1)
        // 2
    )

    expected_files = {
        f"chunk_{int(c):05d}.npy"
        for c in chunk_manifest["chunk_id"]
    }

    actual_files = {
        p.name
        for p in RESULT_DIR.glob("chunk_*.npy")
    }

    require(
        expected_files == actual_files,
        f"Chunk mismatch: "
        f"missing={sorted(expected_files-actual_files)} "
        f"unexpected={sorted(actual_files-expected_files)}",
    )

    total_pairs = 0
    total_bytes = 0
    chunk_sha256 = {}

    for row in chunk_manifest.itertuples(index=False):

        chunk_id = int(row.chunk_id)
        pair_count = int(row.pair_count)

        path = RESULT_DIR / f"chunk_{chunk_id:05d}.npy"

        data = np.load(
            path,
            allow_pickle=False,
        )

        require(
            data.shape == (pair_count, 3),
            f"Invalid shape: {path}",
        )

        require(
            data.dtype == np.uint16,
            f"Invalid dtype: {path}",
        )

        pair_ids = np.arange(
            int(row.start_pair_id),
            int(row.end_pair_id) + 1,
            dtype=np.int64,
        )

        require(
            len(pair_ids) == pair_count,
            f"Pair count mismatch: {path}",
        )

        require(
            int(row.start_pair_id) == total_pairs,
            f"Non-contiguous pair range: {path}",
        )

        i = np.searchsorted(
            row_starts,
            pair_ids,
            side="right",
        ) - 1

        j = i + 1 + pair_ids - row_starts[i]

        alignment_length = data[:, 0]
        identical = data[:, 1]
        paired = data[:, 2]

        require(
            np.all(identical <= paired),
            f"Invalid identity counts: {path}",
        )

        require(
            np.all(
                paired <= np.minimum(
                    lengths[i],
                    lengths[j],
                )
            ),
            f"Invalid paired residue counts: {path}",
        )

        require(
            np.all(
                alignment_length
                == lengths[i] + lengths[j] - paired
            ),
            f"Invalid alignment lengths: {path}",
        )

        total_pairs += pair_count
        total_bytes += path.stat().st_size

        chunk_sha256[path.name] = hashlib.sha256(
            path.read_bytes()
        ).hexdigest()

    expected_pairs = n * (n - 1) // 2

    require(
        total_pairs == expected_pairs,
        "Total pair count mismatch",
    )

    summary = {
        "sequence_count": n,
        "pair_count": total_pairs,
        "chunk_count": len(expected_files),
        "alignment_mode": "global",
        "substitution_matrix": "BLOSUM62",
        "gap_open_score": -10.0,
        "gap_extend_score": -0.5,
        "storage_format": "NumPy uint16",
        "columns": [
            "alignment_length",
            "identical_positions",
            "aligned_non_gap_positions",
        ],
        "total_storage_bytes": total_bytes,
        "sequence_table_sha256": hashlib.sha256(
            SEQUENCE_TABLE.read_bytes()
        ).hexdigest(),
        "chunk_manifest_sha256": hashlib.sha256(
            (CHUNK_DIR / "chunk_manifest.csv").read_bytes()
        ).hexdigest(),
        "chunk_sha256": chunk_sha256,
        "status": "PASS",
    }

    MERGE_SUMMARY.write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print("Verified chunks:", len(expected_files))
    print("Verified pairs:", total_pairs)
    print("Storage bytes:", total_bytes)
    print("MERGE: PASS")


def main():
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command", required=True)

    p_prepare = subparsers.add_parser("prepare")
    p_prepare.add_argument(
        "--chunk-size",
        type=int,
        default=DEFAULT_CHUNK_SIZE,
    )

    p_worker = subparsers.add_parser("worker")
    p_worker.add_argument(
        "--chunk-id",
        type=int,
        required=True,
    )

    subparsers.add_parser("merge")

    args = parser.parse_args()

    if args.command == "prepare":
        prepare(args.chunk_size)
    elif args.command == "worker":
        worker(args.chunk_id)
    elif args.command == "merge":
        merge()
    else:
        raise RuntimeError(f"Unknown command {args.command}")


if __name__ == "__main__":
    main()
