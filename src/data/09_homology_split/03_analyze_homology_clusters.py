#!/usr/bin/env python3

"""Analyze homology components at multiple global identity thresholds."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path("artifacts/homology_split/v1")

PAIRWISE = ROOT / "pairwise_identity"
OUTPUT = ROOT / "cluster_analysis"

THRESHOLDS = (50, 60, 70, 80)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class UnionFind:

    def __init__(self, n):
        self.parent = list(range(n))
        self.size = [1] * n

    def find(self, x):

        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]

        return x

    def union(self, a, b):

        a = self.find(a)
        b = self.find(b)

        if a == b:
            return

        if self.size[a] < self.size[b]:
            a, b = b, a

        self.parent[b] = a
        self.size[a] += self.size[b]

    def labels(self):

        components = {}

        for i in range(len(self.parent)):
            root = self.find(i)
            components.setdefault(root, []).append(i)

        labels = np.empty(len(self.parent), dtype=np.int64)

        # Deterministic labels independent of union order.
        for members in components.values():
            labels[members] = min(members)

        return labels


def main():

    merge_path = PAIRWISE / "pairwise_merge_summary.json"
    seq_path = PAIRWISE / "sequence_table.csv"
    chunk_path = PAIRWISE / "chunks/chunk_manifest.csv"
    master_path = ROOT / "master_population.csv"

    qc = json.loads(merge_path.read_text())

    require(qc["status"] == "PASS", "Pairwise QC missing")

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
    master = pd.read_csv(master_path)

    n = len(seq)

    require(n == 8982, "Unexpected population")
    require(n == qc["sequence_count"], "Sequence count mismatch")

    require(
        np.array_equal(seq["seq_idx"], np.arange(n)),
        "Sequence index mismatch",
    )

    require(
        seq["peptide_id"].is_unique
        and seq["sequence"].is_unique
        and master["peptide_id"].is_unique,
        "Duplicate peptides or sequences",
    )

    require(
        set(seq["peptide_id"]) == set(master["peptide_id"]),
        "Master population mismatch",
    )

    aligned_master = master.set_index("peptide_id").loc[
        seq["peptide_id"]
    ]

    require(
        np.array_equal(
            seq["sequence"].to_numpy(),
            aligned_master["sequence"].to_numpy(),
        ),
        "Master sequence mismatch",
    )

    mic_counts = aligned_master[
        "mic_observation_count"
    ].to_numpy(dtype=np.int64)

    require(
        mic_counts.sum() == 34746,
        "MIC observation count mismatch",
    )

    row_starts = (
        np.arange(n, dtype=np.int64)
        * (2 * n - np.arange(n) - 1)
        // 2
    )

    uf = {t: UnionFind(n) for t in THRESHOLDS}
    edge_counts = {t: 0 for t in THRESHOLDS}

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
            "Non-contiguous pair range",
        )

        alignment_length = data[:, 0].astype(np.int32)
        identical = data[:, 1].astype(np.int32)

        # Exact integer comparisons avoid rounding errors.
        for t in THRESHOLDS:

            hits = np.flatnonzero(
                100 * identical >= t * alignment_length
            )

            edge_counts[t] += len(hits)

            pair_ids = int(row.start_pair_id) + hits

            i = np.searchsorted(
                row_starts, pair_ids, side="right"
            ) - 1

            j = i + 1 + pair_ids - row_starts[i]

            for a, b in zip(i.tolist(), j.tolist()):
                uf[t].union(a, b)

        total_pairs += len(data)

        if (int(row.chunk_id) + 1) % 20 == 0:
            print(
                f"Processed {int(row.chunk_id)+1}"
                f"/{len(chunks)} chunks",
                flush=True,
            )

    require(
        total_pairs == qc["pair_count"] == n * (n - 1) // 2,
        "Total pair count mismatch",
    )

    require(
        not OUTPUT.exists(),
        "Cluster analysis output already exists",
    )

    assignments = seq.copy()
    summaries = []
    size_tables = []

    for t in THRESHOLDS:

        labels = uf[t].labels()

        assignments[f"cluster_id_{t}"] = labels

        table = pd.DataFrame({
            "cluster_id": labels,
            "mic_observations": mic_counts,
        })

        sizes = (
            table.groupby("cluster_id")
            .agg(
                peptide_count=("cluster_id", "size"),
                mic_observation_count=("mic_observations", "sum"),
            )
            .reset_index()
            .sort_values(
                ["peptide_count", "cluster_id"],
                ascending=[False, True],
            )
        )

        sizes.insert(0, "identity_threshold_pct", t)

        require(
            sizes["peptide_count"].sum() == n,
            "Cluster population mismatch",
        )

        require(
            sizes["mic_observation_count"].sum()
            == mic_counts.sum(),
            "Cluster MIC count mismatch",
        )

        count = sizes["peptide_count"]
        largest = int(count.max())

        summaries.append({
            "identity_threshold_pct": t,
            "homology_edges": int(edge_counts[t]),
            "cluster_count": len(sizes),
            "singleton_count": int((count == 1).sum()),
            "non_singleton_count": int((count > 1).sum()),
            "largest_cluster": largest,
            "largest_cluster_pct": 100 * largest / n,
            "largest_cluster_mic_count": int(
                sizes["mic_observation_count"].max()
            ),
            "largest_cluster_mic_pct": (
                100 * sizes["mic_observation_count"].max()
                / mic_counts.sum()
            ),
            "top10_cluster_peptides": int(count.head(10).sum()),
            "median_cluster_size": float(count.median()),
            "mean_cluster_size": float(count.mean()),
            "p95_cluster_size": float(count.quantile(0.95)),
            "clusters_ge_10": int((count >= 10).sum()),
            "clusters_ge_50": int((count >= 50).sum()),
            "clusters_ge_100": int((count >= 100).sum()),
        })

        size_tables.append(sizes)

    # Higher-threshold clusters must be nested within
    # lower-threshold clusters.
    for low, high in zip(THRESHOLDS, THRESHOLDS[1:]):

        nested = assignments.groupby(
            f"cluster_id_{high}"
        )[f"cluster_id_{low}"].nunique()

        require(
            nested.max() == 1,
            "Cluster nesting validation failed",
        )

        require(
            edge_counts[low] >= edge_counts[high],
            "Non-monotonic edge counts",
        )

    summary = pd.DataFrame(summaries)

    OUTPUT.mkdir(parents=True, exist_ok=False)

    assignments.to_csv(
        OUTPUT / "cluster_assignments.csv", index=False
    )

    summary.to_csv(
        OUTPUT / "threshold_comparison.csv", index=False
    )

    pd.concat(size_tables, ignore_index=True).to_csv(
        OUTPUT / "cluster_sizes.csv", index=False
    )

    provenance = {
        "status": "PASS",
        "sequence_count": n,
        "pair_count": total_pairs,
        "mic_observation_count": int(mic_counts.sum()),
        "thresholds_pct": list(THRESHOLDS),
        "identity_definition": (
            "identical_positions / global_alignment_length"
        ),
        "threshold_operator": ">=",
        "clustering_method": "Connected components (Union-Find)",
        "cluster_label_definition": "Minimum member sequence index",
        "pairwise_merge_summary_sha256": sha256(merge_path),
        "master_population_sha256": sha256(master_path),
        "output_sha256": {
            p.name: sha256(p)
            for p in sorted(OUTPUT.glob("*.csv"))
        },
    }

    (OUTPUT / "cluster_analysis_summary.json").write_text(
        json.dumps(provenance, indent=2) + "\n"
    )

    print("\n===== THRESHOLD COMPARISON =====")
    print(summary.to_string(index=False))

    print("\nCLUSTER_ANALYSIS: PASS")


if __name__ == "__main__":
    main()
