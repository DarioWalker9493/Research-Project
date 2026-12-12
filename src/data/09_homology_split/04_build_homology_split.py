#!/usr/bin/env python3

"""Build a species-aware, homology-disjoint AMP benchmark split."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path("artifacts/homology_split/v1")
CLUSTERS = ROOT / "cluster_analysis"
OUTPUT = ROOT / "partition_identity60"

OBSERVATIONS = Path(
    "data/processed/mic_gram_canonical_homology_v1_population.csv"
)

MODEL_OUTPUT = Path(
    "data/processed/mic_gram_canonical_homology_v1_split60.csv"
)

THRESHOLD = 60
SEED = 42
N_RESTARTS = 32

SPLITS = ("train", "val", "test")
FRACTIONS = np.array([0.8, 0.1, 0.1])


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():

    require(not OUTPUT.exists(), "Output already exists")
    require(not MODEL_OUTPUT.exists(), "Model output already exists")

    master_path = ROOT / "master_population.csv"
    master_summary_path = ROOT / "master_population_summary.json"

    cluster_path = CLUSTERS / "cluster_assignments.csv"
    cluster_summary_path = CLUSTERS / "cluster_analysis_summary.json"

    master_qc = json.loads(master_summary_path.read_text())
    cluster_qc = json.loads(cluster_summary_path.read_text())

    require(master_qc["status"] == "PASS", "Master QC missing")
    require(cluster_qc["status"] == "PASS", "Cluster QC missing")

    for path in (master_path, OBSERVATIONS):

        require(
            sha256(path) == master_qc["output_sha256"][str(path)],
            f"Master output checksum mismatch: {path}",
        )

    require(
        sha256(cluster_path)
        == cluster_qc["output_sha256"]["cluster_assignments.csv"],
        "Cluster assignment checksum mismatch",
    )

    require(
        sha256(master_path)
        == cluster_qc["master_population_sha256"],
        "Cluster population checksum mismatch",
    )

    require(
        THRESHOLD in cluster_qc["thresholds_pct"],
        "Identity threshold not available",
    )

    master = pd.read_csv(master_path)
    clusters = pd.read_csv(cluster_path)
    obs = pd.read_csv(OBSERVATIONS)

    require(len(master) == 8982, "Unexpected peptide population")
    require(len(obs) == 34746, "Unexpected observation population")

    require(
        master["peptide_id"].is_unique
        and master["sequence"].is_unique
        and clusters["peptide_id"].is_unique,
        "Duplicate peptides or sequences",
    )

    require(
        set(master["peptide_id"]) == set(clusters["peptide_id"]),
        "Cluster population mismatch",
    )

    cluster_column = f"cluster_id_{THRESHOLD}"

    peptides = master.merge(
        clusters[["peptide_id", "sequence", cluster_column]],
        on=["peptide_id", "sequence"],
        validate="one_to_one",
    ).sort_values("peptide_id").reset_index(drop=True)

    require(len(peptides) == len(master), "Sequence mismatch")

    peptides = peptides.rename(
        columns={cluster_column: "homology_cluster_id"}
    )

    cluster_ids, peptide_cluster = np.unique(
        peptides["homology_cluster_id"],
        return_inverse=True,
    )

    n_clusters = len(cluster_ids)

    require(n_clusters == 1540, "Unexpected cluster count")

    peptides["_cluster_idx"] = peptide_cluster

    require(
        set(obs["dbaasp_id"]) == set(peptides["peptide_id"]),
        "Observation population mismatch",
    )

    require(
        obs["ncbi_species"].notna().all(),
        "Missing species",
    )

    obs_work = obs.merge(
        peptides[["peptide_id", "sequence", "_cluster_idx"]],
        left_on=["dbaasp_id", "sequence"],
        right_on=["peptide_id", "sequence"],
        validate="many_to_one",
    )

    require(
        len(obs_work) == len(obs),
        "Observation mapping mismatch",
    )

    obs_cluster = obs_work["_cluster_idx"].to_numpy()

    species, species_idx = np.unique(
        obs_work["ncbi_species"].astype(str),
        return_inverse=True,
    )

    require(len(species) == 301, "Unexpected species count")

    # ------------------------------------------
    # Cluster-by-species observation matrix
    # ------------------------------------------

    species_counts = np.zeros(
        (n_clusters, len(species)), dtype=np.int64
    )

    np.add.at(
        species_counts,
        (obs_cluster, species_idx),
        1,
    )

    species_present = species_counts > 0

    peptide_counts = np.bincount(
        peptide_cluster, minlength=n_clusters
    )

    observation_counts = species_counts.sum(axis=1)

    require(peptide_counts.sum() == 8982, "Peptide count mismatch")
    require(observation_counts.sum() == 34746, "MIC count mismatch")

    require(
        peptide_counts.max() == 4992,
        "Unexpected largest cluster",
    )

    # ------------------------------------------
    # Soft balancing features
    # ------------------------------------------

    features = [
        peptide_counts,
        observation_counts,
    ]

    feature_names = [
        "peptide_count",
        "mic_observation_count",
    ]

    weights = [4.0, 4.0]

    def add_categories(values, groups, prefix, weight):

        categories = np.unique(values)

        for category in categories:

            counts = np.bincount(
                groups[values == category],
                minlength=n_clusters,
            )

            features.append(counts)
            feature_names.append(f"{prefix}_{category}")
            weights.append(weight / len(categories))

    add_categories(
        peptides["af3_group"].astype(str).to_numpy(),
        peptide_cluster,
        "structure",
        1.0,
    )

    length_bins = np.digitize(
        peptides["sequence_length"].to_numpy(),
        [11, 21, 31, 41, 51],
    )

    add_categories(
        length_bins,
        peptide_cluster,
        "length_bin",
        1.0,
    )

    mic = pd.to_numeric(
        obs_work["log10_mic_ug_ml"],
        errors="raise",
    ).to_numpy()

    require(np.isfinite(mic).all(), "Invalid MIC values")

    mic_bins = np.digitize(mic, [0, 1, 2, 3])

    add_categories(
        mic_bins,
        obs_cluster,
        "mic_bin",
        1.0,
    )

    features = np.column_stack(features).astype(float)
    weights = np.asarray(weights)

    totals = features.sum(axis=0)

    targets = FRACTIONS[:, None] * totals[None, :]

    scales = np.maximum(targets, 1.0)

    coefficients = weights[None, :] / scales**2

    def split_cost(counts):
        return float(
            np.sum(coefficients * (counts - targets)**2)
        )

    # ------------------------------------------
    # Multi-start cluster allocation
    # ------------------------------------------

    rng = np.random.default_rng(SEED)

    best = None
    restart_results = []

    largest = int(np.argmax(peptide_counts))

    for restart in range(N_RESTARTS):

        allocation = np.full(n_clusters, -1, dtype=np.int8)

        # Largest cluster must remain in training.
        reserved = {largest}

        # Species occurring in only one homology cluster
        # force that entire cluster into training.
        unique_species = species_present.sum(axis=0) == 1

        mandatory = np.flatnonzero(
            species_present[:, unique_species].any(axis=1)
        )

        reserved.update(mandatory.tolist())

        covered = species_present[sorted(reserved)].any(axis=0)

        # Greedy species coverage with a size penalty.
        while not covered.all():

            gain = species_present[:, ~covered].sum(axis=1)

            cost = (
                peptide_counts / peptide_counts.sum()
                + observation_counts / observation_counts.sum()
            )

            score = gain / cost

            if restart > 0:
                score *= rng.uniform(0.75, 1.25, n_clusters)

            score[sorted(reserved)] = -np.inf

            selected = int(np.argmax(score))

            require(
                gain[selected] > 0,
                "Unable to complete training species coverage",
            )

            reserved.add(selected)

            covered |= species_present[selected]

        reserved_idx = np.array(sorted(reserved), dtype=int)

        allocation[reserved_idx] = 0

        current = np.zeros_like(targets)
        current[0] = features[reserved_idx].sum(axis=0)

        remaining = np.flatnonzero(allocation < 0)

        # Allocate larger clusters first.
        priority = (
            peptide_counts / peptide_counts.sum()
            + observation_counts / observation_counts.sum()
        )

        if restart > 0:
            priority *= rng.uniform(0.85, 1.15, n_clusters)

        order = remaining[
            np.argsort(-priority[remaining], kind="stable")
        ]

        for c in order:

            delta = np.sum(
                coefficients
                * (
                    (current + features[c] - targets)**2
                    - (current - targets)**2
                ),
                axis=1,
            )

            chosen = int(np.argmin(delta))

            allocation[c] = chosen
            current[chosen] += features[c]

        # Local refinement without moving reserved
        # species-coverage clusters out of training.
        for _ in range(3):

            changed = 0

            for c in rng.permutation(remaining):

                source = int(allocation[c])
                candidate_cost = split_cost(current)
                chosen = source

                for destination in range(3):

                    if destination == source:
                        continue

                    candidate = current.copy()

                    candidate[source] -= features[c]
                    candidate[destination] += features[c]

                    value = split_cost(candidate)

                    if value < candidate_cost - 1e-12:

                        chosen = destination
                        candidate_cost = value

                if chosen != source:

                    current[source] -= features[c]
                    current[chosen] += features[c]

                    allocation[c] = chosen
                    changed += 1

            if changed == 0:
                break

        require((allocation >= 0).all(), "Unassigned cluster")

        require(
            species_present[allocation == 0].any(axis=0).all(),
            "Training species coverage failure",
        )

        require(
            all(np.any(allocation == s) for s in range(3)),
            "Empty partition",
        )

        score = split_cost(current)

        restart_results.append({
            "restart": restart,
            "objective": score,
            "reserved_training_clusters": len(reserved),
            "reserved_training_peptides": int(
                peptide_counts[reserved_idx].sum()
            ),
        })

        if best is None or score < best["score"]:

            best = {
                "score": score,
                "restart": restart,
                "allocation": allocation.copy(),
                "reserved": reserved.copy(),
            }

        print(
            f"Restart {restart+1:02d}/{N_RESTARTS}: "
            f"objective={score:.8f} "
            f"species_coverage={int(covered.sum())}/{len(species)}",
            flush=True,
        )

    # ------------------------------------------
    # Final assignment
    # ------------------------------------------

    allocation = best["allocation"]

    split_names = np.array(SPLITS)

    peptides["split"] = split_names[
        allocation[peptide_cluster]
    ]

    peptides["species_coverage_reserved"] = [
        c in best["reserved"] for c in peptide_cluster
    ]

    require(
        peptides.groupby("homology_cluster_id")["split"]
        .nunique().eq(1).all(),
        "Homology cluster crosses partitions",
    )

    require(
        peptides.groupby("peptide_group_id")["split"]
        .nunique().eq(1).all(),
        "Peptide group crosses partitions",
    )

    model = obs.merge(
        peptides[["peptide_id", "homology_cluster_id", "split"]],
        left_on="dbaasp_id",
        right_on="peptide_id",
        validate="many_to_one",
    ).drop(columns=["peptide_id"])

    require(len(model) == len(obs), "Observation loss")

    require(
        set(model.loc[model["split"] == "train", "ncbi_species"])
        == set(species),
        "Final species coverage failure",
    )

    # ------------------------------------------
    # Output tables
    # ------------------------------------------

    partition_rows = []

    for name in SPLITS:

        p = peptides[peptides["split"] == name]
        o = model[model["split"] == name]

        partition_rows.append({
            "split": name,
            "peptides": len(p),
            "peptide_pct": 100 * len(p) / len(peptides),
            "mic_observations": len(o),
            "mic_pct": 100 * len(o) / len(model),
            "species": o["ncbi_species"].nunique(),
            "clusters": p["homology_cluster_id"].nunique(),
            "mean_sequence_length": p["sequence_length"].mean(),
            "mean_log10_mic": o["log10_mic_ug_ml"].mean(),
        })

    partition_summary = pd.DataFrame(partition_rows)

    coverage = pd.crosstab(
        model["ncbi_species"],
        model["split"],
    ).reindex(columns=SPLITS, fill_value=0).reset_index()

    coverage["total"] = coverage[list(SPLITS)].sum(axis=1)

    coverage["train_covered"] = coverage["train"] > 0

    coverage["evaluated_in_val"] = coverage["val"] > 0
    coverage["evaluated_in_test"] = coverage["test"] > 0

    cluster_manifest = pd.DataFrame({
        "homology_cluster_id": cluster_ids,
        "split": split_names[allocation],
        "peptide_count": peptide_counts,
        "mic_observation_count": observation_counts,
        "species_count": species_present.sum(axis=1),
        "species_coverage_reserved": [
            c in best["reserved"] for c in range(n_clusters)
        ],
    })

    OUTPUT.mkdir(parents=True, exist_ok=False)

    peptides.drop(columns=["_cluster_idx"]).to_csv(
        OUTPUT / "peptide_split_manifest.csv",
        index=False,
    )

    cluster_manifest.to_csv(
        OUTPUT / "cluster_split_manifest.csv",
        index=False,
    )

    partition_summary.to_csv(
        OUTPUT / "partition_summary.csv",
        index=False,
    )

    coverage.to_csv(
        OUTPUT / "species_coverage.csv",
        index=False,
    )

    pd.DataFrame(restart_results).to_csv(
        OUTPUT / "optimization_restarts.csv",
        index=False,
    )

    model.to_csv(MODEL_OUTPUT, index=False)

    summary = {
        "status": "PASS",
        "identity_threshold_pct": THRESHOLD,
        "identity_threshold_operator": ">=",
        "clustering_method": "Connected components",
        "partitioning_method": (
            "Multi-start greedy species coverage, "
            "weighted allocation and local refinement"
        ),
        "seed": SEED,
        "optimization_restarts": N_RESTARTS,
        "selected_restart": best["restart"],
        "objective": best["score"],
        "target_fractions": dict(zip(SPLITS, FRACTIONS.tolist())),
        "peptide_count": int(len(peptides)),
        "mic_observation_count": int(len(model)),
        "cluster_count": n_clusters,
        "species_count": int(len(species)),
        "training_species_count": int(coverage["train_covered"].sum()),
        "excluded_peptides": 0,
        "excluded_observations": 0,
        "cross_partition_clusters": 0,
        "independent_pairwise_leakage_audit": "PENDING",
        "dft_final_qc": "PENDING",
        "balance_feature_weights": dict(
            zip(feature_names, weights.tolist())
        ),
        "sequence_length_bin_boundaries": [11, 21, 31, 41, 51],
        "log10_mic_bin_boundaries": [0, 1, 2, 3],
        "partition_summary": partition_rows,
        "source_sha256": {
            str(p): sha256(p)
            for p in (
                master_path,
                master_summary_path,
                cluster_path,
                cluster_summary_path,
                OBSERVATIONS,
            )
        },
        "output_sha256": {
            str(p): sha256(p)
            for p in sorted(OUTPUT.glob("*.csv"))
        },
        "model_output_sha256": sha256(MODEL_OUTPUT),
    }

    (OUTPUT / "split_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print("\n===== FINAL PARTITION =====")
    print(partition_summary.to_string(index=False))

    print("\n===== SPECIES COVERAGE =====")
    print(
        "Training:",
        int(coverage["train_covered"].sum()),
        "/",
        len(species),
    )

    print("Validation:", int((coverage["val"] > 0).sum()))
    print("Test:", int((coverage["test"] > 0).sum()))

    print("\nSelected restart:", best["restart"])
    print("Objective:", best["score"])

    print("\nHOMOLOGY_SPLIT_BUILD: PASS")


if __name__ == "__main__":
    main()
