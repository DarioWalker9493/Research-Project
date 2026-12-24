#!/usr/bin/env python3

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import rankdata


ROOT = Path("figures/subgroups/validation")
DATA = ROOT / "data"

TARGET = "log10_mic_ug_ml"
GROUP = "homology_cluster_id"

KEYS = [
    "observation_index",
    "dbaasp_id",
    "sequence",
    "ncbi_species_taxid",
    "peptide_group_id",
    GROUP,
]

METRICS = [
    "mae",
    "rmse",
    "r2",
    "spearman",
]

N_BOOTSTRAP = 2000
RANDOM_SEED = 42

rng = np.random.default_rng(RANDOM_SEED)


def sha(path):

    return hashlib.sha256(
        Path(path).read_bytes()
    ).hexdigest()


def read_json(path):

    return json.loads(
        Path(path).read_text()
    )


def verify_manifest(path):

    manifest = read_json(path)

    assert manifest["status"] == "PASS"
    assert manifest["split"] == "validation"
    assert manifest["test_evaluated"] is False

    for filename, checksum in manifest[
        "output_sha256"
    ].items():

        assert sha(filename) == checksum, filename

    return manifest


# ==================================================
# Verify frozen inputs
# ==================================================

subgroups = verify_manifest(
    DATA / "subgroup_manifest.json"
)

prediction_manifest = verify_manifest(
    DATA / "prediction_manifest.json"
)

obs = pd.read_csv(
    DATA / "validation_subgroups.csv",
    dtype=str,
    keep_default_na=False,
)

pred = pd.read_csv(
    DATA / "validation_predictions.csv",
    dtype=str,
)

registry = pd.read_csv(
    DATA / "model_registry.csv",
    dtype=str,
)

coverage = pd.read_csv(
    DATA / "subgroup_coverage.csv",
    keep_default_na=False,
)

assert len(obs) == len(pred) == 3467

assert obs["sequence"].nunique() == 898
assert obs[GROUP].nunique() == 336

assert len(registry) == 31
assert registry["model_id"].is_unique

for key in KEYS:

    assert obs[key].equals(
        pred[key]
    ), key

y = obs[TARGET].astype(float).to_numpy()

np.testing.assert_allclose(
    y,
    pred[TARGET].astype(float),
    atol=1e-8,
    rtol=0,
)

assert np.isfinite(y).all()

model_ids = registry["model_id"].tolist()

all_columns = list(model_ids)

seed_lookup = {}

for row in registry.itertuples(index=False):

    seed_columns = json.loads(row.seed_columns)

    assert len(seed_columns) == int(
        row.available_seed_predictions
    )

    seed_lookup[row.model_id] = seed_columns

    all_columns.extend(seed_columns)

assert len(all_columns) == len(set(all_columns))

P = pred[all_columns].astype(float).to_numpy()

assert np.isfinite(P).all()

column_lookup = {
    name: i
    for i, name in enumerate(all_columns)
}

mean_reference = prediction_manifest[
    "baseline_global_mean"
]

ridge_reference = prediction_manifest[
    "baseline_species_ridge"
]

mean_idx = model_ids.index(mean_reference)
ridge_idx = model_ids.index(ridge_reference)

print("INPUT_INTEGRITY: PASS")
print("Global Mean reference:", mean_reference)
print("Species Ridge reference:", ridge_reference)


# ==================================================
# Regression metrics
# ==================================================

def calculate_metrics(target, predictions):

    n_models = predictions.shape[1]

    result = np.full(
        (n_models, len(METRICS)),
        np.nan,
    )

    if len(target) == 0:

        return result

    errors = predictions - target[:, None]

    result[:, 0] = np.mean(
        np.abs(errors),
        axis=0,
    )

    result[:, 1] = np.sqrt(
        np.mean(errors**2, axis=0)
    )

    if len(target) < 2:

        return result

    # R2 is undefined for a constant target.

    if np.ptp(target) > 0:

        ss_tot = np.sum(
            (target - target.mean())**2
        )

        result[:, 2] = 1 - (
            np.sum(errors**2, axis=0)
            / ss_tot
        )

    # Spearman correlation with tied ranks.

    if np.ptp(target) > 0:

        target_rank = rankdata(target)

        target_centered = (
            target_rank - target_rank.mean()
        )

        pred_rank = rankdata(
            predictions,
            axis=0,
        )

        pred_centered = (
            pred_rank - pred_rank.mean(axis=0)
        )

        numerator = (
            target_centered @ pred_centered
        )

        denominator = np.sqrt(
            np.sum(target_centered**2)
            * np.sum(pred_centered**2, axis=0)
        )

        np.divide(
            numerator,
            denominator,
            out=result[:, 3],
            where=denominator > 0,
        )

    return result


# ==================================================
# Relative improvement
# ==================================================

def relative_improvement(mae, reference):

    mae, reference = np.broadcast_arrays(
        np.asarray(mae, dtype=float),
        np.asarray(reference, dtype=float),
    )

    result = np.full(
        mae.shape,
        np.nan,
    )

    np.divide(
        100 * (reference - mae),
        reference,
        out=result,
        where=(
            np.isfinite(reference)
            & (reference > 0)
        ),
    )

    return result


# ==================================================
# Cluster bootstrap
# ==================================================

def cluster_bootstrap(
    target,
    predictions,
    clusters,
):

    unique_clusters, inverse = np.unique(
        clusters,
        return_inverse=True,
    )

    n_clusters = len(unique_clusters)

    n_models = predictions.shape[1]

    absolute_errors = np.abs(
        predictions - target[:, None]
    )

    # Aggregate absolute errors within clusters.

    cluster_error = np.zeros(
        (n_clusters, n_models),
        dtype=float,
    )

    np.add.at(
        cluster_error,
        inverse,
        absolute_errors,
    )

    cluster_counts = np.bincount(
        inverse,
        minlength=n_clusters,
    ).astype(float)

    # Sample homology clusters with replacement.
    # The same samples are used for every model.

    weights = rng.multinomial(
        n_clusters,
        np.full(
            n_clusters,
            1 / n_clusters,
        ),
        size=N_BOOTSTRAP,
    ).astype(float)

    denominator = (
        weights @ cluster_counts
    )

    bootstrap_mae = (
        weights @ cluster_error
    ) / denominator[:, None]

    improvement_mean = relative_improvement(
        bootstrap_mae,
        bootstrap_mae[:, mean_idx, None],
    )

    improvement_ridge = relative_improvement(
        bootstrap_mae,
        bootstrap_mae[:, ridge_idx, None],
    )

    return {
        "mae": bootstrap_mae,
        "improvement_vs_global_mean_pct": improvement_mean,
        "improvement_vs_species_ridge_pct": improvement_ridge,
    }


def confidence_interval(values):

    if not np.isfinite(values).all():

        return np.nan, np.nan

    low, high = np.quantile(
        values,
        [0.025, 0.975],
    )

    return float(low), float(high)


# ==================================================
# Seed statistics
# ==================================================

def seed_statistics(
    model_id,
    unique_fits,
    point_metrics,
    all_metrics,
):

    seed_columns = seed_lookup[model_id]

    if seed_columns:

        seed_values = all_metrics[
            [
                column_lookup[c]
                for c in seed_columns
            ]
        ]

        seed_type = "multiple_seed_fits"

    elif (
        pd.notna(unique_fits)
        and float(unique_fits) == 1
    ):

        # Deterministic model: one unique fit.

        seed_values = point_metrics[None, :]

        seed_type = "deterministic_single_fit"

    else:

        # No independent seed predictions available,
        # e.g. grouped OOF ensembles.

        seed_values = np.empty(
            (0, len(METRICS))
        )

        seed_type = "not_available"

    result = {
        "seed_evaluation": seed_type,
        "n_seed_fits_evaluated": len(seed_values),
    }

    for j, metric in enumerate(METRICS):

        values = seed_values[:, j]

        finite = values[
            np.isfinite(values)
        ]

        if len(finite) == 0:

            mean = np.nan
            sd = np.nan

        elif len(finite) == 1:

            mean = float(finite[0])

            sd = (
                0.0
                if seed_type == "deterministic_single_fit"
                else np.nan
            )

        else:

            mean = float(finite.mean())

            sd = float(
                finite.std(ddof=1)
            )

        result[f"{metric}_seed_mean"] = mean
        result[f"{metric}_seed_sd"] = sd

        result[f"{metric}_valid_seed_fits"] = len(
            finite
        )

    return result


# ==================================================
# Evaluate each subgroup
# ==================================================

results = []

print("\n===== SUBGROUP EVALUATION =====")

for subgroup in coverage.itertuples(index=False):

    dimension = subgroup.dimension

    label = str(subgroup.subgroup)

    mask = obs[dimension].eq(
        label
    ).to_numpy()

    target = y[mask]

    subgroup_predictions = P[mask]

    clusters = obs.loc[
        mask,
        GROUP,
    ].to_numpy()

    assert mask.sum() == subgroup.n_observations, (
        dimension,
        label,
        int(mask.sum()),
        subgroup.n_observations,
    )

    assert obs.loc[
        mask,
        "sequence",
    ].nunique() == subgroup.n_peptides

    assert len(
        np.unique(clusters)
    ) == subgroup.n_clusters

    eligible = (
        subgroup.n_observations
        >= subgroups["minimum_observations"]
        and subgroup.n_peptides
        >= subgroups["minimum_peptides"]
        and subgroup.n_clusters
        >= subgroups["minimum_clusters"]
    )

    assert eligible == bool(subgroup.eligible)

    # Metrics are calculated even for smaller subgroups.

    all_metrics = calculate_metrics(
        target,
        subgroup_predictions,
    )

    main_metrics = all_metrics[
        :len(model_ids)
    ]

    mae = main_metrics[:, 0]

    improvement_mean = relative_improvement(
        mae,
        mae[mean_idx],
    )

    improvement_ridge = relative_improvement(
        mae,
        mae[ridge_idx],
    )

    # Bootstrap only for sufficiently supported groups.

    if eligible:

        bootstrap = cluster_bootstrap(
            target,
            subgroup_predictions[:, :len(model_ids)],
            clusters,
        )

    else:

        bootstrap = None

    for j, model in enumerate(
        registry.itertuples(index=False)
    ):

        point = main_metrics[j]

        row = {
            "model_id": model.model_id,
            "model_name": model.model_name,
            "family": model.family,
            "model_group": model.model_group,
            "context": model.context,
            "evaluation": model.evaluation,
            "dimension": dimension,
            "subgroup": label,
            "dimension_order": subgroup.dimension_order,
            "subgroup_order": subgroup.subgroup_order,
            "n_observations": subgroup.n_observations,
            "n_peptides": subgroup.n_peptides,
            "n_clusters": subgroup.n_clusters,
            "eligible": eligible,
            "plot": bool(subgroup.plot),
            "mae": point[0],
            "rmse": point[1],
            "r2": point[2],
            "spearman": point[3],
            "improvement_vs_global_mean_pct":
                improvement_mean[j],
            "improvement_vs_species_ridge_pct":
                improvement_ridge[j],
            "n_bootstrap": (
                N_BOOTSTRAP if eligible else 0
            ),
        }

        row.update(
            seed_statistics(
                model.model_id,
                model.unique_fits,
                point,
                all_metrics,
            )
        )

        for metric in [
            "mae",
            "improvement_vs_global_mean_pct",
            "improvement_vs_species_ridge_pct",
        ]:

            if bootstrap is None:

                low, high = np.nan, np.nan

            else:

                low, high = confidence_interval(
                    bootstrap[metric][:, j]
                )

            row[f"{metric}_ci_low"] = low
            row[f"{metric}_ci_high"] = high

        results.append(row)

    if subgroup.plot:

        print(
            f"{dimension:24s} | "
            f"{label:30s} | "
            f"N={subgroup.n_observations:4d} | "
            f"C={subgroup.n_clusters:3d} | "
            f"Bootstrap={eligible}"
        )


# ==================================================
# Result quality control
# ==================================================

results = pd.DataFrame(results)

assert len(results) == (
    len(coverage) * len(registry)
)

assert not results.duplicated(
    ["model_id", "dimension", "subgroup"]
).any()

overall = results.loc[
    results["dimension"] == "overall"
].set_index("model_id")

np.testing.assert_allclose(
    overall.loc[model_ids, "mae"],
    registry["validation_mae"].astype(float),
    atol=2e-6,
    rtol=0,
)

assert results.loc[
    results["n_observations"] > 0,
    ["mae", "rmse"],
].notna().all().all()

assert results.loc[
    ~results["eligible"],
    ["mae_ci_low", "mae_ci_high"],
].isna().all().all()

assert results.loc[
    results["eligible"],
    ["mae_ci_low", "mae_ci_high"],
].notna().all().all()

print("\nGLOBAL_VALIDATION_MAE: PASS")
print("SUBGROUP_METRIC_COVERAGE: PASS")
print("BOOTSTRAP_ELIGIBILITY: PASS")


# ==================================================
# Write results
# ==================================================

output_paths = [
    DATA / "subgroup_metrics.csv",
    ROOT / "baseline/data/subgroup_metrics.csv",
    ROOT / "sequence/data/subgroup_metrics.csv",
]

manifest_path = DATA / "evaluation_manifest.json"

for path in output_paths + [manifest_path]:

    assert not path.exists(), path

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

results.to_csv(
    output_paths[0],
    index=False,
)

for family, path in zip(
    ["baseline", "sequence"],
    output_paths[1:],
):

    results.loc[
        results["family"] == family
    ].to_csv(
        path,
        index=False,
    )

manifest = {
    "status": "PASS",
    "split": "validation",
    "test_evaluated": False,
    "n_observations": len(obs),
    "n_model_variants": len(registry),
    "n_subgroups": len(coverage),
    "n_result_rows": len(results),
    "metrics": METRICS,
    "bootstrap_replicates": N_BOOTSTRAP,
    "bootstrap_seed": RANDOM_SEED,
    "bootstrap_unit": GROUP,
    "bootstrap_interval": "95% percentile",
    "bootstrap_scope": "eligible subgroups only",
    "global_mean_reference": mean_reference,
    "species_ridge_reference": ridge_reference,
    "subgroup_manifest_sha256": sha(
        DATA / "subgroup_manifest.json"
    ),
    "prediction_manifest_sha256": sha(
        DATA / "prediction_manifest.json"
    ),
    "output_sha256": {
        str(path): sha(path)
        for path in output_paths
    },
}

manifest_path.write_text(
    json.dumps(
        manifest,
        indent=2,
    ) + "\n"
)

print("\n===== OVERALL PERFORMANCE =====")

print(
    overall[
        [
            "model_name",
            "mae",
            "mae_ci_low",
            "mae_ci_high",
            "improvement_vs_species_ridge_pct",
        ]
    ].round(4).to_string()
)

print("\nTotal subgroups:", len(coverage))
print("Total models:", len(registry))
print("Total metric rows:", len(results))

print("\nSUBGROUP_EVALUATION: PASS")
print("TEST_NOT_EVALUATED: PASS")
