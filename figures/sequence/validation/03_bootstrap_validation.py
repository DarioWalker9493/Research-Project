import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import rankdata


DATA = Path("figures/sequence/validation/data")
CONFIG = Path("configs/model_selection")

N_BOOTSTRAP = 2000
SEED = 42

IDS = [f"S{i}" for i in range(18)]
METRICS = ["mae", "rmse", "r2", "spearman"]

KEYS = [
    "dbaasp_id",
    "sequence",
    "ncbi_species_taxid",
    "peptide_group_id",
]

TARGET = "log10_mic_ug_ml"
GROUP = "homology_cluster_id"

CI_PATH = DATA / "sequence_bootstrap_ci.csv"
MANIFEST_PATH = DATA / "bootstrap_manifest.json"

assert not CI_PATH.exists()
assert not MANIFEST_PATH.exists()


def sha(path):

    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()


def read(path):

    return json.loads(path.read_text())


# ==================================================
# Verify existing figure data
# ==================================================

checksum_path = DATA / "SHA256SUMS"

previous_checksums = checksum_path.read_text()

for line in previous_checksums.splitlines():

    digest, name = line.split("  ", 1)

    assert sha(DATA / name) == digest, name


selection = read(DATA / "selection_manifest.json")

assert selection["test_evaluated"] is False
assert selection["model_count"] == 18

sources = {}


def verify(path, expected=None):

    path = Path(path)

    digest = sha(path)

    if expected is None:

        expected = selection["source_sha256"][str(path)]

    assert digest == expected, path

    sources[str(path)] = digest

    return path


def verified_json(path):

    return read(verify(path))


base = verified_json(
    CONFIG / "homology60_sequence_base_models.json"
)

equal = verified_json(
    CONFIG / "homology60_sequence_equal_weight_ensembles.json"
)

stack = verified_json(
    CONFIG / "homology60_sequence_ridge_stacking_refined.json"
)

baseline = verified_json(
    Path("figures/baseline/validation/data/selection_manifest.json")
)

for manifest in (base, equal, stack, baseline):

    assert manifest["test_evaluated"] is False


# ==================================================
# Validation reference
# ==================================================

dataset = pd.read_csv(
    verify(
        base["dataset"],
        base["dataset_sha256"],
    ),
    dtype=str,
    usecols=KEYS + [TARGET, GROUP, "split"],
)

reference = dataset.loc[
    dataset["split"].isin(["val", "validation"])
].reset_index(drop=True)

assert len(reference) == 3467
assert reference["sequence"].nunique() == 898
assert reference[GROUP].nunique() == 336
assert reference[GROUP].notna().all()

assert not reference[KEYS + [TARGET]].duplicated().any()

assert dataset.groupby(GROUP)["split"].nunique().max() == 1

y = reference[TARGET].astype(float).to_numpy()
groups = reference[GROUP].to_numpy()

assert np.isfinite(y).all()


# ==================================================
# Load frozen predictions
# ==================================================

matrix = pd.read_csv(
    verify(
        base["prediction_matrix"],
        base["prediction_matrix_sha256"],
    ),
    dtype=str,
)

equal_predictions = pd.read_csv(
    verify(
        equal["prediction_path"],
        equal["prediction_sha256"],
    ),
    dtype=str,
)

stack_predictions = pd.read_csv(
    verify(
        stack["prediction_path"],
        stack["prediction_sha256"],
    ),
    dtype=str,
)


def check_alignment(frame):

    assert len(frame) == len(reference)

    for key in KEYS:

        assert frame[key].equals(reference[key]), key

    np.testing.assert_allclose(
        frame[TARGET].astype(float),
        y,
        atol=1e-8,
        rtol=0,
    )

    if GROUP in frame:

        assert frame[GROUP].equals(reference[GROUP])


for frame in (matrix, equal_predictions, stack_predictions):

    check_alignment(frame)


# S0: use the original training mean

mean_row = next(
    row for row in baseline["selected_models"]
    if row["model"] == "mean"
)

mean_artifact = read(
    verify(
        Path(mean_row["artifact_directory"]) / "metrics.json",
        mean_row["metrics_sha256"],
    )
)

assert mean_artifact["model"]["training_split"] == "train"

constant = mean_artifact["model"]["prediction_log10_mic_ug_ml"]

predictions = {
    "S0": np.full(len(y), constant)
}

# S1-S12: seed-averaged base-model predictions

for i in range(1, 13):

    model_id = f"S{i}"

    predictions[model_id] = (
        matrix[model_id].astype(float).to_numpy()
    )

# S13-S15: predefined ensembles

for i in range(13, 16):

    model_id = f"S{i}"

    predictions[model_id] = (
        equal_predictions[model_id].astype(float).to_numpy()
    )

# S16-S17: grouped out-of-fold predictions

predictions["S16"] = (
    equal_predictions["S16_grouped_oof"].astype(float).to_numpy()
)

predictions["S17"] = (
    stack_predictions["S17_nested_oof"].astype(float).to_numpy()
)

P = np.column_stack(
    [predictions[model_id] for model_id in IDS]
)

assert P.shape == (3467, 18)
assert np.isfinite(P).all()

print("PREDICTION_ALIGNMENT: PASS")


# ==================================================
# Metrics
# ==================================================

def calculate_metrics(target, pred):

    errors = pred - target[:, None]

    mae = np.mean(np.abs(errors), axis=0)

    mse = np.mean(errors**2, axis=0)

    rmse = np.sqrt(mse)

    ss_tot = np.sum(
        (target - target.mean())**2
    )

    assert ss_tot > 0

    r2 = 1 - np.sum(
        errors**2, axis=0
    ) / ss_tot

    # Spearman correlation with correct treatment
    # of ties and repeated bootstrap observations.

    y_rank = rankdata(target)

    y_centered = y_rank - y_rank.mean()

    pred_rank = rankdata(
        pred[:, 1:],
        axis=0,
    )

    pred_centered = (
        pred_rank - pred_rank.mean(axis=0)
    )

    numerator = y_centered @ pred_centered

    denominator = np.sqrt(
        np.sum(y_centered**2) *
        np.sum(pred_centered**2, axis=0)
    )

    spearman = np.full(pred.shape[1], np.nan)

    np.divide(
        numerator,
        denominator,
        out=spearman[1:],
        where=denominator > 0,
    )

    return np.column_stack([
        mae,
        rmse,
        r2,
        spearman,
    ])


# ==================================================
# Reproduce the published point estimates
# ==================================================

original = pd.read_csv(
    DATA / "sequence_validation_metrics.csv"
).set_index("model_id").loc[IDS, METRICS]

point_estimates = calculate_metrics(y, P)

original_values = original.to_numpy(dtype=float)

# MAE, RMSE and R2 must reproduce the original results.

np.testing.assert_allclose(
    point_estimates[:, :3],
    original_values[:, :3],
    atol=2e-6,
    rtol=0,
)

# Diagnose Spearman differences caused by numerical precision.

affected = np.flatnonzero(
    ~np.isclose(
        point_estimates[:, 3],
        original_values[:, 3],
        atol=2e-6,
        rtol=0,
        equal_nan=True,
    )
)

assert set(IDS[i] for i in affected).issubset({
    "S5", "S6", "S7", "S9", "S10", "S11"
})

float32_target = y.astype(np.float32).astype(float)

precision_check = calculate_metrics(
    float32_target,
    P,
)

precision_check_both = calculate_metrics(
    float32_target,
    P.astype(np.float32).astype(float),
)

for i in affected:

    print(
        f"{IDS[i]}: "
        f"original={original_values[i, 3]:.8f} "
        f"float64={point_estimates[i, 3]:.8f} "
        f"float32={precision_check[i, 3]:.8f}"
    )

    assert (
        np.isclose(
            precision_check[i, 3],
            original_values[i, 3],
            atol=2e-6,
            rtol=0,
        )
        or np.isclose(
            precision_check_both[i, 3],
            original_values[i, 3],
            atol=2e-6,
            rtol=0,
        )
    ), IDS[i]

print("NUMERICAL_PRECISION_DIAGNOSTIC: PASS")
print("CANONICAL_FLOAT64_METRICS: PASS")


# ==================================================
# Homology-cluster bootstrap
# ==================================================

unique_groups = np.unique(groups)

cluster_indices = [
    np.flatnonzero(groups == group)
    for group in unique_groups
]

assert len(cluster_indices) == 336

rng = np.random.default_rng(SEED)

bootstrap = np.full(
    (N_BOOTSTRAP, len(IDS), len(METRICS)),
    np.nan,
)

for b in range(N_BOOTSTRAP):

    sampled_clusters = rng.integers(
        0,
        len(cluster_indices),
        size=len(cluster_indices),
    )

    indices = np.concatenate([
        cluster_indices[i]
        for i in sampled_clusters
    ])

    # Same sampled observations for all 18 models.

    bootstrap[b] = calculate_metrics(
        y[indices],
        P[indices],
    )

    if (b + 1) % 250 == 0:

        print(
            f"Bootstrap: {b + 1}/{N_BOOTSTRAP}",
            flush=True,
        )


# ==================================================
# Percentile confidence intervals
# ==================================================

rows = []

for i, model_id in enumerate(IDS):

    for j, metric in enumerate(METRICS):

        values = bootstrap[:, i, j]

        valid = values[np.isfinite(values)]

        if model_id == "S0" and metric == "spearman":

            assert len(valid) == 0

            lower = upper = np.nan

        else:

            assert len(valid) == N_BOOTSTRAP, (
                model_id, metric, len(valid)
            )

            lower, upper = np.quantile(
                valid,
                [0.025, 0.975],
            )

            assert lower <= upper

        rows.append({
            "model_id": model_id,
            "metric": metric,
            "estimate": point_estimates[i, j],
            "original_estimate": original.loc[model_id, metric],
            "ci_lower": lower,
            "ci_upper": upper,
            "valid_replicates": len(valid),
        })

results = pd.DataFrame(rows)

assert len(results) == 72
assert not results.duplicated(
    ["model_id", "metric"]
).any()

results.to_csv(
    CI_PATH,
    index=False,
)

metadata = {
    "status": "PASS",
    "evaluation_split": "validation",
    "test_evaluated": False,
    "dataset_sha256": base["dataset_sha256"],
    "observations": 3467,
    "peptides": 898,
    "homology_clusters": 336,
    "model_count": 18,
    "method": "homology_cluster_percentile_bootstrap",
    "resampling_unit": GROUP,
    "clusters_per_replicate": 336,
    "bootstrap_replicates": N_BOOTSTRAP,
    "random_seed": SEED,
    "confidence_level": 0.95,
    "quantiles": [0.025, 0.975],
    "paired_resampling": True,
    "models_refitted": False,
    "predictions_fixed": True,
    "point_estimate_precision": "float64",
    "spearman_precision_adjusted_models": [
        IDS[i] for i in affected
    ],
    "s16_evaluation": "grouped_oof",
    "s17_evaluation": "nested_grouped_oof",
    "metrics_sha256": sha(CI_PATH),
    "original_metrics_sha256": sha(
        DATA / "sequence_validation_metrics.csv"
    ),
    "source_sha256": sources,
    "note": (
        "Conditional on previously fitted and selected models. "
        "Does not quantify model-selection or training uncertainty."
    ),
}

MANIFEST_PATH.write_text(
    json.dumps(metadata, indent=2) + "\n"
)

checksum_path.write_text(
    previous_checksums.rstrip() + "\n" +
    f"{sha(CI_PATH)}  {CI_PATH.name}\n" +
    f"{sha(MANIFEST_PATH)}  {MANIFEST_PATH.name}\n"
)

print("\n===== MAE: 95% CONFIDENCE INTERVALS =====")

for row in results.loc[
    results["metric"] == "mae"
].itertuples():

    print(
        f"{row.model_id:<5} "
        f"{row.estimate:.4f} "
        f"[{row.ci_lower:.4f}, {row.ci_upper:.4f}]"
    )

print("\nPAIRED_CLUSTER_BOOTSTRAP: PASS")
print("TEST_NOT_EVALUATED: PASS")
print("SEQUENCE_BOOTSTRAP: PASS")
