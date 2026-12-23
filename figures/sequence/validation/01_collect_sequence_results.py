import csv
import hashlib
import json
import math
from pathlib import Path

OUT = Path("figures/sequence/validation/data")
CONFIG = Path("configs/model_selection")

BASE = CONFIG / "homology60_sequence_base_models.json"
EQUAL = CONFIG / "homology60_sequence_equal_weight_ensembles.json"
STACK = CONFIG / "homology60_sequence_ridge_stacking_refined.json"

BASELINE = Path(
    "figures/baseline/validation/data/selection_manifest.json"
)

EXPECTED_SHA = (
    "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970"
    "bfcd081fd5931f766311d7cbb27db35"
)

METRICS = ("mae", "rmse", "r2", "spearman")

sources = {}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def checked_read(path, expected=None):

    path = Path(path)
    digest = sha(path)

    if expected is not None:
        assert digest == expected, path

    sources[str(path)] = digest

    return json.loads(path.read_text())


def verify(path, expected):

    path = Path(path)

    assert sha(path) == expected, path

    sources[str(path)] = expected


def check_summary(r):

    assert r["test_evaluated"] is False
    assert r["train_observations"] == 27805
    assert r["validation_observations"] == 3467


def group(i):

    if i == 0:
        return "Global Mean"
    if i <= 4:
        return "Classical"
    if i <= 8:
        return "ESM"
    if i <= 12:
        return "ESM + k-mer"

    return "Ensemble"


def metric_row(i, name, evaluation, metrics):

    return {
        "model_id": f"S{i}",
        "model_name": name,
        "model_group": group(i),
        "evaluation": evaluation,
        **{
            metric: metrics[metric]
            for metric in METRICS
        },
    }


base = checked_read(BASE)
equal = checked_read(EQUAL)
stack = checked_read(STACK)
baseline = checked_read(BASELINE)

for manifest in (base, equal, stack, baseline):

    assert manifest["test_evaluated"] is False
    assert manifest["dataset_sha256"] == EXPECTED_SHA

assert base["context"] == "species"
assert equal["context"] == "species"
assert stack["context"] == "species"

assert base["validation_observations"] == 3467
assert base["validation_peptides"] == 898

assert equal["homology_clusters"] == 336
assert stack["homology_clusters"] == 336

assert stack["search_stage"] == "refined"

verify(Path(base["dataset"]), EXPECTED_SHA)

verify(
    Path(base["prediction_matrix"]),
    base["prediction_matrix_sha256"],
)

for manifest in (equal, stack):

    assert Path(manifest["base_manifest"]) == BASE

    verify(BASE, manifest["base_manifest_sha256"])

    verify(
        Path(manifest["prediction_path"]),
        manifest["prediction_sha256"],
    )

verify(
    Path(stack["model_path"]),
    stack["model_sha256"],
)

assert stack["selected_final_alpha"] == 100.0

# ==================================================
# S0: Global mean
# ==================================================

mean = next(
    r for r in baseline["selected_models"]
    if r["model"] == "mean"
)

mean_summary = checked_read(
    Path(mean["artifact_directory"]) / "validation_summary.json",
    mean["summary_sha256"],
)

check_summary(mean_summary)

results = [
    metric_row(
        0,
        "Global Mean",
        "constant_prediction",
        mean_summary["mean_validation_metrics"],
    )
]

# ==================================================
# S1-S12: Optimized base models
# ==================================================

optimization = []

selected_models = sorted(
    base["selected_models"],
    key=lambda r: int(r["model_id"][1:]),
)

assert [r["model_id"] for r in selected_models] == [
    f"S{i}" for i in range(1, 13)
]

for row in selected_models:

    i = int(row["model_id"][1:])
    name = row["model_name"]

    directory = Path(row["artifact_directory"])

    optimized = checked_read(
        directory / "validation_summary.json",
        row["summary_sha256"],
    )

    check_summary(optimized)

    verify(
        Path(row["prediction_path"]),
        row["prediction_sha256"],
    )

    # Existing artifact hierarchy:
    # artifacts/<branch>/homology60_v1/<phase>/<model>/species

    branch_root = Path(*directory.parts[:3])
    model_folder = directory.parts[4]

    standard_path = (
        branch_root / "standard" /
        model_folder / "species" /
        "validation_summary.json"
    )

    standard = checked_read(standard_path)

    check_summary(standard)

    mean_opt = optimized["mean_validation_metrics"]
    ensemble_opt = optimized["ensemble_validation_metrics"]

    assert math.isclose(
        mean_opt["mae"],
        row["mean_validation_mae"],
        abs_tol=1e-6,
    )

    assert math.isclose(
        ensemble_opt["mae"],
        row["ensemble_validation_mae"],
        abs_tol=1e-6,
    )

    results.append(
        metric_row(
            i,
            name,
            "seed_averaged_prediction",
            ensemble_opt,
        )
    )

    for stage, summary, metrics in (
        (
            "standard",
            standard,
            standard["mean_validation_metrics"],
        ),
        (
            "optimized",
            optimized,
            mean_opt,
        ),
        (
            "optimized_ensemble",
            optimized,
            ensemble_opt,
        ),
    ):

        sd = (
            summary["sd_validation_metrics"]
            if stage != "optimized_ensemble"
            else {}
        )

        optimization.append({
            **metric_row(i, name, stage, metrics),
            "unique_fits": row["unique_fits"],
            **{
                f"{m}_sd": sd.get(m)
                for m in METRICS
            },
        })

# ==================================================
# S13-S16: Equal-weight ensembles
# ==================================================

ensemble_names = {
    13: "ESM Ensemble",
    14: "Hybrid Ensemble",
    15: "All-model Ensemble",
    16: "Selected Ensemble",
}

for i in range(13, 17):

    r = equal["results"][f"S{i}"]

    if i == 16:
        metrics = r["grouped_oof_validation_metrics"]
        evaluation = "grouped_oof"
    else:
        metrics = r["validation_metrics"]
        evaluation = "equal_weight_prediction"

    assert metrics["n"] == 3467

    results.append(
        metric_row(
            i,
            ensemble_names[i],
            evaluation,
            metrics,
        )
    )

# ==================================================
# S17: Refined ridge stacking
# ==================================================

metrics = stack["nested_grouped_oof_metrics"]

assert metrics["n"] == 3467

results.append(
    metric_row(
        17,
        "Ridge Stacking",
        "nested_grouped_oof",
        metrics,
    )
)

coefficients = [
    {
        "model_id": row["model_id"],
        "model_name": row["model_name"],
        "model_group": group(int(row["model_id"][1:])),
        "coefficient": stack["coefficients"][row["model_id"]],
    }
    for row in selected_models
]

alpha_search = sorted(
    stack["final_alpha_search"],
    key=lambda r: r["alpha"],
)

assert len(alpha_search) == 12

assert min(
    alpha_search,
    key=lambda r: r["mae"],
)["alpha"] == stack["selected_final_alpha"]

# ==================================================
# Quality control
# ==================================================

assert len(results) == 18
assert len(optimization) == 36
assert len(coefficients) == 12

for row in results:

    for metric in METRICS:

        if row["model_id"] == "S0" and metric == "spearman":
            assert row[metric] is None
        else:
            assert math.isfinite(row[metric])

for row in optimization:

    for metric in METRICS:
        assert math.isfinite(row[metric])

# ==================================================
# Export
# ==================================================

OUT.mkdir(parents=True, exist_ok=False)


def write_csv(name, rows):

    with (OUT / name).open("w", newline="") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(rows[0]),
        )

        writer.writeheader()
        writer.writerows(rows)


write_csv(
    "sequence_validation_metrics.csv",
    results,
)

write_csv(
    "sequence_optimization.csv",
    optimization,
)

write_csv(
    "stacking_coefficients.csv",
    coefficients,
)

write_csv(
    "stacking_alpha_search.csv",
    alpha_search,
)

manifest = {
    "status": "PASS",
    "dataset_sha256": EXPECTED_SHA,
    "context": "species",
    "validation_observations": 3467,
    "validation_peptides": 898,
    "validation_homology_clusters": 336,
    "reference_seeds": base["reference_seeds"],
    "model_count": 18,
    "selected_ensemble_members": equal["results"]["S16"]["members"],
    "selected_ensemble_full_validation_metrics": (
        equal["results"]["S16"]["selected_validation_metrics"]
    ),
    "stacking_alpha": stack["selected_final_alpha"],
    "stacking_intercept": stack["intercept"],
    "test_evaluated": False,
    "source_sha256": sources,
}

(OUT / "selection_manifest.json").write_text(
    json.dumps(manifest, indent=2) + "\n"
)

(OUT / "SHA256SUMS").write_text(
    "".join(
        f"{sha(p)}  {p.name}\n"
        for p in sorted(OUT.iterdir())
        if p.is_file()
    )
)

print(
    f"{'ID':<5} {'Model':<28} "
    f"{'MAE':>9} {'RMSE':>9} {'R2':>9} {'Spearman':>9}"
)

for row in results:

    values = [
        f"{row[m]:.4f}" if row[m] is not None else "N/A"
        for m in METRICS
    ]

    print(
        f"{row['model_id']:<5} "
        f"{row['model_name']:<28} "
        + " ".join(f"{x:>9}" for x in values)
    )

print("\nALL_18_SEQUENCE_MODELS: PASS")
print("SOURCE_INTEGRITY: PASS")
print("TEST_NOT_EVALUATED: PASS")
print("SEQUENCE_RESULT_COLLECTION: PASS")
