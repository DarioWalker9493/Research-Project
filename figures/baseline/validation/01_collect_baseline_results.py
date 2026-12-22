import csv
import hashlib
import json
import math
from pathlib import Path

BASE = Path("artifacts/baseline/homology60_v1")
OUT = Path("figures/baseline/validation/data")

DATASET = Path("dataset/split/homology_split/mic_observations.csv")

EXPECTED_SHA = (
    "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970"
    "bfcd081fd5931f766311d7cbb27db35"
)

SEEDS = [42, 123, 456, 789, 2026]
MODELS = ("ridge", "kmer", "random_forest", "xgboost")
CONTEXTS = ("none", "gram", "species")
METRICS = ("mae", "rmse", "r2", "spearman")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


assert sha(DATASET) == EXPECTED_SHA


def candidate(model, context, label, directory):

    path = directory / "validation_summary.json"
    metrics_path = directory / "metrics.json"

    r = read(path)
    raw = read(metrics_path)

    assert r["test_evaluated"] is False
    assert r["train_observations"] == 27805
    assert r["validation_observations"] == 3467
    assert sorted(r["seeds"]) == sorted(SEEDS)

    deterministic = model in ("mean", "ridge", "kmer")

    assert r["deterministic"] is deterministic

    if deterministic:
        assert r["sd_validation_mae_across_seeds"] == 0
        unique_fits = 1
    else:
        assert r["unique_fits"] == 5
        unique_fits = 5

    if model != "mean":
        assert raw["input_sha256"] == EXPECTED_SHA

    if model == "ridge":
        params = {
            "alpha": r["alpha"],
            "solver": r["solver"],
        }

    elif model == "kmer":
        params = {
            "alpha": r["alpha"],
            "ngram_range": r["ngram_range"],
            "solver": r["solver"],
        }

    elif model in ("random_forest", "xgboost"):
        params = {
            **r["parameters"],
            "n_estimators": r["n_estimators"],
        }

    else:
        params = {}

    result = {
        "model": model,
        "context": context,
        "selected_from": label,
        "deterministic": deterministic,
        "unique_fits": unique_fits,
        "train_observations": 27805,
        "validation_observations": 3467,
        "artifact_directory": str(directory),
        "summary_sha256": sha(path),
        "metrics_sha256": sha(metrics_path),
        "parameters": json.dumps(params, sort_keys=True),
    }

    for metric in METRICS:
        result[f"{metric}_mean"] = (
            r["mean_validation_metrics"][metric]
        )
        result[f"{metric}_sd"] = (
            r["sd_validation_metrics"][metric]
        )

    assert math.isfinite(result["mae_mean"])

    return result


mean = candidate(
    "mean", "none", "standard",
    BASE / "standard" / "mean",
)

standard = [mean]
optimized = [mean]
all_candidates = [mean]

for model in MODELS:
    for context in CONTEXTS:

        original = candidate(
            model, context, "standard",
            BASE / "standard" / model / context,
        )

        candidates = [original]

        if model in ("ridge", "kmer"):

            for phase in ("sweep", "refine"):

                candidates.append(candidate(
                    model, context, phase,
                    BASE / phase / model / context,
                ))

        else:

            for rank in (1, 2, 3):

                candidates.append(candidate(
                    model, context, f"rank_{rank}",
                    BASE / "refine" / model / context /
                    f"rank_{rank}",
                ))

        best = min(
            candidates,
            key=lambda row: row["mae_mean"],
        )

        standard.append(original)
        optimized.append(best)
        all_candidates.extend(candidates)

        print(
            f"{model}/{context}: "
            f"{best['selected_from']} | "
            f"MAE={best['mae_mean']:.6f}"
        )

assert len(standard) == 13
assert len(optimized) == 13
assert len(all_candidates) == 43

OUT.mkdir(parents=True, exist_ok=False)


def write_csv(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
        )
        writer.writeheader()
        writer.writerows(rows)


write_csv(OUT / "standard_validation.csv", standard)
write_csv(OUT / "optimized_validation.csv", optimized)

manifest = {
    "status": "PASS",
    "dataset_sha256": EXPECTED_SHA,
    "selection_metric": "mean_validation_mae",
    "seeds": SEEDS,
    "variants": 13,
    "candidate_summaries": len(all_candidates),
    "test_evaluated": False,
    "prediction_ensemble_used": False,
    "selected_models": optimized,
    "all_candidates": all_candidates,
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

print("\nBASELINE_RESULT_COLLECTION: PASS")
