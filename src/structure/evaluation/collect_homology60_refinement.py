#!/usr/bin/env python3

import csv
import json
import math
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import spearmanr
from sklearn.metrics import r2_score


BASE = Path("artifacts/gnn/homology60_v1")

DATASET = Path(
    "dataset/split/homology_split/mic_observations.csv"
)

GRID = Path("slurm/structure/homology60_refine_grid.tsv")

MANIFEST = Path(
    "configs/model_selection/homology60_structure_base_models.json"
)

OUT = BASE / "ensembles/species"
MATRIX = OUT / "base_validation_predictions.csv"
RANKING = OUT / "refinement_results.csv"

DATASET_SHA = (
    "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970"
    "bfcd081fd5931f766311d7cbb27db35"
)

GRID_SHA = (
    "c3dde984bcb4322f1a1686853e5286c84"
    "eedd7c54371aa567fac3f1abdc953d1"
)

MODELS = {
    "G1": "sequence_edge_gnn",
    "G2": "af3_ca_gnn",
    "G3": "af3_ca_egnn",
    "G4": "af3_backbone_gnn",
    "G5": "af3_backbone_egnn",
    "G6": "xtb_all_atom_egnn",
}

NAMES = {
    "G1": "Sequence-edge GNN",
    "G2": "AF3 C-alpha GNN",
    "G3": "AF3 C-alpha EGNN",
    "G4": "AF3 Backbone GNN",
    "G5": "AF3 Backbone EGNN",
    "G6": "xTB All-atom EGNN",
}

SEEDS = [42, 123, 456, 789, 2026]

KEYS = [
    "dbaasp_id",
    "sequence",
    "ncbi_species_taxid",
    "peptide_group_id",
]

TARGET = "log10_mic_ug_ml"

METRICS = ["mae", "rmse", "r2", "spearman"]

CONFIG_KEYS = [
    "width",
    "layers",
    "dropout",
    "lr",
    "weight_decay",
    "batch_size",
    "epochs",
    "patience",
    "graph_mode",
    "labels_sha256",
    "graph_sha256",
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_json(path):
    return json.loads(path.read_text())


assert sha(DATASET) == DATASET_SHA
assert sha(GRID) == GRID_SHA

for path in (MANIFEST, MATRIX, RANKING):
    assert not path.exists(), path

with GRID.open() as f:
    grid = list(csv.DictReader(f, delimiter="\t"))

assert len(grid) == 18

for task in range(18):

    log = Path(
        f"logs/gnn/homology60_refine_ibu_22029662_{task}.out"
    )

    assert "HOMOLOGY60_REFINE: PASS" in (
        log.read_text(errors="replace").splitlines()
    ), log

print("ALL_18_REFINEMENT_TASKS: PASS")

df = pd.read_csv(
    DATASET,
    dtype=str,
    keep_default_na=False,
)

reference = df.loc[
    df["split"].isin(["val", "validation"]),
    KEYS + [TARGET],
].reset_index(drop=True)

assert len(reference) == 3467
assert reference["sequence"].nunique() == 898
assert not reference.duplicated().any()

y = reference[TARGET].astype(float).to_numpy()

assert np.isfinite(y).all()


def observation_index(frame):

    keys = frame[KEYS].copy()

    keys[TARGET] = (
        frame[TARGET].astype(float).round(10)
    )

    index = pd.MultiIndex.from_frame(keys)

    assert index.is_unique

    return index


reference_index = observation_index(reference)


def load_prediction(path):

    pred = pd.read_csv(
        path,
        dtype=str,
        keep_default_na=False,
    )

    assert len(pred) == len(reference), path

    pred.index = observation_index(pred)

    assert set(pred.index) == set(reference_index), path

    pred = pred.reindex(reference_index)

    np.testing.assert_allclose(
        pred[TARGET].astype(float).to_numpy(),
        y,
        rtol=0,
        atol=1e-8,
    )

    p = pred["prediction"].astype(float).to_numpy()

    assert np.isfinite(p).all(), path

    return p


def calculate_metrics(p):

    error = y - p

    return {
        "mae": float(np.mean(np.abs(error))),
        "rmse": float(np.sqrt(np.mean(error**2))),
        "r2": float(r2_score(y, p)),
        "spearman": float(spearmanr(y, p).statistic),
    }


def collect_group(directory, expected_seeds):

    r = load_json(directory / "validation_summary.json")
    run = load_json(directory / "run_config.json")

    assert r["test_evaluated"] is False
    assert r["pilot"] is False
    assert r["train_observations"] == 27805
    assert r["validation_observations"] == 3467
    assert r["num_seeds"] == len(expected_seeds)

    assert run["labels_sha256"] == DATASET_SHA
    assert set(run["seeds"]) == set(expected_seeds)

    table = pd.read_csv(
        directory / "validation_metrics_by_seed.csv"
    )

    assert len(table) == len(expected_seeds)
    assert set(table["seed"]) == set(expected_seeds)
    assert not table["seed"].duplicated().any()

    assert np.isfinite(
        table[METRICS].to_numpy(dtype=float)
    ).all()

    assert math.isclose(
        float(table["mae"].mean()),
        r["mean_validation_mae"],
        abs_tol=1e-8,
        rel_tol=0,
    )

    predictions = {}
    provenance = {}

    for seed in expected_seeds:

        checkpoint = directory / f"seed_{seed}.pt"

        prediction_path = (
            directory / f"validation_predictions_seed_{seed}.csv"
        )

        assert checkpoint.is_file()
        assert checkpoint.stat().st_size > 0

        p = load_prediction(prediction_path)

        row = table.loc[table["seed"] == seed].iloc[0]

        recomputed = calculate_metrics(p)

        for metric in ("mae", "rmse", "r2"):

            assert math.isclose(
                float(row[metric]),
                recomputed[metric],
                abs_tol=2e-6,
                rel_tol=0,
            ), (directory, seed, metric)

        predictions[seed] = p

        provenance[str(seed)] = {
            "checkpoint_path": str(checkpoint),
            "checkpoint_sha256": sha(checkpoint),
            "prediction_path": str(prediction_path),
            "prediction_sha256": sha(prediction_path),
            "source_directory": str(directory),
            "run_config_sha256": sha(
                directory / "run_config.json"
            ),
        }

    # Verify the original partial or full ensemble.
    p_mean = np.mean(
        np.stack(list(predictions.values())),
        axis=0,
    )

    assert math.isclose(
        calculate_metrics(p_mean)["mae"],
        r["ensemble_validation_metrics"]["mae"],
        abs_tol=2e-6,
        rel_tol=0,
    )

    return run, table, predictions, provenance


def combine(model_id, model, cid, specification=None):

    standard = (
        BASE / "standard" / model / "ibu_job_22027062"
    )

    if specification is None:

        source = standard
        groups = [(source, SEEDS)]

    else:

        source = Path(specification["source_directory"])

        for filename, field in (
            ("run_config.json", "source_config_sha256"),
            (
                "validation_metrics_by_seed.csv",
                "source_metrics_sha256",
            ),
            (
                "validation_predictions_seed_42.csv",
                "source_predictions_sha256",
            ),
        ):
            assert sha(source / filename) == specification[field]

        additional = (
            BASE / "refine" / model / cid / "additional_seeds"
        )

        groups = [
            (source, [42]),
            (additional, SEEDS[1:]),
        ]

    runs = []
    tables = []
    predictions = {}
    provenance = {}

    for directory, seeds in groups:

        run, table, pred, prov = collect_group(
            directory,
            seeds,
        )

        runs.append(run)
        tables.append(table)

        assert not set(predictions).intersection(pred)

        predictions.update(pred)
        provenance.update(prov)

    for run in runs[1:]:
        for key in CONFIG_KEYS:
            assert run[key] == runs[0][key], (model, cid, key)

    config = {
        key: runs[0][key]
        for key in CONFIG_KEYS
    }

    standard_config = load_json(
        standard / "run_config.json"
    )

    assert config["graph_sha256"] == standard_config["graph_sha256"]
    assert config["graph_mode"] == standard_config["graph_mode"]

    if specification is not None:

        for key in (
            "width",
            "layers",
            "dropout",
            "weight_decay",
            "learning_rate",
        ):

            run_key = "lr" if key == "learning_rate" else key

            assert math.isclose(
                float(config[run_key]),
                float(specification[key]),
                rel_tol=0,
                abs_tol=1e-12,
            )

    table = (
        pd.concat(tables, ignore_index=True)
        .sort_values("seed")
        .reset_index(drop=True)
    )

    assert table["seed"].tolist() == SEEDS
    assert set(predictions) == set(SEEDS)

    seed42_mae = float(
        table.loc[table["seed"] == 42, "mae"].iloc[0]
    )

    if specification is not None:
        assert math.isclose(
            seed42_mae,
            float(specification["seed42_mae"]),
            rel_tol=0,
            abs_tol=1e-10,
        )

    stacked = np.stack([predictions[s] for s in SEEDS])

    ensemble = stacked.mean(axis=0)
    ensemble_sd = stacked.std(axis=0, ddof=1)

    ensemble_metrics = calculate_metrics(ensemble)

    mean_metrics = {
        k: float(table[k].mean())
        for k in METRICS
    }

    sd_metrics = {
        k: float(table[k].std(ddof=1))
        for k in METRICS
    }

    prediction_table = reference.copy()
    prediction_table[TARGET] = y
    prediction_table["prediction_mean"] = ensemble
    prediction_table["prediction_sd_across_seeds"] = ensemble_sd

    directory = (
        BASE / "refine" / model / cid / "combined_five_seeds"
    )

    assert not directory.exists(), directory

    summary = {
        "model_id": model_id,
        "model_name": NAMES[model_id],
        "model": model,
        "config_id": cid,
        "mode": "standard" if cid == "C000" else "refine",
        "context": "species",
        "hyperparameters": config,
        "graph_mode": config["graph_mode"],
        "seeds": SEEDS,
        "unique_fits": 5,
        "num_seeds": 5,
        "train_observations": 27805,
        "validation_observations": 3467,
        "seed42_mae": seed42_mae,
        "mean_validation_metrics": mean_metrics,
        "sd_validation_metrics": sd_metrics,
        "mean_validation_mae": mean_metrics["mae"],
        "sd_validation_mae_across_seeds": sd_metrics["mae"],
        "ensemble_validation_metrics": ensemble_metrics,
        "ensemble_point_estimate_precision": "float64",
        "seed_artifacts": provenance,
        "pilot": False,
        "test_evaluated": False,
    }

    return {
        "directory": directory,
        "summary": summary,
        "metrics": table,
        "predictions": prediction_table,
    }


all_candidates = []
winners = {}
ranking = []

for model_id, model in MODELS.items():

    candidates = [combine(model_id, model, "C000")]

    rows = [
        r for r in grid if r["model"] == model
    ]

    assert len(rows) == 3
    assert {int(r["rank"]) for r in rows} == {1, 2, 3}

    for row in rows:

        candidates.append(
            combine(
                model_id,
                model,
                row["config_id"],
                row,
            )
        )

    ranked = sorted(
        candidates,
        key=lambda item: (
            item["summary"]["mean_validation_mae"],
            item["summary"]["config_id"],
        ),
    )

    winners[model_id] = ranked[0]

    print(f"\n===== {model_id} | {NAMES[model_id]} =====")

    print(
        f"{'Rank':>4} {'Config':<7} "
        f"{'Mean MAE':>10} {'SD':>9} {'Ens. MAE':>10}"
    )

    for rank, candidate in enumerate(ranked, 1):

        r = candidate["summary"]

        print(
            f"{rank:>4} {r['config_id']:<7} "
            f"{r['mean_validation_mae']:>10.6f} "
            f"{r['sd_validation_mae_across_seeds']:>9.6f} "
            f"{r['ensemble_validation_metrics']['mae']:>10.6f}"
        )

        ranking.append({
            "model_id": model_id,
            "model": model,
            "rank": rank,
            "config_id": r["config_id"],
            "selected": rank == 1,
            "seed42_mae": r["seed42_mae"],
            "mean_validation_mae": r["mean_validation_mae"],
            "sd_validation_mae_across_seeds": (
                r["sd_validation_mae_across_seeds"]
            ),
            **{
                f"ensemble_{k}": v
                for k, v in r["ensemble_validation_metrics"].items()
            },
            "artifact_directory": str(candidate["directory"]),
        })

    all_candidates.extend(candidates)

assert len(all_candidates) == 24
assert len(winners) == 6

print("\nALL_120_SEED_FITS: PASS")
print("PREDICTION_ALIGNMENT: PASS")
print("SEED_METRIC_REPRODUCIBILITY: PASS")

# Write only after all candidates pass QC.
for candidate in all_candidates:

    directory = candidate["directory"]

    directory.mkdir(parents=True, exist_ok=False)

    candidate["metrics"].to_csv(
        directory / "validation_metrics_by_seed.csv",
        index=False,
    )

    candidate["predictions"].to_csv(
        directory / "validation_deep_ensemble_predictions.csv",
        index=False,
    )

    (directory / "validation_summary.json").write_text(
        json.dumps(candidate["summary"], indent=2) + "\n"
    )

matrix = reference.copy()
matrix[TARGET] = y

selected_models = []

print("\n===== FINAL SELECTED STRUCTURE MODELS =====")

print(
    f"{'ID':<4} {'Model':<24} {'Config':<7} "
    f"{'Mean MAE':>10} {'SD':>9} {'Ens. MAE':>10}"
)

for model_id, candidate in winners.items():

    r = candidate["summary"]
    directory = candidate["directory"]

    prediction_path = (
        directory / "validation_deep_ensemble_predictions.csv"
    )

    summary_path = directory / "validation_summary.json"

    matrix[model_id] = (
        candidate["predictions"]["prediction_mean"]
        .to_numpy()
    )

    selected_models.append({
        "model_id": model_id,
        "model_name": NAMES[model_id],
        "model": MODELS[model_id],
        "config_id": r["config_id"],
        "context": "species",
        "artifact_directory": str(directory),
        "prediction_path": str(prediction_path),
        "prediction_sha256": sha(prediction_path),
        "summary_sha256": sha(summary_path),
        "unique_fits": 5,
        "mean_validation_mae": r["mean_validation_mae"],
        "sd_validation_mae": r["sd_validation_mae_across_seeds"],
        "ensemble_validation_mae": (
            r["ensemble_validation_metrics"]["mae"]
        ),
        "ensemble_validation_metrics": (
            r["ensemble_validation_metrics"]
        ),
        "hyperparameters": r["hyperparameters"],
    })

    print(
        f"{model_id:<4} {NAMES[model_id]:<24} "
        f"{r['config_id']:<7} "
        f"{r['mean_validation_mae']:>10.6f} "
        f"{r['sd_validation_mae_across_seeds']:>9.6f} "
        f"{r['ensemble_validation_metrics']['mae']:>10.6f}"
    )

OUT.mkdir(parents=True, exist_ok=True)

matrix.to_csv(MATRIX, index=False)
pd.DataFrame(ranking).to_csv(RANKING, index=False)

manifest = {
    "dataset": str(DATASET),
    "dataset_sha256": DATASET_SHA,
    "refinement_grid_sha256": GRID_SHA,
    "refinement_job_id": 22029662,
    "context": "species",
    "reference_seeds": SEEDS,
    "selection_metric": "mean_validation_mae",
    "selection_candidates_per_model": 4,
    "validation_observations": 3467,
    "validation_peptides": 898,
    "prediction_matrix": str(MATRIX),
    "prediction_matrix_sha256": sha(MATRIX),
    "refinement_results": str(RANKING),
    "refinement_results_sha256": sha(RANKING),
    "selected_models": selected_models,
    "test_evaluated": False,
}

MANIFEST.write_text(
    json.dumps(manifest, indent=2) + "\n"
)

print("\nSaved:", MATRIX)
print("Saved:", RANKING)
print("Saved:", MANIFEST)

print("\nALL_24_FIVE_SEED_CONFIGURATIONS: PASS")
print("ALL_6_STRUCTURE_BASE_MODELS: PASS")
print("STRUCTURE_DEEP_ENSEMBLES: PASS")
print("TEST_NOT_EVALUATED: PASS")
