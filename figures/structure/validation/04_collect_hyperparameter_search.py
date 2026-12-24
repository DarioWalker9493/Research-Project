import os
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


DATA = Path(
    os.environ.get(
        "AMP_STRUCTURE_FIGURE_DIR",
        "figures/structure/validation",
    )
) / "data"
BASE = Path("artifacts/gnn/homology60_v1")

MANIFEST = Path(
    "configs/model_selection/homology60_structure_base_models_v2.json"
)

COARSE = Path("slurm/structure/homology60_coarse_grid.tsv")
FINE = Path("slurm/structure/homology60_fine_grid.tsv")
FINE_G7 = Path(
    "slurm/structure/homology60_xtb_gnn_fine_grid.tsv"
)

OUTPUT = DATA / "structure_hyperparameter_search.csv"
METADATA = DATA / "hyperparameter_search_manifest.json"
CHECKSUMS = DATA / "SHA256SUMS"

assert not OUTPUT.exists()
assert not METADATA.exists()

sources = {}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verify(path, expected=None):

    path = Path(path)
    digest = sha(path)

    if expected is not None:
        assert digest == expected, path

    sources[str(path)] = digest

    return path


def read_json(path, expected=None):
    return json.loads(verify(path, expected).read_text())


# Verify existing figure data.

previous_checksums = CHECKSUMS.read_text()

for line in previous_checksums.splitlines():

    digest, name = line.split("  ", 1)

    assert sha(DATA / name) == digest, name


base = read_json(MANIFEST)

assert base["test_evaluated"] is False
assert base["validation_observations"] == 3467
assert base["selection_metric"] == "mean_validation_mae"

verify(
    base["dataset"],
    base["dataset_sha256"],
)

verify(
    COARSE,
    "0e670cb87c4a10f6a75213bbf141c1cb4aec78200b9388a7634fd437ba74aa46",
)

verify(
    FINE,
    "42f65d3ad5ed226acf9da9be2d6872808b8e1446ebef9199876f9169b34cbbfc",
)

coarse = pd.read_csv(COARSE, sep="\t")
verify(
    FINE_G7,
    "db70e0d6bffc0c33fbcf4dd5fdc249c6c255a4519cfcaa3e23aad1492a0da501",
)

fine = pd.concat(
    [
        pd.read_csv(FINE, sep="\t"),
        pd.read_csv(FINE_G7, sep="\t"),
    ],
    ignore_index=True,
)

assert len(coarse) == 48
assert len(fine) == 168

assert set(coarse["config_id"]) == {
    f"C{i:03d}" for i in range(48)
}

assert not fine.duplicated(
    ["model", "config_id"]
).any()

ranking = pd.read_csv(
    verify(
        base["refinement_results"],
        base["refinement_results_sha256"],
    )
)

assert len(ranking) == 28

rows = []

for selected in base["selected_models"]:

    model_id = selected["model_id"]
    model = selected["model"]
    name = selected["model_name"]
    winner = selected["config_id"]

    fine_model = fine.loc[
        fine["model"] == model
    ]

    assert len(fine_model) == 24

    assert set(fine_model["config_id"]) == {
        f"F{i:03d}" for i in range(1, 25)
    }

    configurations = pd.concat(
        [coarse, fine_model],
        ignore_index=True,
    )

    results = []

    for _, config in configurations.iterrows():

        cid = config["config_id"]

        if cid == "C000":

            stage = "Standard"

            directory = (
                BASE / "standard" /
                model / (
                    "ibu_job_22032422"
                    if model_id == "G7"
                    else "ibu_job_22027062"
                )
            )

            expected_seeds = {
                42, 123, 456, 789, 2026
            }

            position = 0

        elif cid.startswith("C"):

            stage = "Coarse"

            directory = (
                BASE / "sweep" /
                "coarse" / model / cid
            )

            expected_seeds = {42}
            position = int(cid[1:])

        else:

            stage = "Fine"

            directory = (
                BASE / "sweep" /
                "fine" / model / cid
            )

            expected_seeds = {42}
            position = 47 + int(cid[1:])

        summary = read_json(
            directory / "validation_summary.json"
        )

        run = read_json(
            directory / "run_config.json"
        )

        assert summary["test_evaluated"] is False
        assert summary["pilot"] is False
        assert summary["train_observations"] == 27805
        assert summary["validation_observations"] == 3467

        assert summary["num_seeds"] == len(
            expected_seeds
        )

        assert set(run["seeds"]) == expected_seeds

        assert (
            run["labels_sha256"] ==
            base["dataset_sha256"]
        )

        for key in (
            "graph_sha256",
            "graph_mode",
            "batch_size",
            "epochs",
            "patience",
        ):

            assert (
                run[key] ==
                selected["hyperparameters"][key]
            ), (model, cid, key)

        for key in (
            "width",
            "layers",
            "dropout",
            "learning_rate",
            "weight_decay",
        ):

            run_key = (
                "lr" if key == "learning_rate"
                else key
            )

            assert math.isclose(
                float(run[run_key]),
                float(config[key]),
                rel_tol=0,
                abs_tol=1e-12,
            ), (model, cid, key)

        metrics = pd.read_csv(
            verify(
                directory /
                "validation_metrics_by_seed.csv"
            )
        )

        assert len(metrics) == len(expected_seeds)
        assert set(metrics["seed"]) == expected_seeds

        assert not metrics["seed"].duplicated().any()

        assert math.isclose(
            metrics["mae"].mean(),
            summary["mean_validation_mae"],
            rel_tol=0,
            abs_tol=1e-8,
        )

        seed42 = metrics.loc[
            metrics["seed"] == 42
        ].iloc[0]

        results.append({
            "model_id": model_id,
            "model_name": name,
            "model": model,
            "config_id": cid,
            "position": position,
            "stage": stage,
            "seed": 42,
            "width": int(config["width"]),
            "layers": int(config["layers"]),
            "dropout": float(config["dropout"]),
            "learning_rate": float(config["learning_rate"]),
            "weight_decay": float(config["weight_decay"]),
            "mae": float(seed42["mae"]),
            "rmse": float(seed42["rmse"]),
            "r2": float(seed42["r2"]),
            "spearman": float(seed42["spearman"]),
            "final_selected": int(cid == winner),
            "artifact_directory": str(directory),
        })

    assert len(results) == 72

    best = min(
        results,
        key=lambda r: (r["mae"], r["config_id"]),
    )

    standard = next(
        r for r in results
        if r["config_id"] == "C000"
    )

    for row in results:

        row["best_seed42"] = int(
            row["config_id"] == best["config_id"]
        )

        row["standard_mae"] = standard["mae"]

    refined = ranking.loc[
        ranking["model_id"] == model_id
    ]

    assert len(refined) == 4

    assert (
        refined.sort_values("rank").iloc[0]["config_id"]
        == winner
    )

    for _, row in refined.iterrows():

        candidate = next(
            r for r in results
            if r["config_id"] == row["config_id"]
        )

        assert math.isclose(
            candidate["mae"],
            row["seed42_mae"],
            rel_tol=0,
            abs_tol=1e-10,
        )

    rows.extend(results)

    print(
        f"{model_id:<4} {name:<25} "
        f"| Standard: {standard['mae']:.6f} "
        f"| Seed42 best: {best['config_id']} "
        f"({best['mae']:.6f}) "
        f"| Final: {winner}"
    )


df = pd.DataFrame(rows)

assert len(df) == 504
assert df["model_id"].nunique() == 7

assert not df.duplicated(
    ["model_id", "config_id"]
).any()

assert (df.groupby("model_id").size() == 72).all()

assert df["stage"].value_counts().to_dict() == {
    "Coarse": 329,
    "Fine": 168,
    "Standard": 7,
}

assert df["best_seed42"].sum() == 7
assert df["final_selected"].sum() == 7

assert np.isfinite(
    df[["mae", "rmse", "r2", "spearman"]]
    .to_numpy()
).all()

df.to_csv(OUTPUT, index=False)

metadata = {
    "status": "PASS",
    "evaluation_split": "validation",
    "test_evaluated": False,
    "dataset_sha256": base["dataset_sha256"],
    "architectures": 7,
    "configurations_per_model": 72,
    "total_configurations": 504,
    "standard_configurations": 7,
    "coarse_configurations": 329,
    "fine_configurations": 168,
    "seed": 42,
    "selection_metric": base["selection_metric"],
    "metrics_sha256": sha(OUTPUT),
    "source_sha256": sources,
    "note": (
        "All plotted MAEs correspond to seed 42. "
        "Final selection was based on mean validation "
        "MAE across five seeds."
    ),
}

METADATA.write_text(
    json.dumps(metadata, indent=2) + "\n"
)

CHECKSUMS.write_text(
    previous_checksums.rstrip() + "\n" +
    f"{sha(OUTPUT)}  {OUTPUT.name}\n" +
    f"{sha(METADATA)}  {METADATA.name}\n"
)

print("\nALL_504_CONFIGURATIONS: PASS")
print("REFINEMENT_SELECTION_INTEGRITY: PASS")
print("GRAPH_AND_DATASET_INTEGRITY: PASS")
print("TEST_NOT_EVALUATED: PASS")
print("HYPERPARAMETER_SEARCH_COLLECTION: PASS")
