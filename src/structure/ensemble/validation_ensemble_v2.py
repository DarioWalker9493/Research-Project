#!/usr/bin/env python3

import hashlib
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import spearmanr
from sklearn.metrics import (
    mean_absolute_error,
    mean_squared_error,
    r2_score,
)
from sklearn.model_selection import GroupKFold


BASE_MANIFEST = Path(
    "configs/model_selection/homology60_structure_base_models_v2.json"
)

OUT = Path(
    "artifacts/gnn/homology60_v1/"
    "ensembles/species/v2/equal_weight"
)

MANIFEST = Path(
    "configs/model_selection/"
    "homology60_structure_equal_weight_ensembles_v2.json"
)

IDS = [f"G{i}" for i in range(1, 8)]

KEYS = [
    "dbaasp_id",
    "sequence",
    "ncbi_species_taxid",
    "peptide_group_id",
]

TARGET = "log10_mic_ug_ml"
GROUP = "homology_cluster_id"

N_FOLDS = 5


def sha(path):

    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()


def load_inputs():

    manifest = json.loads(BASE_MANIFEST.read_text())

    assert manifest["test_evaluated"] is False

    matrix_path = Path(manifest["prediction_matrix"])
    dataset_path = Path(manifest["dataset"])

    assert sha(matrix_path) == manifest["prediction_matrix_sha256"]
    assert sha(dataset_path) == manifest["dataset_sha256"]

    matrix = pd.read_csv(matrix_path, dtype=str)

    dataset = pd.read_csv(
        dataset_path,
        dtype=str,
        usecols=KEYS + [TARGET, GROUP, "split"],
    )

    reference = dataset.loc[
        dataset["split"].isin(["val", "validation"])
    ].reset_index(drop=True)

    assert len(matrix) == len(reference) == 3467

    for key in KEYS:

        assert matrix[key].equals(reference[key]), key

    assert np.allclose(
        matrix[TARGET].astype(float),
        reference[TARGET].astype(float),
        atol=1e-8,
        rtol=0,
    )

    assert reference[GROUP].notna().all()

    assert dataset.groupby(GROUP)["split"].nunique().max() == 1

    matrix[GROUP] = reference[GROUP]

    y = matrix[TARGET].astype(float).to_numpy()

    X = matrix[IDS].astype(float).to_numpy()

    groups = matrix[GROUP].to_numpy()

    assert np.isfinite(X).all()
    assert np.isfinite(y).all()

    assert X.shape == (3467, 7)
    assert len(np.unique(groups)) == 336
    assert matrix["sequence"].nunique() == 898

    return matrix, X, y, groups, manifest


def metrics(y, pred):

    return {
        "n": len(y),
        "mae": float(mean_absolute_error(y, pred)),
        "rmse": float(np.sqrt(mean_squared_error(y, pred))),
        "r2": float(r2_score(y, pred)),
        "spearman": float(spearmanr(y, pred).statistic),
    }


def average_models(X, members):

    indices = [IDS.index(member) for member in members]

    return X[:, indices].mean(axis=1)


def main():

    assert not OUT.exists()
    assert not MANIFEST.exists()

    matrix, X, y, groups, base_manifest = load_inputs()

    print("Validation observations:", len(y))
    print("Unique peptide sequences:", matrix["sequence"].nunique())
    print("Homology clusters:", len(np.unique(groups)))

    predefined = {
        "G8": ["G1", "G2", "G4", "G7"],
        "G9": ["G3", "G5", "G6"],
        "G10": IDS,
    }

    predictions = matrix[
        KEYS + [GROUP, TARGET]
    ].copy()

    results = {}

    for model_id, members in predefined.items():

        pred = average_models(X, members)

        predictions[model_id] = pred

        results[model_id] = {
            "members": members,
            "weights": {
                member: 1 / len(members)
                for member in members
            },
            "validation_metrics": metrics(y, pred),
        }

    # All equal-weight combinations of 2, 3 or 4 models.

    candidates = [
        members
        for size in (2, 3, 4)
        for members in combinations(IDS, size)
    ]

    assert len(candidates) == 91

    P = np.column_stack([
        average_models(X, members)
        for members in candidates
    ])

    errors = np.abs(P - y[:, None])
    squared_errors = (P - y[:, None]) ** 2

    def select_candidate(indices):

        maes = errors[indices].mean(axis=0)
        mses = squared_errors[indices].mean(axis=0)

        return min(
            range(len(candidates)),
            key=lambda j: (
                maes[j],
                mses[j],
                len(candidates[j]),
                j,
            ),
        )

    all_indices = np.arange(len(y))

    best = select_candidate(all_indices)

    best_members = list(candidates[best])

    selected_predictions = P[:, best]

    predictions["G11_selected"] = selected_predictions

    ranking = []

    for j, members in enumerate(candidates):

        ranking.append({
            "candidate_id": f"E{j + 1:03d}",
            "members": ";".join(members),
            "num_members": len(members),
            "mae": float(errors[:, j].mean()),
            "rmse": float(
                np.sqrt(squared_errors[:, j].mean())
            ),
        })

    ranking_df = pd.DataFrame(ranking).sort_values(
        ["mae", "rmse", "num_members", "candidate_id"]
    )

    # Group-separated evaluation of ensemble selection.
    # Each outer fold selects its members without using
    # that fold's observed MIC values.

    cv = GroupKFold(n_splits=N_FOLDS)

    oof = np.full(len(y), np.nan)
    fold_assignments = np.full(len(y), -1, dtype=int)

    folds = []

    for fold, (train_idx, val_idx) in enumerate(
        cv.split(X, y, groups),
        start=1,
    ):

        assert not (
            set(groups[train_idx]) &
            set(groups[val_idx])
        )

        chosen = select_candidate(train_idx)

        oof[val_idx] = P[val_idx, chosen]
        fold_assignments[val_idx] = fold

        fold_result = {
            "fold": fold,
            "selected_candidate": f"E{chosen + 1:03d}",
            "selected_members": list(candidates[chosen]),
            "train_observations": len(train_idx),
            "validation_observations": len(val_idx),
            "train_groups": len(np.unique(groups[train_idx])),
            "validation_groups": len(np.unique(groups[val_idx])),
            "metrics": metrics(y[val_idx], oof[val_idx]),
        }

        folds.append(fold_result)

    assert np.isfinite(oof).all()
    assert (fold_assignments > 0).all()

    predictions["G11_grouped_oof"] = oof
    predictions["outer_fold"] = fold_assignments

    results["G11"] = {
        "selected_candidate": f"E{best + 1:03d}",
        "members": best_members,
        "weights": {
            member: 1 / len(best_members)
            for member in best_members
        },
        "number_of_candidates": len(candidates),
        "selected_validation_metrics": metrics(
            y, selected_predictions
        ),
        "grouped_oof_validation_metrics": metrics(y, oof),
        "group_column": GROUP,
        "n_folds": N_FOLDS,
        "folds": folds,
    }

    OUT.mkdir(parents=True, exist_ok=False)

    predictions_path = OUT / "validation_predictions.csv"

    predictions.to_csv(
        predictions_path,
        index=False,
    )

    ranking_df.to_csv(
        OUT / "candidate_ranking.csv",
        index=False,
    )

    manifest = {
        "base_manifest": str(BASE_MANIFEST),
        "base_manifest_sha256": sha(BASE_MANIFEST),
        "dataset_sha256": base_manifest["dataset_sha256"],
        "context": "species",
        "test_evaluated": False,
        "selection_metric": "mae",
        "validation_observations": len(y),
        "group_column": GROUP,
        "homology_clusters": len(np.unique(groups)),
        "candidate_sizes": [2, 3, 4],
        "number_of_candidates": len(candidates),
        "prediction_path": str(predictions_path),
        "prediction_sha256": sha(predictions_path),
        "results": results,
        "note": (
            "Grouped OOF evaluates ensemble selection conditional "
            "on base models already optimized on the validation set. "
            "The untouched test set provides final external evaluation."
        ),
    }

    MANIFEST.write_text(
        json.dumps(manifest, indent=2) + "\n"
    )

    print("\n===== EQUAL-WEIGHT ENSEMBLES =====")

    print(
        f"{'Model':<18} "
        f"{'MAE':>8} "
        f"{'RMSE':>8} "
        f"{'R2':>8} "
        f"{'Spearman':>10}"
    )

    for model_id in ("G8", "G9", "G10"):

        m = results[model_id]["validation_metrics"]

        print(
            f"{model_id:<18} "
            f"{m['mae']:>8.4f} "
            f"{m['rmse']:>8.4f} "
            f"{m['r2']:>8.4f} "
            f"{m['spearman']:>10.4f}"
        )

    for label, key in (
        ("G11 selected", "selected_validation_metrics"),
        ("G11 grouped OOF", "grouped_oof_validation_metrics"),
    ):

        m = results["G11"][key]

        print(
            f"{label:<18} "
            f"{m['mae']:>8.4f} "
            f"{m['rmse']:>8.4f} "
            f"{m['r2']:>8.4f} "
            f"{m['spearman']:>10.4f}"
        )

    print("\nBest ensemble members:", best_members)

    print("\n===== TOP 10 COMBINATIONS =====")

    print(
        ranking_df.head(10).to_string(index=False)
    )

    print("\n===== GROUPED CV SELECTION =====")

    for fold in folds:

        print(
            f"Fold {fold['fold']}: "
            f"{fold['selected_members']} | "
            f"MAE={fold['metrics']['mae']:.4f}"
        )

    print("\nEQUAL_WEIGHT_ENSEMBLES: PASS")
    print("HOMOLOGY_GROUPED_CV: PASS")
    print("TEST_NOT_EVALUATED: PASS")


if __name__ == "__main__":

    main()
