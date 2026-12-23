#!/bin/bash

#SBATCH --job-name=h60_tree_refine
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-11%4
#SBATCH --output=logs/sequence/h60_tree_refine_%A_%a.out
#SBATCH --error=logs/sequence/h60_tree_refine_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

PYTHON=".venv/bin/python"

MODELS=(esm_rf esm_xgb esm_kmer_rf esm_kmer_xgb)
IDS=(S6 S7 S10 S11)
SCRIPTS=(hybrid_esm_rf.py hybrid_esm_xgboost.py hybrid_esm_rf.py hybrid_esm_xgboost.py)
FEATURES=(esm esm esm_kmer esm_kmer)
TREES=(300 500 300 500)

INDEX=$((SLURM_ARRAY_TASK_ID / 3))
RANK=$((SLURM_ARRAY_TASK_ID % 3 + 1))

MODEL="${MODELS[$INDEX]}"
MODEL_ID="${IDS[$INDEX]}"
SCRIPT="${SCRIPTS[$INDEX]}"
FEATURE_SET="${FEATURES[$INDEX]}"
N_ESTIMATORS="${TREES[$INDEX]}"

DATASET="dataset/split/homology_split/mic_observations.csv"
EMBEDDINGS="artifacts/embeddings/esm2_t30_150M_mean.npz"

BASE="artifacts/sequence/homology60_v1"

OUT="$BASE/refine/$MODEL/species/rank_$RANK"
SWEEP="$BASE/sweep/$MODEL/species/metrics.json"

test ! -e "$OUT"

echo "===== ESM TREE SPECIES REFINEMENT ====="
echo "Model: $MODEL_ID | $MODEL"
echo "Candidate rank: $RANK"
echo "Feature set: $FEATURE_SET"
echo "Trees: $N_ESTIMATORS"

echo "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970bfcd081fd5931f766311d7cbb27db35  $DATASET" |
    sha256sum --check --strict

echo "70128feae8427451498ba12835879e73c1a72a5f2b30154a01d09711d52f1567  $EMBEDDINGS" |
    sha256sum --check --strict

"$PYTHON" -B -u \
    "src/sequence/hybrid/$SCRIPT" \
    --input "$DATASET" \
    --embeddings "$EMBEDDINGS" \
    --feature-set "$FEATURE_SET" \
    --context species \
    --mode refine \
    --candidate-rank "$RANK" \
    --n-estimators "$N_ESTIMATORS" \
    --n-jobs "$SLURM_CPUS_PER_TASK"

"$PYTHON" -B - "$OUT" "$SWEEP" "$MODEL_ID" "$RANK" <<'PY'
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

out = Path(sys.argv[1])
sweep_file = Path(sys.argv[2])
model_id = sys.argv[3]
rank = int(sys.argv[4])

r = json.loads(
    (out / "validation_summary.json").read_text()
)

sweep = json.loads(sweep_file.read_text())

ranked = sorted(
    sweep["parameter_search"],
    key=lambda row: row["mae"],
)

candidate = ranked[rank - 1]

assert r["model_id"] == model_id
assert r["candidate_rank"] == rank
assert r["context"] == "species"
assert r["mode"] == "refine"
assert r["train_observations"] == 27805
assert r["validation_observations"] == 3467
assert r["unique_fits"] == 5
assert r["num_seeds"] == 5
assert r["test_evaluated"] is False

assert r["input_sha256"] == sweep["input_sha256"]
assert r["embedding_sha256"] == sweep["embedding_sha256"]

for key, value in r["parameters"].items():
    assert value == candidate[key]

seeds = [42, 123, 456, 789, 2026]

assert r["seeds"] == seeds

assert {
    p.name for p in out.glob("seed_*.joblib")
} == {
    f"seed_{seed}.joblib" for seed in seeds
}

with (out / "validation_metrics_by_seed.csv").open() as f:
    rows = list(csv.DictReader(f))

assert len(rows) == 5
assert {int(x["seed"]) for x in rows} == set(seeds)

seed42 = next(
    x for x in rows if int(x["seed"]) == 42
)

assert math.isclose(
    float(seed42["mae"]),
    candidate["mae"],
    rel_tol=0,
    abs_tol=1e-6,
)

print("STAGE1_SEED42_REPRODUCIBILITY: PASS")

if model_id in ("S10", "S11"):
    assert r["kmer_size"] == 4
    assert r["kmer_components"] == 256

pred = pd.read_csv(
    out / "validation_deep_ensemble_predictions.csv"
)

assert len(pred) == 3467

matrix = pred[
    [f"prediction_seed_{seed}" for seed in seeds]
].to_numpy()

assert np.isfinite(matrix).all()

assert np.allclose(
    matrix.mean(axis=1),
    pred["prediction_mean"],
    rtol=1e-6,
    atol=1e-6,
)

print("Parameters:", r["parameters"])
print("Mean validation MAE:", r["mean_validation_mae"])
print("SD:", r["sd_validation_mae_across_seeds"])
print("Ensemble MAE:", r["ensemble_validation_metrics"]["mae"])

print("ESM_TREE_SPECIES_REFINE: PASS")
PY
