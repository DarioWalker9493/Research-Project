#!/bin/bash

#SBATCH --job-name=h60_esm_kmer_xgb
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-2%2
#SBATCH --output=logs/sequence/h60_esm_kmer_xgb_%A_%a.out
#SBATCH --error=logs/sequence/h60_esm_kmer_xgb_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

PYTHON=".venv/bin/python"

CONTEXTS=(none gram species)
CONTEXT="${CONTEXTS[$SLURM_ARRAY_TASK_ID]}"

DATASET="dataset/split/homology_split/mic_observations.csv"
EMBEDDINGS="artifacts/embeddings/esm2_t30_150M_mean.npz"

OUT="artifacts/sequence/homology60_v1/standard/esm_kmer_xgb/$CONTEXT"

test ! -e "$OUT"

echo "===== S11 STANDARD ESM KMER XGBOOST ====="
echo "Context: $CONTEXT"

echo "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970bfcd081fd5931f766311d7cbb27db35  $DATASET" |
    sha256sum --check --strict

echo "70128feae8427451498ba12835879e73c1a72a5f2b30154a01d09711d52f1567  $EMBEDDINGS" |
    sha256sum --check --strict

"$PYTHON" -B -u \
    src/sequence/hybrid/hybrid_esm_xgboost.py \
    --input "$DATASET" \
    --embeddings "$EMBEDDINGS" \
    --feature-set esm_kmer \
    --context "$CONTEXT" \
    --mode standard \
    --n-estimators 500 \
    --n-jobs "$SLURM_CPUS_PER_TASK"

"$PYTHON" -B - "$OUT" <<'PY'
import csv
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])

r = json.loads(
    (out / "validation_summary.json").read_text()
)

assert r["model_id"] == "S11"
assert r["feature_set"] == "esm_kmer"
assert r["kmer_size"] == 4
assert r["kmer_components"] == 256
assert r["unique_fits"] == 5
assert r["num_seeds"] == 5
assert r["train_observations"] == 27805
assert r["validation_observations"] == 3467
assert r["embedding_dimension"] == 640
assert r["test_evaluated"] is False

assert len(list(out.glob("seed_*.joblib"))) == 5

with (out / "validation_metrics_by_seed.csv").open() as f:
    rows = list(csv.DictReader(f))

assert len(rows) == 5
assert {int(row["seed"]) for row in rows} == {
    42, 123, 456, 789, 2026
}

print("ESM_KMER_XGBOOST_STANDARD: PASS")
PY
