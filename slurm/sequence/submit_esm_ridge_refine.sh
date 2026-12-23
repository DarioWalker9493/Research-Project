#!/bin/bash

#SBATCH --job-name=h60_esm_ridge_refine
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --array=0-2
#SBATCH --output=logs/sequence/h60_esm_ridge_refine_%A_%a.out
#SBATCH --error=logs/sequence/h60_esm_ridge_refine_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=4
export MKL_NUM_THREADS=4
export PYTHONDONTWRITEBYTECODE=1

PYTHON=".venv/bin/python"

CONTEXTS=(none gram species)
CONTEXT="${CONTEXTS[$SLURM_ARRAY_TASK_ID]}"

DATASET="dataset/split/homology_split/mic_observations.csv"
EMBEDDINGS="artifacts/embeddings/esm2_t30_150M_mean.npz"

OUT="artifacts/sequence/homology60_v1/refine/esm_ridge/$CONTEXT"

test ! -e "$OUT"

echo "===== S5 ESM RIDGE ALPHA REFINEMENT ====="
echo "Context: $CONTEXT"
echo "Alpha refinement: 300 to 1000000"

echo "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970bfcd081fd5931f766311d7cbb27db35  $DATASET" |
    sha256sum --check --strict

echo "70128feae8427451498ba12835879e73c1a72a5f2b30154a01d09711d52f1567  $EMBEDDINGS" |
    sha256sum --check --strict

"$PYTHON" -B -u \
    src/sequence/esm/esm_ridge.py \
    --input "$DATASET" \
    --embeddings "$EMBEDDINGS" \
    --context "$CONTEXT" \
    --mode refine

"$PYTHON" -B - "$OUT" <<'PY'
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])

r = json.loads(
    (out / "validation_summary.json").read_text()
)

assert r["model_id"] == "S5"
m = json.loads((out / "metrics.json").read_text())
rows = m["alpha_search"]
assert len(rows) == 10
assert {x["alpha"] for x in rows} == {
    300.0, 1000.0, 2000.0, 3000.0, 5000.0,
    10000.0, 30000.0, 100000.0, 300000.0, 1000000.0
}
assert abs(
    min(x["mae"] for x in rows) - r["mean_validation_mae"]
) < 1e-8
assert r["unique_fits"] == 1
assert r["total_model_fits"] == 10
assert r["train_observations"] == 27805
assert r["validation_observations"] == 3467
assert r["embedding_dimension"] == 640
assert r["test_evaluated"] is False
assert r["sd_validation_mae_across_seeds"] == 0.0

print("ESM_RIDGE_REFINE: PASS")
PY
