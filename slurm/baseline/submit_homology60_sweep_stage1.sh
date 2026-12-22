#!/bin/bash

#SBATCH --job-name=h60_base_sweep
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-11%6
#SBATCH --output=logs/baseline/h60_base_sweep_%A_%a.out
#SBATCH --error=logs/baseline/h60_base_sweep_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

PYTHON=".venv/bin/python"

MODELS=(ridge kmer random_forest xgboost)
CONTEXTS=(none gram species)

TASK="${SLURM_ARRAY_TASK_ID}"

MODEL="${MODELS[$((TASK / 3))]}"
CONTEXT="${CONTEXTS[$((TASK % 3))]}"

DATASET="dataset/split/homology_split/mic_observations.csv"

OUT="artifacts/baseline/homology60_v1/sweep/$MODEL/$CONTEXT"

test ! -e "$OUT"

echo "===== HOMOLOGY60 BASELINE SWEEP STAGE 1 ====="
echo "Model: $MODEL"
echo "Context: $CONTEXT"
echo "Output: $OUT"
echo "Commit: $(git rev-parse HEAD)"

echo "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970bfcd081fd5931f766311d7cbb27db35  $DATASET" |
    sha256sum --check --strict

CMD=(
    "$PYTHON"
    -B
    -u
    "src/baseline/baseline_${MODEL}.py"
    --input "$DATASET"
    --context "$CONTEXT"
    --mode sweep
)

case "$MODEL" in

    ridge|kmer)
        export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
        export MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
        ;;

    random_forest)
        CMD+=(
            --n-estimators 300
            --n-jobs "$SLURM_CPUS_PER_TASK"
        )
        ;;

    xgboost)
        CMD+=(
            --n-estimators 500
            --n-jobs "$SLURM_CPUS_PER_TASK"
        )
        ;;
esac

"${CMD[@]}"

"$PYTHON" -B - "$MODEL" "$OUT" <<'PY'
import json
import math
import sys
from pathlib import Path

model = sys.argv[1]
out = Path(sys.argv[2])

r = json.loads(
    (out / "metrics.json").read_text()
)

search_keys = {
    "ridge": "alpha_search",
    "kmer": "search_results",
    "random_forest": "parameter_search",
    "xgboost": "parameter_search",
}

expected_fits = {
    "ridge": 6,
    "kmer": 16,
    "random_forest": 6,
    "xgboost": 6,
}

rows = r[search_keys[model]]

assert len(rows) == expected_fits[model]
assert r["metrics"]["train"]["n"] == 27805
assert r["metrics"]["validation"]["n"] == 3467
assert "test" not in r["metrics"]

for row in rows:
    assert row["n"] == 3467
    assert math.isfinite(row["mae"])

if model in ("random_forest", "xgboost"):
    assert r["random_state"] == 42

best_mae = min(row["mae"] for row in rows)

assert math.isclose(
    best_mae,
    r["metrics"]["validation"]["mae"],
    abs_tol=1e-10,
)

print("\n===== SWEEP QC =====")

print("Configurations:", len(rows))
print("Best validation MAE:", best_mae)
print("Test evaluated: False")
print("BASELINE_SWEEP_STAGE1: PASS")
PY

