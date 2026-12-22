#!/bin/bash

#SBATCH --job-name=h60_base_refine
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-23%8
#SBATCH --output=logs/baseline/h60_base_refine_%A_%a.out
#SBATCH --error=logs/baseline/h60_base_refine_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

PYTHON=".venv/bin/python"

CONTEXTS=(none gram species)
TASK="${SLURM_ARRAY_TASK_ID}"

EXTRA=()

if (( TASK < 6 )); then

    MODELS=(ridge kmer)

    MODEL="${MODELS[$((TASK / 3))]}"
    CONTEXT="${CONTEXTS[$((TASK % 3))]}"

    export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
    export MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"

    OUT="artifacts/baseline/homology60_v1/refine/$MODEL/$CONTEXT"

else

    MODELS=(random_forest xgboost)
    I=$((TASK - 6))

    MODEL="${MODELS[$((I / 9))]}"
    CONTEXT="${CONTEXTS[$(((I % 9) / 3))]}"
    RANK=$((I % 3 + 1))

    if [[ "$MODEL" == "random_forest" ]]; then
        TREES=300
    else
        TREES=500
    fi

    EXTRA=(
        --candidate-rank "$RANK"
        --n-estimators "$TREES"
        --n-jobs "$SLURM_CPUS_PER_TASK"
    )

    OUT="artifacts/baseline/homology60_v1/refine/$MODEL/$CONTEXT/rank_$RANK"

fi

test ! -e "$OUT"

DATASET="dataset/split/homology_split/mic_observations.csv"

echo "===== HOMOLOGY60 BASELINE REFINEMENT ====="
echo "Model: $MODEL"
echo "Context: $CONTEXT"
echo "Output: $OUT"
echo "Commit: $(git rev-parse HEAD)"

echo "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970bfcd081fd5931f766311d7cbb27db35  $DATASET" |
    sha256sum --check --strict

"$PYTHON" -B -u \
    "src/baseline/baseline_${MODEL}.py" \
    --input "$DATASET" \
    --context "$CONTEXT" \
    --mode refine \
    "${EXTRA[@]}"

"$PYTHON" -B - "$MODEL" "$OUT" <<'PY'
import csv
import json
import math
import sys
from pathlib import Path

model = sys.argv[1]
out = Path(sys.argv[2])

r = json.loads(
    (out / "validation_summary.json").read_text()
)

assert r["mode"] == "refine"
assert r["train_observations"] == 27805
assert r["validation_observations"] == 3467
assert r["test_evaluated"] is False

if model in ("ridge", "kmer"):

    expected = {
        "ridge": 3,
        "kmer": 16,
    }

    assert r["deterministic"] is True
    assert r["total_model_fits"] == expected[model]

else:

    assert r["num_seeds"] == 5
    assert r["unique_fits"] == 5
    assert len(list(out.glob("seed_*.joblib"))) == 5

    with (out / "validation_metrics_by_seed.csv").open() as f:
        rows = list(csv.DictReader(f))

    assert len(rows) == 5

    assert {int(row["seed"]) for row in rows} == {
        42, 123, 456, 789, 2026
    }

    seed42 = next(
        row for row in rows
        if int(row["seed"]) == 42
    )

    assert math.isclose(
        float(seed42["mae"]),
        r["stage1_validation_mae"],
        rel_tol=0.0,
        abs_tol=1e-5,
    ), "Seed 42 did not reproduce stage-1 MAE."

    print("STAGE1_SEED42_REPRODUCIBILITY: PASS")

print("Mean validation MAE:", r["mean_validation_mae"])
print("SD:", r["sd_validation_mae_across_seeds"])
print("BASELINE_REFINE: PASS")
PY

