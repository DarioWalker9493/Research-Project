#!/bin/bash

#SBATCH --job-name=h60_xtb_gnn_refine
#SBATCH --partition=pgpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=0-2%3
#SBATCH --output=logs/gnn/homology60_xtb_gnn_refine_ibu_%A_%a.out
#SBATCH --error=logs/gnn/homology60_xtb_gnn_refine_ibu_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd "$SLURM_SUBMIT_DIR"

PYTHON=".venv/bin/python"

export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

LABELS="dataset/split/homology_split/mic_observations.csv"

NAMES=(xtb_all_atom_gnn)

SCRIPTS=(train_xtb_all_atom_gnn.py)

MODES=(spatial)

BATCHES=(8)

TASK="${SLURM_ARRAY_TASK_ID}"

I=0
EXPECTED_RANK=$((TASK + 1))

GRID="slurm/structure/homology60_xtb_gnn_refine_grid.tsv"

echo "3d44b43994e5bb767327e545fd46602306868aace91b33795ba34382deb2d141  $GRID" |
    sha256sum --check --strict

read -r ROW_TASK GRID_MODEL RANK CONFIG STAGE SEED42_MAE SOURCE SOURCE_CONFIG_SHA SOURCE_METRICS_SHA SOURCE_PRED_SHA WIDTH LAYERS DROPOUT LR WD < <(
    sed -n "$((TASK + 2))p" "$GRID"
)

test "$ROW_TASK" = "$TASK"
test "$GRID_MODEL" = "${NAMES[$I]}"
test "$RANK" = "$EXPECTED_RANK"

printf '%s  %s\n' \
    "$SOURCE_CONFIG_SHA" "$SOURCE/run_config.json" \
    "$SOURCE_METRICS_SHA" "$SOURCE/validation_metrics_by_seed.csv" \
    "$SOURCE_PRED_SHA" "$SOURCE/validation_predictions_seed_42.csv" |
    sha256sum --check --strict

test -s "$SOURCE/seed_42.pt"

OUT="artifacts/gnn/homology60_v1/refine/${NAMES[$I]}/$CONFIG/additional_seeds"

test ! -e "$OUT"

echo "===== HOMOLOGY60 XTB GNN FIVE-SEED REFINEMENT ====="
echo "Model: ${NAMES[$I]}"
echo "Graph mode: ${MODES[$I]}"
echo "Commit: $(git rev-parse HEAD)"
echo "Output: $OUT"
echo "Existing seed: 42"
echo "New seeds: 123 456 789 2026"
echo "Candidate rank: $RANK"
echo "Configuration: $CONFIG"
echo "Source: $SOURCE"
echo "Seed-42 MAE: $SEED42_MAE"
echo "Width: $WIDTH"
echo "Layers: $LAYERS"
echo "Dropout: $DROPOUT"
echo "Learning rate: $LR"
echo "Weight decay: $WD"

echo "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970bfcd081fd5931f766311d7cbb27db35  $LABELS" |
    sha256sum --check --strict

nvidia-smi --query-gpu=name,memory.total --format=csv

"$PYTHON" -B -u \
    "src/structure/training/${SCRIPTS[$I]}" \
    --labels "$LABELS" \
    --graph-mode "${MODES[$I]}" \
    --device cuda \
    --epochs 100 \
    --patience 12 \
    --batch-size "${BATCHES[$I]}" \
    --width "$WIDTH" \
    --layers "$LAYERS" \
    --dropout "$DROPOUT" \
    --lr "$LR" \
    --weight-decay "$WD" \
    --seeds 123 456 789 2026 \
    --output "$OUT"


"$PYTHON" -B - "$OUT" "$SOURCE" <<'PYQC'
import csv
import json
import math
import sys
from pathlib import Path

out = Path(sys.argv[1])
source = Path(sys.argv[2])

summary = json.loads(
    (out / "validation_summary.json").read_text()
)

run = json.loads(
    (out / "run_config.json").read_text()
)

reference = json.loads(
    (source / "run_config.json").read_text()
)

seeds = {123, 456, 789, 2026}

assert run["architecture"] == "xTB-AllAtom-GNN-v1"
assert reference["architecture"] == "xTB-AllAtom-GNN-v1"

assert summary["num_seeds"] == 4
assert summary["train_observations"] == 27805
assert summary["validation_observations"] == 3467
assert summary["pilot"] is False
assert summary["test_evaluated"] is False

assert set(run["seeds"]) == seeds
assert set(reference["seeds"]) == {42}

for key in (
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
):
    assert run[key] == reference[key], key

with (out / "validation_metrics_by_seed.csv").open() as f:
    rows = list(csv.DictReader(f))

assert len(rows) == 4
assert {int(row["seed"]) for row in rows} == seeds

for row in rows:

    seed = int(row["seed"])

    for key in ("mae", "rmse", "r2", "spearman"):
        assert math.isfinite(float(row[key]))

    checkpoint = out / f"seed_{seed}.pt"

    assert checkpoint.is_file()
    assert checkpoint.stat().st_size > 0

    path = out / f"validation_predictions_seed_{seed}.csv"

    with path.open() as f:
        predictions = list(csv.DictReader(f))

    assert len(predictions) == 3467

    assert all(
        math.isfinite(float(r["prediction"]))
        for r in predictions
    )

assert math.isclose(
    sum(float(r["mae"]) for r in rows) / 4,
    summary["mean_validation_mae"],
    rel_tol=0,
    abs_tol=1e-8,
)

print("ADDITIONAL_FOUR_SEEDS: PASS")
print("SEED42_CONFIGURATION_PARITY: PASS")
print("TEST_NOT_EVALUATED: PASS")
print("HOMOLOGY60_XTB_GNN_REFINE: PASS")
PYQC
