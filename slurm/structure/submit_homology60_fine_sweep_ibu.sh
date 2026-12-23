#!/bin/bash

#SBATCH --job-name=h60_fine
#SBATCH --partition=pgpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=0-143%6
#SBATCH --output=logs/gnn/homology60_fine_ibu_%A_%a.out
#SBATCH --error=logs/gnn/homology60_fine_ibu_%A_%a.err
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

NAMES=(
    sequence_edge_gnn
    af3_ca_gnn
    af3_ca_egnn
    af3_backbone_gnn
    af3_backbone_egnn
    xtb_all_atom_egnn
)

SCRIPTS=(
    train_ca_gnn.py
    train_ca_gnn.py
    train_ca_egnn.py
    train_backbone_gnn.py
    train_backbone_egnn.py
    train_xtb_all_atom_egnn.py
)

MODES=(
    sequence_only
    spatial
    spatial
    spatial
    spatial
    spatial
)

BATCHES=(128 128 128 64 32 8)

TASK="${SLURM_ARRAY_TASK_ID}"

I=$((TASK % 6))
C=$((TASK / 6 + 1))

GRID="slurm/structure/homology60_fine_grid.tsv"

echo "42f65d3ad5ed226acf9da9be2d6872808b8e1446ebef9199876f9169b34cbbfc  $GRID" |
    sha256sum --check --strict

read -r ROW_TASK GRID_MODEL CONFIG ANCHOR ANCHOR_MAE WIDTH LAYERS DROPOUT LR WD < <(
    sed -n "$((TASK + 2))p" "$GRID"
)

test "$ROW_TASK" = "$TASK"
test "$GRID_MODEL" = "${NAMES[$I]}"
test "$CONFIG" = "$(printf 'F%03d' "$C")"

OUT="artifacts/gnn/homology60_v1/sweep/fine/${NAMES[$I]}/$CONFIG"

test ! -e "$OUT"

echo "===== HOMOLOGY60 FINE GRID SEARCH ====="
echo "Model: ${NAMES[$I]}"
echo "Graph mode: ${MODES[$I]}"
echo "Commit: $(git rev-parse HEAD)"
echo "Output: $OUT"
echo "Seed: 42"
echo "Configuration: $CONFIG"
echo "Coarse anchor: $ANCHOR"
echo "Coarse anchor MAE: $ANCHOR_MAE"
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
    --seeds 42 \
    --output "$OUT"

"$PYTHON" -B - "$OUT" <<'PY'
import csv
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])

summary = json.loads(
    (out / "validation_summary.json").read_text()
)

assert summary["num_seeds"] == 1
assert summary["train_observations"] == 27805
assert summary["validation_observations"] == 3467
assert summary["pilot"] is False
assert summary["test_evaluated"] is False

with (out / "validation_metrics_by_seed.csv").open() as f:
    rows = list(csv.DictReader(f))

assert len(rows) == 1
assert {int(r["seed"]) for r in rows} == {42}

import math

assert math.isfinite(float(rows[0]["mae"]))

assert math.isclose(
    float(rows[0]["mae"]),
    summary["mean_validation_mae"],
    rel_tol=0,
    abs_tol=1e-8,
)

print("SINGLE_SEED_VALIDATION: PASS")
print("HOMOLOGY60_FINE_SWEEP: PASS")
PY
