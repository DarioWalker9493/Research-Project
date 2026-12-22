#!/bin/bash

#SBATCH --job-name=h60_standard
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:h100:1
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --array=0-5%6
#SBATCH --output=logs/gnn/homology60_standard_%A_%a.out
#SBATCH --error=logs/gnn/homology60_standard_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd "$SLURM_SUBMIT_DIR"

PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"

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

I="${SLURM_ARRAY_TASK_ID}"

OUT="artifacts/gnn/homology60_v1/standard/${NAMES[$I]}/job_${SLURM_ARRAY_JOB_ID}"

test ! -e "$OUT"

echo "===== HOMOLOGY60 STANDARD TRAINING ====="
echo "Model: ${NAMES[$I]}"
echo "Graph mode: ${MODES[$I]}"
echo "Commit: $(git rev-parse HEAD)"
echo "Output: $OUT"
echo "Seeds: 42 123 456 789 2026"

sha256sum "$LABELS"

nvidia-smi --query-gpu=name,memory.total --format=csv

"$PYTHON" -B -u \
    "src/structure/training/${SCRIPTS[$I]}" \
    --labels "$LABELS" \
    --graph-mode "${MODES[$I]}" \
    --device cuda \
    --epochs 100 \
    --patience 12 \
    --batch-size "${BATCHES[$I]}" \
    --width 128 \
    --layers 3 \
    --dropout 0.15 \
    --lr 0.001 \
    --weight-decay 0.0001 \
    --seeds 42 123 456 789 2026 \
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

assert summary["num_seeds"] == 5
assert summary["train_observations"] == 27805
assert summary["validation_observations"] == 3467
assert summary["pilot"] is False
assert summary["test_evaluated"] is False

with (out / "validation_metrics_by_seed.csv").open() as f:
    rows = list(csv.DictReader(f))

assert len(rows) == 5
assert {int(r["seed"]) for r in rows} == {
    42, 123, 456, 789, 2026
}

print("FIVE_SEED_VALIDATION: PASS")
print("HOMOLOGY60_STANDARD: PASS")
PY
