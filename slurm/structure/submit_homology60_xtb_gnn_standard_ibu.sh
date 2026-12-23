#!/bin/bash

#SBATCH --job-name=h60_xtb_gnn_std
#SBATCH --partition=pgpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --mem=32G
#SBATCH --time=18:00:00
#SBATCH --array=0
#SBATCH --output=logs/gnn/homology60_xtb_gnn_standard_ibu_%A_%a.out
#SBATCH --error=logs/gnn/homology60_xtb_gnn_standard_ibu_%A_%a.err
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

I=0

OUT="artifacts/gnn/homology60_v1/standard/${NAMES[$I]}/ibu_job_${SLURM_ARRAY_JOB_ID}"

test ! -e "$OUT"

echo "===== HOMOLOGY60 XTB ALL-ATOM GNN STANDARD ====="
echo "Model: ${NAMES[$I]}"
echo "Graph mode: ${MODES[$I]}"
echo "Commit: $(git rev-parse HEAD)"
echo "Output: $OUT"
echo "Seeds: 42 123 456 789 2026"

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

run = json.loads(
    (out / "run_config.json").read_text()
)

assert run["architecture"] == "xTB-AllAtom-GNN-v1"

assert run["graph_sha256"] == (
    "46ee9bbe0e083d6061e3a70e81940849fb800a15b34a95c41758ec0ae61b136d"
)

assert run["labels_sha256"] == (
    "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970bfcd081fd5931f766311d7cbb27db35"
)

assert run["graph_mode"] == "spatial"
assert run["batch_size"] == 8
assert run["test_evaluated"] is False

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
print("HOMOLOGY60_XTB_GNN_STANDARD: PASS")
PY
