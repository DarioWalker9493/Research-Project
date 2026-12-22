#!/usr/bin/env bash
#SBATCH --job-name=xtb_egnn
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:h100:1
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=logs/gnn/xtb_all_atom_egnn_%j.out
#SBATCH --error=logs/gnn/xtb_all_atom_egnn_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:?Submit from repository root}"

PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"

MODE="${1:?Specify pilot_bond_only, pilot_spatial, full_bond_only or full_spatial}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS=1

echo "===== XTB ALL-ATOM EGNN ====="
echo "Job: ${SLURM_JOB_ID}"
echo "Mode: ${MODE}"
echo "Host: $(hostname)"

# Mandatory graph production release gate.

"$PYTHON" - <<'PY'
import json
from pathlib import Path

path = Path(
    "artifacts/gnn/xtb_all_atom/graphs_v1/summary.json"
)

summary = json.loads(path.read_text())

assert summary["production_ready"] is True
assert summary["successful_graphs"] == 8982

print("GRAPH RELEASE PASS")
PY

"$PYTHON" -u src/structure/tests/test_xtb_all_atom_egnn.py

"$PYTHON" -c '
import torch
assert torch.cuda.is_available()
print("Torch:", torch.__version__)
print("GPU:", torch.cuda.get_device_name(0))
'

case "$MODE" in

    pilot_bond_only|pilot_spatial)

        GRAPH_MODE="${MODE#pilot_}"

        "$PYTHON" -u src/structure/training/train_xtb_all_atom_egnn.py \
            --device cuda \
            --graph-mode "$GRAPH_MODE" \
            --pilot \
            --epochs 3 \
            --patience 3 \
            --batch-size 8 \
            --width 128 \
            --layers 3 \
            --dropout 0.15 \
            --coord-step 0.25 \
            --lr 0.001 \
            --weight-decay 0.0001 \
            --seeds 42 \
            --output "artifacts/gnn/xtb_all_atom/egnn/pilot_${GRAPH_MODE}_v1"
        ;;

    full_bond_only|full_spatial)

        GRAPH_MODE="${MODE#full_}"

        "$PYTHON" -u src/structure/training/train_xtb_all_atom_egnn.py \
            --device cuda \
            --graph-mode "$GRAPH_MODE" \
            --epochs 100 \
            --patience 12 \
            --batch-size 8 \
            --width 128 \
            --layers 3 \
            --dropout 0.15 \
            --coord-step 0.25 \
            --lr 0.001 \
            --weight-decay 0.0001 \
            --seeds 42 123 456 789 2026 \
            --output "artifacts/gnn/xtb_all_atom/egnn/${GRAPH_MODE}_v1"
        ;;

    *)

        echo "Unsupported mode: ${MODE}" >&2
        exit 2
        ;;

esac

echo "===== XTB ALL-ATOM EGNN COMPLETE ====="
