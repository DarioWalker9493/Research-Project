#!/usr/bin/env bash
#SBATCH --job-name=bb_egnn
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:h100:1
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=logs/gnn/af3_backbone_egnn_%j.out
#SBATCH --error=logs/gnn/af3_backbone_egnn_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Please sbatch from Research-Project root}"
PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"
MODE="${1:-pilot}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS=1

printf 'Job %s | node %s | mode %s\n' "${SLURM_JOB_ID:-unknown}" "$(hostname)" "$MODE"
"$PYTHON" -u src/structure/tests/test_backbone_egnn.py
"$PYTHON" -c 'import torch; print("Torch",torch.__version__,"GPU",torch.cuda.get_device_name(0)); assert torch.cuda.is_available()'

case "$MODE" in
  pilot)
    for GRAPH_MODE in bond_only spatial; do
      "$PYTHON" -u src/structure/training/train_backbone_egnn.py \
        --device cuda --graph-mode "$GRAPH_MODE" --pilot \
        --epochs 3 --patience 3 --batch-size 8 \
        --width 64 --layers 2 --seeds 42 \
        --output "artifacts/gnn/af3_backbone/egnn/pilot_${GRAPH_MODE}"
    done
    ;;
  full_bond_only|full_spatial)
    GRAPH_MODE="${MODE#full_}"

    "$PYTHON" -u src/structure/training/train_backbone_egnn.py \
      --device cuda \
      --graph-mode "$GRAPH_MODE" \
      --epochs 100 \
      --patience 12 \
      --batch-size 32 \
      --width 128 \
      --layers 3 \
      --dropout 0.15 \
      --coord-step 0.25 \
      --lr 0.001 \
      --weight-decay 0.0001 \
      --seeds 42 123 456 789 2026 \
      --output "artifacts/gnn/af3_backbone/egnn/${GRAPH_MODE}_v1"
    ;;
  *)
    echo 'Usage: sbatch submit_af3_backbone_egnn.sh pilot|full_bond_only|full_spatial' >&2
    exit 2
    ;;
esac

echo "===== AF3 BACKBONE EGNN ${MODE} COMPLETED ====="
