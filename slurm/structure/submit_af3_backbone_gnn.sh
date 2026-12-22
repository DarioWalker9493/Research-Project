#!/usr/bin/env bash
#SBATCH --job-name=bb_contact_gnn
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=logs/gnn/af3_backbone_contact_%j.out
#SBATCH --error=logs/gnn/af3_backbone_contact_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch


set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from Research-Project root}"
PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"
MODE="${1:-pilot}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS=1

printf 'Job %s | host %s | mode %s\n' "${SLURM_JOB_ID:-unknown}" "$(hostname)" "$MODE"
"$PYTHON" -c 'import torch; print("torch:",torch.__version__,"CUDA:",torch.cuda.is_available()); assert torch.cuda.is_available()'
"$PYTHON" -u src/structure/tests/test_backbone_gnn.py

case "$MODE" in
  pilot)
    for GRAPH_MODE in bond_only spatial; do
      "$PYTHON" -u src/structure/training/train_backbone_gnn.py \
        --graph-mode "$GRAPH_MODE" --device cuda \
        --pilot --epochs 3 --patience 3 --batch-size 32 \
        --width 128 --layers 3 --seeds 42 \
        --output "artifacts/gnn/af3_backbone/contact_gnn/pilot_${GRAPH_MODE}"
    done
    ;;
  full_bond_only|full_spatial)
    GRAPH_MODE="${MODE#full_}"
    "$PYTHON" -u src/structure/training/train_backbone_gnn.py \
      --graph-mode "$GRAPH_MODE" --device cuda \
      --epochs 100 --patience 12 --batch-size 64 \
      --width 128 --layers 3 --seeds 42 123 456 789 2026 \
      --output "artifacts/gnn/af3_backbone/contact_gnn/${GRAPH_MODE}_v1"
    ;;
  *)
    echo "Usage: sbatch slurm/structure/submit_af3_backbone_gnn.sh {pilot|full_bond_only|full_spatial}" >&2
    exit 2
    ;;
esac

echo '===== BACKBONE CONTACT GNN FINISHED ====='
