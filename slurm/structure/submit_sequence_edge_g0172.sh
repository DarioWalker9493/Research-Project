#!/usr/bin/env bash
#SBATCH --job-name=seq_edge_g0172
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/gnn/seq_edge_g0172_%j.out
#SBATCH --error=logs/gnn/seq_edge_g0172_%j.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:?Submit from project root}"

PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS=1

echo "===== SEQUENCE-EDGE GNN / G0172 CONTROL ====="
echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"

nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

"$PYTHON" -u src/structure/training/train_ca_gnn.py \
    --device cuda \
    --graph-mode sequence_only \
    --epochs 220 \
    --patience 25 \
    --width 256 \
    --layers 4 \
    --batch-size 64 \
    --dropout 0.2525 \
    --lr 0.000518777 \
    --weight-decay 0.0028468801 \
    --seeds 42 123 456 789 2026 \
    --output artifacts/gnn/af3_ca/sequence_edge_g0172

echo "===== FINISHED SUCCESSFULLY ====="
