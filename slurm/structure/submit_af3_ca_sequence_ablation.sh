#!/usr/bin/env bash
#SBATCH --job-name=af3_ca_1d
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/gnn/af3_ca_1d_%j.out
#SBATCH --error=logs/gnn/af3_ca_1d_%j.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:?Submit from project root}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS=1

PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"

"$PYTHON" src/structure/training/train_ca_gnn.py \
    --device cuda \
    --graph-mode sequence_only \
    --epochs 100 \
    --patience 12 \
    --batch-size 128 \
    --seeds 42 123 456 789 2026 \
    --output artifacts/gnn/af3_ca/sequence_only_v1
