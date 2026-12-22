#!/usr/bin/env bash
#SBATCH --job-name=seq_edge_sweep
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/gnn/seq_edge_sweep_%j.out
#SBATCH --error=logs/gnn/seq_edge_sweep_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:?Submit from project root}"

PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS=1

echo "===== SEQUENCE-EDGE GNN OVERNIGHT SWEEP ====="
echo "Job: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"

nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

"$PYTHON" -u src/structure/training/sweep_ca_gnn.py \
    --device cuda \
    --graph-mode sequence_only \
    --global-trials 200 \
    --local-trials 120 \
    --top-k 10 \
    --screen-epochs 120 \
    --screen-patience 16 \
    --final-epochs 220 \
    --final-patience 25 \
    --search-hours 8.0 \
    --total-hours 11.65 \
    --output artifacts/gnn/af3_ca/sequence_edge_sweep_v2

echo "===== SWEEP FINISHED ====="
