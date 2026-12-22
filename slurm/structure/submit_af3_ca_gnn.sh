#!/usr/bin/env bash
#SBATCH --job-name=af3_ca_gnn
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/gnn/af3_ca_%j.out
#SBATCH --error=logs/gnn/af3_ca_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:?Submit from project root}"

PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"
MODE="${1:-pilot}"

if [[ ! -x "$PYTHON" ]]; then
    echo "Python not found: $PYTHON" >&2
    exit 1
fi

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS=1

echo "===== JOB INFORMATION ====="
echo "Job ID: ${SLURM_JOB_ID:-unknown}"
echo "Mode: $MODE"
echo "Node: $(hostname)"

echo
echo "===== ENVIRONMENT ====="
"$PYTHON" --version
nvidia-smi --query-gpu=name,memory.total,driver_version \
    --format=csv,noheader

"$PYTHON" -c '
import torch
print("PyTorch:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
assert torch.cuda.is_available()
'

echo
echo "===== TRAINING ====="

case "$MODE" in

    benchmark)
      "$PYTHON" src/structure/training/train_ca_gnn.py \
        --device cuda --epochs 15 --patience 8 \
        --batch-size 128 --seeds 42 \
        --output artifacts/gnn/af3_ca/full_benchmark_seed_42
      ;;
    pilot)
        "$PYTHON" src/structure/training/train_ca_gnn.py \
            --pilot \
            --device cuda \
            --epochs 3 \
            --patience 3 \
            --batch-size 64 \
            --seeds 42 \
            --output artifacts/gnn/af3_ca/pilot_h100
        ;;

    full)
        "$PYTHON" src/structure/training/train_ca_gnn.py \
            --device cuda \
            --epochs 100 \
            --patience 12 \
            --batch-size 128 \
            --seeds 42 123 456 789 2026 \
            --output artifacts/gnn/af3_ca/spatial_v1
        ;;

    *)
        echo "Usage: pilot | full" >&2
        exit 2
        ;;

esac

echo
echo "===== FINISHED SUCCESSFULLY ====="