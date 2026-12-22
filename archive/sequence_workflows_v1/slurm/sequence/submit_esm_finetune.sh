#!/bin/bash

#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1

#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00

#SBATCH --output=logs/esm_finetune/%x_%j.out
#SBATCH --error=logs/esm_finetune/%x_%j.err


set -euo pipefail


# --------------------------------------------------
# Configuration
# --------------------------------------------------

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"

CONDA_ENV="/storage/homefs/dw18d007/conda-envs/research-project"

HF_CACHE="/storage/homefs/dw18d007/hf-cache"

CONTEXT="${1:-none}"


# --------------------------------------------------
# Validate context
# --------------------------------------------------

case "$CONTEXT" in
    none|gram|species)
        ;;
    *)
        echo "Invalid context: $CONTEXT"
        echo "Choose one of:"
        echo "  none"
        echo "  gram"
        echo "  species"
        exit 2
        ;;
esac


# --------------------------------------------------
# Environment
# --------------------------------------------------

cd "$PROJECT_DIR"

module load Anaconda3
eval "$(conda shell.bash hook)"

conda activate "$CONDA_ENV"

export HF_HOME="$HF_CACHE"
export PYTHONUNBUFFERED=1
export TOKENIZERS_PARALLELISM=false
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$HF_HOME"


# --------------------------------------------------
# Job information
# --------------------------------------------------

echo "========================================"
echo "ESM-2 fine-tuning"
echo "========================================"
echo "Date:        $(date)"
echo "Host:        $(hostname)"
echo "Job ID:      ${SLURM_JOB_ID:-N/A}"
echo "Context:     $CONTEXT"
echo "Project:     $PROJECT_DIR"
echo "Python:      $(which python)"
echo "Python ver.: $(python --version)"
echo "========================================"

nvidia-smi

echo
echo "Starting training..."
echo


# --------------------------------------------------
# Training
# --------------------------------------------------

python src/sequence/esm_finetune.py \
    --context "$CONTEXT" \
    --unfreeze-last-n-layers 4 \
    --attention-dimension 128 \
    --auxiliary-hidden-dimension 128 \
    --hidden-dimensions 512 256 \
    --dropout 0.2 \
    --esm-learning-rate 1e-5 \
    --head-learning-rate 3e-4 \
    --weight-decay 1e-4 \
    --batch-size 64 \
    --eval-batch-size 128 \
    --gradient-accumulation-steps 2 \
    --max-epochs 30 \
    --patience 5 \
    --gradient-clip 1.0


# --------------------------------------------------
# Finished
# --------------------------------------------------

echo
echo "========================================"
echo "Training finished successfully"
echo "Context: $CONTEXT"
echo "Date:    $(date)"
echo "========================================"
