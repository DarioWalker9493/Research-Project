#!/bin/bash
#SBATCH --job-name=val_parity_h100
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/validation_parity/%j.out
#SBATCH --error=logs/validation_parity/%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
UV="/storage/homefs/dw18d007/conda-envs/research-project/bin/uv"

cd "$PROJECT_DIR"

mkdir -p logs/validation_parity

echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"
echo

echo "GPU information:"
nvidia-smi
echo

echo "Runtime:"
"$UV" run --frozen python - <<'PY'
import torch
import transformers

print("torch:", torch.__version__)
print("transformers:", transformers.__version__)
print("torch CUDA:", torch.version.cuda)
print("cuDNN:", torch.backends.cudnn.version())
print("CUDA available:", torch.cuda.is_available())
print("GPU:", torch.cuda.get_device_name(0) if torch.cuda.is_available() else "none")
PY

echo
echo "Starting H100 validation parity check"

"$UV" run --frozen python \
    src/evaluation/evaluate_test_set_final.py \
    --validation-parity-only \
    --device cuda \
    --esm-batch-size 32

echo "Validation parity job finished"
