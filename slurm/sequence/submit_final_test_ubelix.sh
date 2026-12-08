#!/bin/bash
#SBATCH --job-name=final_test_h100
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/test_evaluation/%j.out
#SBATCH --error=logs/test_evaluation/%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
UV="/storage/homefs/dw18d007/conda-envs/research-project/bin/uv"

cd "$PROJECT_DIR"

mkdir -p logs/test_evaluation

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
echo "Starting FINAL held-out test evaluation"

"$UV" run --frozen python \
    src/evaluation/evaluate_test_set_final.py \
    --run-final-test \
    --device cuda \
    --esm-batch-size 32

echo
echo "Final held-out test evaluation finished"
