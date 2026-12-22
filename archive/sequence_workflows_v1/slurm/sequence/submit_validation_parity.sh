#!/bin/bash
#SBATCH --job-name=validation_parity
#SBATCH --partition=pibu_el8
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/validation_parity/%j.out
#SBATCH --error=logs/validation_parity/%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

mkdir -p logs/validation_parity

UV="/data/users/dwalker/conda-envs/research-project/bin/uv"

echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"
echo "Starting validation parity check"

"$UV" run --frozen python \
    src/evaluation/evaluate_test_set_final.py \
    --validation-parity-only \
    --device cpu

echo "Validation parity job finished"
