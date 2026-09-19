#!/bin/bash
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=logs/alphafold3/%x_%j.out
#SBATCH --error=logs/alphafold3/%x_%j.err

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
AF3_ROOT="/storage/homefs/dw18d007/alphafold3"
CONTAINER="/storage/software/singularity/containers/alphafold3.sif"

if [[ $# -ne 1 ]]; then
    echo "Usage:"
    echo "  sbatch $0 <input.json>"
    echo
    echo "Example:"
    echo "  sbatch $0 DBAASPS_21757.json"
    exit 1
fi

INPUT_JSON="$(basename "$1")"
INPUT_PATH="${AF3_ROOT}/input/${INPUT_JSON}"

if [[ ! -f "$INPUT_PATH" ]]; then
    echo "ERROR: AlphaFold 3 input not found:"
    echo "  ${INPUT_PATH}"
    exit 1
fi

cd "$PROJECT_DIR"

mkdir -p \
    logs/alphafold3 \
    "${AF3_ROOT}/output" \
    "${AF3_ROOT}/jax_cache"

echo "============================================================"
echo "AlphaFold 3 AMP pilot"
echo "============================================================"
echo "Date:        $(date)"
echo "Host:        $(hostname)"
echo "Job ID:      ${SLURM_JOB_ID}"
echo "Input JSON:  ${INPUT_JSON}"
echo "CPUs:        ${SLURM_CPUS_PER_TASK}"
echo "GPU:"
nvidia-smi \
    --query-gpu=name,memory.total \
    --format=csv,noheader
echo "============================================================"
echo

module load CUDA/12.6

apptainer exec \
    --nv \
    --bind "${AF3_ROOT}/input:/root/af_input" \
    --bind "${AF3_ROOT}/output:/root/af_output" \
    --bind "${AF3_ROOT}/model_parameters:/root/models" \
    --bind "${AF3_ROOT}/databases:/root/public_databases" \
    --bind "${AF3_ROOT}/jax_cache:/root/jax_cache" \
    "${CONTAINER}" \
    python /app/alphafold/run_alphafold.py \
        --json_path="/root/af_input/${INPUT_JSON}" \
        --model_dir=/root/models \
        --db_dir=/root/public_databases \
        --output_dir=/root/af_output \
        --jax_compilation_cache_dir=/root/jax_cache \
        --jackhmmer_n_cpu=8 \
        --nhmmer_n_cpu=8

echo
echo "============================================================"
echo "AlphaFold 3 pilot complete"
echo "Input:    ${INPUT_JSON}"
echo "Finished: $(date)"
echo "============================================================"
