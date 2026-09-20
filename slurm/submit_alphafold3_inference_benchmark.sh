#!/bin/bash
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=00:20:00
#SBATCH --output=logs/alphafold3/%x_%j.out
#SBATCH --error=logs/alphafold3/%x_%j.err

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
AF3_ROOT="/storage/homefs/dw18d007/alphafold3"
CONTAINER="/storage/software/singularity/containers/alphafold3.sif"

DATA_JSON="${AF3_ROOT}/output/dbaasps_14475/dbaasps_14475_data.json"
OUTPUT_ROOT="${AF3_ROOT}/inference_benchmark"
OUTPUT_DIR="${OUTPUT_ROOT}/${SLURM_JOB_ID}"

cd "$PROJECT_DIR"

mkdir -p \
    logs/alphafold3 \
    "$OUTPUT_DIR" \
    "${AF3_ROOT}/jax_cache"

echo "============================================================"
echo "AlphaFold 3 inference-only benchmark"
echo "============================================================"
echo "Date:       $(date)"
echo "Host:       $(hostname)"
echo "Job ID:     ${SLURM_JOB_ID}"
echo "Input:      ${DATA_JSON}"
echo "Output:     ${OUTPUT_DIR}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "GPU:"
nvidia-smi \
    --query-gpu=name,memory.total \
    --format=csv,noheader
echo "============================================================"
echo

module load CUDA/12.6

START_TIME=$(date +%s)

apptainer exec \
    --nv \
    --bind "${AF3_ROOT}/output/dbaasps_14475:/root/af_input" \
    --bind "${OUTPUT_DIR}:/root/af_output" \
    --bind "${AF3_ROOT}/model_parameters:/root/models" \
    --bind "${AF3_ROOT}/jax_cache:/root/jax_cache" \
    "${CONTAINER}" \
    python /app/alphafold/run_alphafold.py \
        --json_path=/root/af_input/dbaasps_14475_data.json \
        --model_dir=/root/models \
        --output_dir=/root/af_output \
        --jax_compilation_cache_dir=/root/jax_cache \
        --norun_data_pipeline \
        --run_inference

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

echo
echo "============================================================"
echo "Inference-only benchmark complete"
echo "Elapsed seconds: ${ELAPSED}"
echo "Finished:        $(date)"
echo "============================================================"
