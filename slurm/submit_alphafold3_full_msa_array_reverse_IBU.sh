#!/bin/bash

#SBATCH --job-name=af3_reverse_ibu
#SBATCH --partition=pgpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=5-00:00:00
#SBATCH --array=0-148%2
#SBATCH --output=logs/alphafold3/%x_%A_%a.out
#SBATCH --error=logs/alphafold3/%x_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail


# ============================================================
# Paths
# ============================================================

PROJECT_DIR="/data/users/dwalker/Research-Project"
AF3_ROOT="/data/users/dwalker/alphafold3"

CONTAINER="${AF3_ROOT}/container/alphafold3.sif"
MODEL_DIR="${AF3_ROOT}/model_parameters"
DB_DIR="${AF3_ROOT}/databases"

# Raw JSON batches copied from UBELIX.
# MSA/data pipeline will be run on IBU before inference.
INPUT_ROOT="${AF3_ROOT}/input/full_msa_batches"

# Keep IBU results separate from UBELIX results.
OUTPUT_ROOT="${AF3_ROOT}/output/full_msa_batches_reverse"

# Separate JAX cache for RTX 2080 Ti.
JAX_CACHE="${AF3_ROOT}/jax_cache_2080ti"


# ============================================================
# Reverse batch mapping
#
# Array task 0   -> batch_0148
# Array task 1   -> batch_0147
# ...
# Array task 148 -> batch_0000
#
# %2 means at most two array tasks run simultaneously.
# Each task requests exactly one GPU.
# ============================================================

MAX_BATCH=148

BATCH_NUMBER=$((MAX_BATCH - SLURM_ARRAY_TASK_ID))
BATCH_NAME=$(printf "batch_%04d" "${BATCH_NUMBER}")

BATCH_INPUT_DIR="${INPUT_ROOT}/${BATCH_NAME}"
BATCH_OUTPUT_DIR="${OUTPUT_ROOT}/${BATCH_NAME}"

COMPLETE_MARKER="${BATCH_OUTPUT_DIR}/_COMPLETE"


# ============================================================
# Setup
# ============================================================

cd "${PROJECT_DIR}"

mkdir -p \
    logs/alphafold3 \
    "${OUTPUT_ROOT}" \
    "${JAX_CACHE}"


# ============================================================
# Validate files/directories
# ============================================================

if [[ ! -d "${BATCH_INPUT_DIR}" ]]; then
    echo "ERROR: input batch does not exist:"
    echo "  ${BATCH_INPUT_DIR}"
    exit 1
fi

if [[ ! -f "${CONTAINER}" ]]; then
    echo "ERROR: AlphaFold 3 container not found:"
    echo "  ${CONTAINER}"
    exit 1
fi

if [[ ! -d "${MODEL_DIR}" ]]; then
    echo "ERROR: model directory not found:"
    echo "  ${MODEL_DIR}"
    exit 1
fi

if [[ ! -d "${DB_DIR}" ]]; then
    echo "ERROR: database directory not found:"
    echo "  ${DB_DIR}"
    exit 1
fi


EXPECTED=$(find "${BATCH_INPUT_DIR}" \
    -maxdepth 1 \
    -type f \
    -name "*.json" \
    | wc -l)


if [[ "${EXPECTED}" -eq 0 ]]; then
    echo "ERROR: no JSON inputs found in:"
    echo "  ${BATCH_INPUT_DIR}"
    exit 1
fi


# ============================================================
# Job information
# ============================================================

echo "============================================================"
echo "AlphaFold 3 IBU reverse production"
echo "============================================================"
echo "Date:          $(date)"
echo "Host:          $(hostname)"
echo "Job ID:        ${SLURM_JOB_ID}"
echo "Array job ID:  ${SLURM_ARRAY_JOB_ID}"
echo "Array task:    ${SLURM_ARRAY_TASK_ID}"
echo
echo "Reverse index:"
echo "  task ${SLURM_ARRAY_TASK_ID} -> ${BATCH_NAME}"
echo
echo "Inputs:        ${EXPECTED}"
echo "CPUs:          ${SLURM_CPUS_PER_TASK}"
echo "Input dir:     ${BATCH_INPUT_DIR}"
echo "Output dir:    ${BATCH_OUTPUT_DIR}"
echo "Database dir:  ${DB_DIR}"
echo
echo "GPU:"

nvidia-smi \
    --query-gpu=index,name,memory.total,memory.free,driver_version \
    --format=csv,noheader

echo "============================================================"
echo


# ============================================================
# Skip already completed batch
# ============================================================

if [[ -f "${COMPLETE_MARKER}" ]]; then
    echo "Batch already completed."
    echo "Skipping:"
    echo "  ${BATCH_NAME}"
    exit 0
fi


# ============================================================
# Clean restart
# ============================================================

# A failed/requeued batch starts from a clean output directory.
rm -rf "${BATCH_OUTPUT_DIR}"
mkdir -p "${BATCH_OUTPUT_DIR}"


# ============================================================
# RTX 2080 Ti AlphaFold 3 configuration
# ============================================================

# RTX 2080 Ti = CUDA compute capability 7.x.
# Disable custom-kernel fusion rewriter.
export APPTAINERENV_XLA_FLAGS="--xla_disable_hlo_passes=custom-kernel-fusion-rewriter"

# RTX 2080 Ti has ~11 GB VRAM.
# Allow allocations to spill into host RAM if necessary.
export APPTAINERENV_XLA_PYTHON_CLIENT_PREALLOCATE="false"
export APPTAINERENV_TF_FORCE_UNIFIED_MEMORY="true"
export APPTAINERENV_XLA_CLIENT_MEM_FRACTION="3.2"


# ============================================================
# Run AlphaFold 3
#
# IMPORTANT:
# Unlike the previous IBU inference-only test, these input JSONs
# do NOT already contain MSAs.
#
# Therefore:
#   1. run data pipeline / MSA generation
#   2. run inference
# ============================================================

START_TIME=$(date +%s)


apptainer exec \
    --nv \
    --bind "${BATCH_INPUT_DIR}:/root/af_input" \
    --bind "${BATCH_OUTPUT_DIR}:/root/af_output" \
    --bind "${MODEL_DIR}:/root/models" \
    --bind "${DB_DIR}:/root/public_databases" \
    --bind "${JAX_CACHE}:/root/jax_cache" \
    "${CONTAINER}" \
    python /app/alphafold/run_alphafold.py \
        --input_dir=/root/af_input \
        --model_dir=/root/models \
        --db_dir=/root/public_databases \
        --output_dir=/root/af_output \
        --jax_compilation_cache_dir=/root/jax_cache \
        --flash_attention_implementation=xla \
        --run_data_pipeline \
        --run_inference


END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))


# ============================================================
# Validate output
# ============================================================

COMPLETED=$(find "${BATCH_OUTPUT_DIR}" \
    -type f \
    -name "*_model.cif" \
    | wc -l)


echo
echo "============================================================"
echo "Batch validation"
echo "============================================================"
echo "Batch:                ${BATCH_NAME}"
echo "Expected structures:  ${EXPECTED}"
echo "Completed structures: ${COMPLETED}"
echo "Elapsed seconds:      ${ELAPSED}"


if [[ "${COMPLETED}" -ne "${EXPECTED}" ]]; then
    echo
    echo "ERROR: output count does not match input count."
    exit 1
fi


touch "${COMPLETE_MARKER}"


echo
echo "Batch complete:"
echo "  ${BATCH_NAME}"

echo
echo "Per-peptide walltime:"

awk -v elapsed="${ELAPSED}" -v n="${EXPECTED}" \
    'BEGIN {printf "%.2f seconds/peptide\n", elapsed / n}'
    
echo
echo "Finished:"
echo "  $(date)"
echo "============================================================"