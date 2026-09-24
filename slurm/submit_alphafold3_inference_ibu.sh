#!/bin/bash
#SBATCH --partition=pgpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=00:30:00
#SBATCH --job-name=af3_infer_ibu
#SBATCH --output=logs/alphafold3/%x_%j.out
#SBATCH --error=logs/alphafold3/%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/data/users/dwalker/Research-Project"
AF3_ROOT="/data/users/dwalker/alphafold3"

CONTAINER="${AF3_ROOT}/container/alphafold3.sif"
MODEL_DIR="${AF3_ROOT}/model_parameters"

DATA_DIR="${AF3_ROOT}/output/dbaasps_14475"
DATA_JSON="${DATA_DIR}/dbaasps_14475_data.json"

OUTPUT_ROOT="${AF3_ROOT}/inference_benchmark_ibu"
OUTPUT_DIR="${OUTPUT_ROOT}/${SLURM_JOB_ID}"

JAX_CACHE="${AF3_ROOT}/jax_cache_2080ti"

cd "${PROJECT_DIR}"

mkdir -p \
    logs/alphafold3 \
    "${OUTPUT_DIR}" \
    "${JAX_CACHE}"

if [[ ! -f "${DATA_JSON}" ]]; then
    echo "ERROR: Input JSON not found:"
    echo "${DATA_JSON}"
    exit 1
fi

if [[ ! -f "${CONTAINER}" ]]; then
    echo "ERROR: AF3 container not found:"
    echo "${CONTAINER}"
    exit 1
fi

if [[ ! -d "${MODEL_DIR}" ]]; then
    echo "ERROR: Model directory not found:"
    echo "${MODEL_DIR}"
    exit 1
fi

echo "============================================================"
echo "AlphaFold 3 IBU inference-only benchmark"
echo "============================================================"
echo "Date:       $(date)"
echo "Host:       $(hostname)"
echo "Job ID:     ${SLURM_JOB_ID}"
echo "Input:      ${DATA_JSON}"
echo "Output:     ${OUTPUT_DIR}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo
echo "GPU:"
nvidia-smi \
    --query-gpu=name,driver_version,memory.total,memory.free \
    --format=csv,noheader
echo "============================================================"
echo

# RTX 2080 Ti = CUDA compute capability 7.x.
# AF3 requires the custom-kernel fusion rewriter to be disabled.
export APPTAINERENV_XLA_FLAGS="--xla_disable_hlo_passes=custom-kernel-fusion-rewriter"

# Enable unified memory because the RTX 2080 Ti has only 11 GB VRAM.
export APPTAINERENV_XLA_PYTHON_CLIENT_PREALLOCATE="false"
export APPTAINERENV_TF_FORCE_UNIFIED_MEMORY="true"
export APPTAINERENV_XLA_CLIENT_MEM_FRACTION="3.2"

START_TIME=$(date +%s)

apptainer exec \
    --nv \
    --bind "${DATA_DIR}:/root/af_input" \
    --bind "${OUTPUT_DIR}:/root/af_output" \
    --bind "${MODEL_DIR}:/root/models" \
    --bind "${JAX_CACHE}:/root/jax_cache" \
    "${CONTAINER}" \
    python /app/alphafold/run_alphafold.py \
        --json_path=/root/af_input/dbaasps_14475_data.json \
        --model_dir=/root/models \
        --output_dir=/root/af_output \
        --jax_compilation_cache_dir=/root/jax_cache \
        --flash_attention_implementation=xla \
        --norun_data_pipeline \
        --run_inference

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

echo
echo "============================================================"
echo "IBU inference-only benchmark complete"
echo "Elapsed seconds: ${ELAPSED}"
echo "Finished:        $(date)"
echo
echo "Generated model files:"
find "${OUTPUT_DIR}" -type f -name "*_model.cif" -print
echo "============================================================"
