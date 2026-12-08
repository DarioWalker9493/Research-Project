#!/bin/bash
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --array=0-86%1
#SBATCH --output=logs/alphafold3/%x_%A_%a.out
#SBATCH --error=logs/alphafold3/%x_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
AF3_ROOT="/storage/homefs/dw18d007/alphafold3"

CONTAINER="/storage/software/singularity/containers/alphafold3.sif"

INPUT_ROOT="${AF3_ROOT}/input/msa_free_batches"
OUTPUT_ROOT="${AF3_ROOT}/output/msa_free_batches"

BATCH_NUMBER="${SLURM_ARRAY_TASK_ID}"
BATCH_NAME=$(printf "batch_%04d" "$BATCH_NUMBER")

BATCH_INPUT_DIR="${INPUT_ROOT}/${BATCH_NAME}"
BATCH_OUTPUT_DIR="${OUTPUT_ROOT}/${BATCH_NAME}"

COMPLETE_MARKER="${BATCH_OUTPUT_DIR}/_COMPLETE"

cd "$PROJECT_DIR"

mkdir -p \
    logs/alphafold3 \
    "$OUTPUT_ROOT" \
    "${AF3_ROOT}/jax_cache"

if [[ ! -d "$BATCH_INPUT_DIR" ]]; then
    echo "ERROR: input batch does not exist:"
    echo "  ${BATCH_INPUT_DIR}"
    exit 1
fi

EXPECTED=$(find "$BATCH_INPUT_DIR" \
    -maxdepth 1 \
    -type f \
    -name "*.json" \
    | wc -l)

if [[ "$EXPECTED" -eq 0 ]]; then
    echo "ERROR: no JSON inputs found in:"
    echo "  ${BATCH_INPUT_DIR}"
    exit 1
fi

echo "============================================================"
echo "AlphaFold 3 MSA-free production batch"
echo "============================================================"
echo "Date:          $(date)"
echo "Host:          $(hostname)"
echo "Job ID:        ${SLURM_JOB_ID}"
echo "Array task:    ${SLURM_ARRAY_TASK_ID}"
echo "Batch:         ${BATCH_NAME}"
echo "Inputs:        ${EXPECTED}"
echo "CPUs:          ${SLURM_CPUS_PER_TASK}"
echo "Input dir:     ${BATCH_INPUT_DIR}"
echo "Output dir:    ${BATCH_OUTPUT_DIR}"
echo "GPU:"
nvidia-smi \
    --query-gpu=name,memory.total \
    --format=csv,noheader
echo "============================================================"
echo

if [[ -f "$COMPLETE_MARKER" ]]; then
    echo "Batch already completed."
    echo "Skipping:"
    echo "  ${BATCH_NAME}"
    exit 0
fi

# If a previous attempt stopped halfway through,
# restart only this batch from a clean output directory.
rm -rf "$BATCH_OUTPUT_DIR"
mkdir -p "$BATCH_OUTPUT_DIR"

module load CUDA/12.6

START_TIME=$(date +%s)

apptainer exec \
    --nv \
    --bind "${BATCH_INPUT_DIR}:/root/af_input" \
    --bind "${BATCH_OUTPUT_DIR}:/root/af_output" \
    --bind "${AF3_ROOT}/model_parameters:/root/models" \
    --bind "${AF3_ROOT}/databases:/root/public_databases" \
    --bind "${AF3_ROOT}/jax_cache:/root/jax_cache" \
    "${CONTAINER}" \
    python /app/alphafold/run_alphafold.py \
        --input_dir=/root/af_input \
        --model_dir=/root/models \
        --db_dir=/root/public_databases \
        --output_dir=/root/af_output \
        --jax_compilation_cache_dir=/root/jax_cache

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

COMPLETED=$(find "$BATCH_OUTPUT_DIR" \
    -type f \
    -name "*_model.cif" \
    | wc -l)

echo
echo "============================================================"
echo "Batch validation"
echo "============================================================"
echo "Expected structures: ${EXPECTED}"
echo "Completed structures: ${COMPLETED}"
echo "Elapsed seconds:      ${ELAPSED}"

if [[ "$COMPLETED" -ne "$EXPECTED" ]]; then
    echo
    echo "ERROR: output count does not match input count."
    exit 1
fi

touch "$COMPLETE_MARKER"

echo
echo "Batch complete:"
echo "  ${BATCH_NAME}"
echo
echo "Per-peptide walltime:"
python - <<PY
elapsed = ${ELAPSED}
n = ${EXPECTED}
print(f"{elapsed / n:.2f} seconds/peptide")
PY

echo
echo "Finished:"
echo "  $(date)"
echo "============================================================"
