#!/bin/bash
#SBATCH --job-name=af3_no_template_retry
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --array=0-1%1
#SBATCH --output=logs/alphafold3/%x_%A_%a.out
#SBATCH --error=logs/alphafold3/%x_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
AF3_ROOT="/storage/homefs/dw18d007/alphafold3"

CONTAINER="/storage/software/singularity/containers/alphafold3.sif"

INPUT_ROOT="${AF3_ROOT}/input/no_template_retries"
OUTPUT_ROOT="${AF3_ROOT}/output/no_template_retries"

cd "$PROJECT_DIR"

mkdir -p \
    logs/alphafold3 \
    "$OUTPUT_ROOT" \
    "${AF3_ROOT}/jax_cache"

# ============================================================
# Stable list of the 2 retry JSONs
# ============================================================

mapfile -t INPUT_FILES < <(
    find "$INPUT_ROOT" \
        -maxdepth 1 \
        -type f \
        -name "*.json" \
        | sort
)

N_INPUTS="${#INPUT_FILES[@]}"

if [[ "$N_INPUTS" -ne 2 ]]; then
    echo "ERROR: expected 2 retry JSONs, found ${N_INPUTS}"
    exit 1
fi

INPUT_JSON="${INPUT_FILES[$SLURM_ARRAY_TASK_ID]}"

INPUT_BASENAME=$(basename "$INPUT_JSON")
PEPTIDE_ID="${INPUT_BASENAME%.json}"
PEPTIDE_ID_LOWER=$(echo "$PEPTIDE_ID" | tr '[:upper:]' '[:lower:]')

PEPTIDE_OUTPUT_DIR="${OUTPUT_ROOT}/${PEPTIDE_ID_LOWER}"

MODEL_CIF="${PEPTIDE_OUTPUT_DIR}/${PEPTIDE_ID_LOWER}_model.cif"
SUMMARY_JSON="${PEPTIDE_OUTPUT_DIR}/${PEPTIDE_ID_LOWER}_summary_confidences.json"

COMPLETE_MARKER="${PEPTIDE_OUTPUT_DIR}/_COMPLETE"

echo "============================================================"
echo "AlphaFold 3 full-MSA retry"
echo "============================================================"
echo "Date:          $(date)"
echo "Host:          $(hostname)"
echo "Job ID:        ${SLURM_JOB_ID}"
echo "Array job ID:  ${SLURM_ARRAY_JOB_ID:-NA}"
echo "Array task:    ${SLURM_ARRAY_TASK_ID}"
echo "Peptide:       ${PEPTIDE_ID}"
echo "Input JSON:    ${INPUT_JSON}"
echo "Output dir:    ${PEPTIDE_OUTPUT_DIR}"
echo "CPUs:          ${SLURM_CPUS_PER_TASK}"
echo "GPU:"
nvidia-smi \
    --query-gpu=name,memory.total \
    --format=csv,noheader
echo "============================================================"
echo

# ============================================================
# Skip already validated retry
# ============================================================

if [[ -f "$COMPLETE_MARKER" ]] \
   && [[ -s "$MODEL_CIF" ]] \
   && [[ -s "$SUMMARY_JSON" ]]; then

    echo "Retry already complete."
    echo "Skipping:"
    echo "  ${PEPTIDE_ID}"
    exit 0
fi

# ============================================================
# Clean only this peptide's previous retry output
# ============================================================

rm -rf "$PEPTIDE_OUTPUT_DIR"

# ============================================================
# Create temporary input directory containing ONE JSON
# ============================================================

TASK_TMP="${TMPDIR:-/tmp}/af3_retry_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"

rm -rf "$TASK_TMP"
mkdir -p "$TASK_TMP/input"

cp "$INPUT_JSON" "$TASK_TMP/input/"

cleanup() {
    rm -rf "$TASK_TMP"
}

trap cleanup EXIT

# ============================================================
# Environment
# ============================================================

module load CUDA/12.6

START_TIME=$(date +%s)

# ============================================================
# Run AF3
# ============================================================

apptainer exec \
    --nv \
    --bind "${TASK_TMP}/input:/root/af_input" \
    --bind "${OUTPUT_ROOT}:/root/af_output" \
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

# ============================================================
# Validate output
# ============================================================

echo
echo "============================================================"
echo "Retry validation"
echo "============================================================"
echo "Peptide:         ${PEPTIDE_ID}"
echo "Elapsed seconds: ${ELAPSED}"

if [[ ! -s "$MODEL_CIF" ]]; then
    echo
    echo "ERROR: model CIF missing:"
    echo "  ${MODEL_CIF}"
    exit 1
fi

if [[ ! -s "$SUMMARY_JSON" ]]; then
    echo
    echo "ERROR: summary confidence JSON missing:"
    echo "  ${SUMMARY_JSON}"
    exit 1
fi

touch "$COMPLETE_MARKER"

echo "Model CIF:       OK"
echo "Summary JSON:    OK"

echo
echo "Retry complete:"
echo "  ${PEPTIDE_ID}"

echo
echo "Finished:"
echo "  $(date)"
echo "============================================================"