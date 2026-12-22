#!/bin/bash
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/esm_finetune/%x_%j.out
#SBATCH --error=logs/esm_finetune/%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
CONDA_ENV="/storage/homefs/dw18d007/conda-envs/research-project"
HF_CACHE="/storage/homefs/dw18d007/hf-cache"

MODEL_NAME="facebook/esm2_t30_150M_UR50D"
OUTPUT_ROOT="${PROJECT_DIR}/artifacts/esm_finetune_final_150m"
SUMMARY_CSV="${OUTPUT_ROOT}/context_results.csv"

SEED=42

cd "$PROJECT_DIR"

module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV"

export HF_HOME="$HF_CACHE"
export PYTHONUNBUFFERED=1
export TOKENIZERS_PARALLELISM=false
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$HF_HOME"
mkdir -p "$OUTPUT_ROOT"
mkdir -p logs/esm_finetune

# Start with a clean summary file.
rm -f "$SUMMARY_CSV"

CONTEXTS=("none" "gram" "species")

echo "============================================================"
echo "Final ESM-2 150M context ablation"
echo "============================================================"
echo "Date:              $(date)"
echo "Host:              $(hostname)"
echo "Job ID:            ${SLURM_JOB_ID}"
echo "Model:             ${MODEL_NAME}"
echo "Unfrozen layers:   30"
echo "ESM LR:            1e-5"
echo "Head LR:           3e-4"
echo "Attention dim:     128"
echo "Auxiliary hidden:  128"
echo "MLP:               512 -> 256"
echo "Dropout:           0.2"
echo "Train batch:       64"
echo "Grad accumulation: 2"
echo "Effective batch:   128"
echo "Seed:              ${SEED}"
echo "Output root:       ${OUTPUT_ROOT}"
echo
echo "Contexts:"
printf '  %s\n' "${CONTEXTS[@]}"
echo "============================================================"
echo

nvidia-smi

RUN_NUMBER=0
TOTAL_RUNS=${#CONTEXTS[@]}

for CONTEXT in "${CONTEXTS[@]}"; do

    RUN_NUMBER=$((RUN_NUMBER + 1))

    echo
    echo "============================================================"
    echo "RUN ${RUN_NUMBER}/${TOTAL_RUNS}"
    echo "============================================================"
    echo "Context: ${CONTEXT}"
    echo "Seed:    ${SEED}"
    echo "Start:   $(date)"
    echo "============================================================"
    echo

    # Clean only the output of this final context run.
    rm -rf "${OUTPUT_ROOT}/${CONTEXT}"

    python src/sequence/esm_finetune.py \
        --model-name "$MODEL_NAME" \
        --output-root "$OUTPUT_ROOT" \
        --context "$CONTEXT" \
        --unfreeze-last-n-layers 30 \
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
        --gradient-clip 1.0 \
        --seed "$SEED"

    METRICS_FILE="${OUTPUT_ROOT}/${CONTEXT}/metrics.json"

    if [[ ! -f "$METRICS_FILE" ]]; then
        echo
        echo "ERROR: metrics.json not found for context=${CONTEXT}"
        exit 1
    fi

    python - \
        "$METRICS_FILE" \
        "$SUMMARY_CSV" \
        "$CONTEXT" \
        "$SEED" <<'PY'
import csv
import json
import sys
from pathlib import Path

metrics_path = Path(sys.argv[1])
summary_path = Path(sys.argv[2])
context = sys.argv[3]
seed = int(sys.argv[4])

with metrics_path.open() as handle:
    data = json.load(handle)

train = data["metrics"]["train"]
validation = data["metrics"]["validation"]

row = {
    "context": context,
    "seed": seed,
    "model_name": data["model_name"],
    "unfrozen_layers": data["unfreeze_last_n_layers"],
    "esm_learning_rate": data["esm_learning_rate"],
    "head_learning_rate": data["head_learning_rate"],
    "best_epoch": data["best_epoch"],
    "train_mae": train["mae"],
    "train_rmse": train["rmse"],
    "train_r2": train["r2"],
    "train_spearman": train["spearman"],
    "validation_mae": validation["mae"],
    "validation_rmse": validation["rmse"],
    "validation_r2": validation["r2"],
    "validation_spearman": validation["spearman"],
    "validation_error_factor": validation["error_factor"],
    "validation_twofold_dilutions": validation["twofold_dilutions"],
}

write_header = not summary_path.exists()

with summary_path.open("a", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=row.keys(),
    )

    if write_header:
        writer.writeheader()

    writer.writerow(row)
PY

    echo
    echo "Finished context=${CONTEXT}"
    echo "Time: $(date)"
    echo

done

echo
echo "============================================================"
echo "FINAL CONTEXT ABLATION COMPLETE"
echo "============================================================"
echo

python - "$SUMMARY_CSV" <<'PY'
import csv
import sys

with open(sys.argv[1], newline="") as handle:
    rows = list(csv.DictReader(handle))

print(
    f"{'Context':<12}"
    f"{'Val MAE':<12}"
    f"{'RMSE':<12}"
    f"{'R2':<12}"
    f"{'Spearman':<12}"
    f"{'Epoch':<8}"
)

print("-" * 68)

for row in rows:
    print(
        f"{row['context']:<12}"
        f"{float(row['validation_mae']):<12.4f}"
        f"{float(row['validation_rmse']):<12.4f}"
        f"{float(row['validation_r2']):<12.4f}"
        f"{float(row['validation_spearman']):<12.4f}"
        f"{row['best_epoch']:<8}"
    )
PY

echo
echo "Summary:"
echo "  ${SUMMARY_CSV}"
echo
echo "Finished:"
echo "  $(date)"
echo "============================================================"