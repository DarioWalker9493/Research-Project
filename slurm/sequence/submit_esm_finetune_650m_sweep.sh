#!/bin/bash
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/esm_finetune/%x_%j.out
#SBATCH --error=logs/esm_finetune/%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
CONDA_ENV="/storage/homefs/dw18d007/conda-envs/research-project"
HF_CACHE="/storage/homefs/dw18d007/hf-cache"

MODEL_NAME="facebook/esm2_t33_650M_UR50D"
CONTEXT="none"
UNFROZEN_LAYERS=33

SWEEP_ROOT="${PROJECT_DIR}/artifacts/esm_finetune_650m_sweep/${SLURM_JOB_ID}"
RESULTS_CSV="${SWEEP_ROOT}/sweep_results.csv"

cd "$PROJECT_DIR"

module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV"

export HF_HOME="$HF_CACHE"
export PYTHONUNBUFFERED=1
export TOKENIZERS_PARALLELISM=false
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$HF_HOME"
mkdir -p "$SWEEP_ROOT"
mkdir -p logs/esm_finetune

LR_VALUES=("3e-6" "1e-5" "3e-5")

TOTAL_RUNS=${#LR_VALUES[@]}
RUN_NUMBER=0

echo "============================================================"
echo "ESM-2 650M fine-tuning sweep"
echo "============================================================"
echo "Date:              $(date)"
echo "Host:              $(hostname)"
echo "Job ID:            ${SLURM_JOB_ID}"
echo "Model:             ${MODEL_NAME}"
echo "Context:           ${CONTEXT}"
echo "Unfrozen layers:   ${UNFROZEN_LAYERS}"
echo "Train batch:       32"
echo "Grad accumulation: 4"
echo "Effective batch:   128"
echo "Sweep root:        ${SWEEP_ROOT}"
echo "============================================================"
echo

nvidia-smi

for ESM_LR in "${LR_VALUES[@]}"; do

    RUN_NUMBER=$((RUN_NUMBER + 1))

    TAG="layers_33_lr_${ESM_LR}"
    RUN_ROOT="${SWEEP_ROOT}/${TAG}"
    MODEL_OUTPUT="${RUN_ROOT}/${CONTEXT}"

    echo
    echo "============================================================"
    echo "RUN ${RUN_NUMBER}/${TOTAL_RUNS}"
    echo "============================================================"
    echo "Model:            ${MODEL_NAME}"
    echo "Unfrozen layers: ${UNFROZEN_LAYERS}"
    echo "ESM LR:          ${ESM_LR}"
    echo "Head LR:         3e-4"
    echo "Start:           $(date)"
    echo "============================================================"
    echo

    python src/sequence/esm_finetune.py \
        --model-name "$MODEL_NAME" \
        --output-root "$RUN_ROOT" \
        --context "$CONTEXT" \
        --unfreeze-last-n-layers "$UNFROZEN_LAYERS" \
        --attention-dimension 128 \
        --auxiliary-hidden-dimension 128 \
        --hidden-dimensions 512 256 \
        --dropout 0.2 \
        --esm-learning-rate "$ESM_LR" \
        --head-learning-rate 3e-4 \
        --weight-decay 1e-4 \
        --batch-size 32 \
        --eval-batch-size 64 \
        --gradient-accumulation-steps 4 \
        --max-epochs 30 \
        --patience 5 \
        --gradient-clip 1.0

    if [[ ! -f "${MODEL_OUTPUT}/metrics.json" ]]; then
        echo "ERROR: metrics.json not found for ${TAG}"
        exit 1
    fi

    python - \
        "${MODEL_OUTPUT}/metrics.json" \
        "$RESULTS_CSV" \
        "$TAG" \
        "$ESM_LR" <<'PY'
import csv
import json
import sys
from pathlib import Path

metrics_path = Path(sys.argv[1])
results_path = Path(sys.argv[2])
tag = sys.argv[3]
esm_lr = float(sys.argv[4])

with metrics_path.open() as handle:
    data = json.load(handle)

train = data["metrics"]["train"]
validation = data["metrics"]["validation"]

row = {
    "tag": tag,
    "model_name": data["model_name"],
    "unfrozen_layers": data["unfreeze_last_n_layers"],
    "esm_learning_rate": esm_lr,
    "best_epoch": data["best_epoch"],
    "train_mae": train["mae"],
    "train_rmse": train["rmse"],
    "validation_mae": validation["mae"],
    "validation_rmse": validation["rmse"],
    "validation_r2": validation["r2"],
    "validation_spearman": validation["spearman"],
    "validation_error_factor": validation["error_factor"],
    "validation_twofold_dilutions": validation["twofold_dilutions"],
}

write_header = not results_path.exists()

with results_path.open("a", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=row.keys())

    if write_header:
        writer.writeheader()

    writer.writerow(row)
PY

    echo
    echo "Finished ${TAG}: $(date)"
    echo

done

echo
echo "============================================================"
echo "ESM-2 650M SWEEP COMPLETE"
echo "============================================================"
echo

python - "$RESULTS_CSV" <<'PY'
import csv
import sys

with open(sys.argv[1], newline="") as handle:
    rows = list(csv.DictReader(handle))

rows.sort(key=lambda row: float(row["validation_mae"]))

print(
    f"{'Rank':<6}"
    f"{'ESM LR':<12}"
    f"{'Val MAE':<12}"
    f"{'RMSE':<12}"
    f"{'R2':<12}"
    f"{'Spearman':<12}"
    f"{'Epoch':<8}"
)

print("-" * 74)

for rank, row in enumerate(rows, start=1):
    print(
        f"{rank:<6}"
        f"{float(row['esm_learning_rate']):<12.1e}"
        f"{float(row['validation_mae']):<12.4f}"
        f"{float(row['validation_rmse']):<12.4f}"
        f"{float(row['validation_r2']):<12.4f}"
        f"{float(row['validation_spearman']):<12.4f}"
        f"{row['best_epoch']:<8}"
    )

best = rows[0]

print()
print("BEST 650M CONFIGURATION")
print("-----------------------")
print(f"ESM LR:              {float(best['esm_learning_rate']):.1e}")
print(f"Best epoch:          {best['best_epoch']}")
print(f"Validation MAE:      {float(best['validation_mae']):.4f}")
print(f"Validation RMSE:     {float(best['validation_rmse']):.4f}")
print(f"Validation R2:       {float(best['validation_r2']):.4f}")
print(f"Validation Spearman: {float(best['validation_spearman']):.4f}")
PY

echo
echo "Results:"
echo "  ${RESULTS_CSV}"
echo
echo "Finished:"
echo "  $(date)"
echo "============================================================"