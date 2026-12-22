#!/bin/bash
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=logs/esm_finetune/%x_%j.out
#SBATCH --error=logs/esm_finetune/%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
CONDA_ENV="/storage/homefs/dw18d007/conda-envs/research-project"
HF_CACHE="/storage/homefs/dw18d007/hf-cache"

CONTEXT="none"

BASE_OUTPUT="${PROJECT_DIR}/artifacts/esm_finetune/${CONTEXT}"
SWEEP_ROOT="${PROJECT_DIR}/artifacts/esm_finetune_sweep/${SLURM_JOB_ID}"
REFERENCE_BACKUP="${SWEEP_ROOT}/reference_before_sweep"
RESULTS_CSV="${SWEEP_ROOT}/sweep_results.csv"
RUN_LOG_DIR="${SWEEP_ROOT}/logs"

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
mkdir -p "$RUN_LOG_DIR"

# ==========================================================
# Preserve the current context=none model.
#
# esm_finetune.py writes all context=none runs into:
# artifacts/esm_finetune/none/
#
# Therefore the existing reference model is backed up before
# the sweep and restored automatically when the Slurm job
# finishes or exits because of an error.
# ==========================================================

HAD_REFERENCE=0

if [[ -d "$BASE_OUTPUT" ]]; then
    echo "Backing up existing model:"
    echo "  $BASE_OUTPUT"
    echo "to:"
    echo "  $REFERENCE_BACKUP"

    cp -a "$BASE_OUTPUT" "$REFERENCE_BACKUP"
    HAD_REFERENCE=1
fi

restore_reference() {
    echo
    echo "============================================================"
    echo "Restoring pre-sweep context=none artifact"
    echo "============================================================"

    rm -rf "$BASE_OUTPUT"

    if [[ "$HAD_REFERENCE" -eq 1 && -d "$REFERENCE_BACKUP" ]]; then
        cp -a "$REFERENCE_BACKUP" "$BASE_OUTPUT"
        echo "Original artifact restored:"
        echo "  $BASE_OUTPUT"
    else
        echo "No pre-sweep artifact existed."
    fi
}

trap restore_reference EXIT

# ==========================================================
# Sweep configuration
# ==========================================================

LAYERS_VALUES=(4 8 12 30)
LR_VALUES=("3e-6" "1e-5" "3e-5")

TOTAL_RUNS=$(( ${#LAYERS_VALUES[@]} * ${#LR_VALUES[@]} ))
RUN_NUMBER=0

echo "============================================================"
echo "ESM-2 fine-tuning hyperparameter sweep"
echo "============================================================"
echo "Date:        $(date)"
echo "Host:        $(hostname)"
echo "Job ID:      ${SLURM_JOB_ID}"
echo "Context:     ${CONTEXT}"
echo "Project:     ${PROJECT_DIR}"
echo "Python:      $(which python)"
echo "Python ver.: $(python --version)"
echo "Sweep root:  ${SWEEP_ROOT}"
echo
echo "Unfrozen layers:"
printf '  %s\n' "${LAYERS_VALUES[@]}"
echo
echo "ESM learning rates:"
printf '  %s\n' "${LR_VALUES[@]}"
echo
echo "Total runs: ${TOTAL_RUNS}"
echo "============================================================"
echo

nvidia-smi

echo

# ==========================================================
# Run sweep
# ==========================================================

for LAYERS in "${LAYERS_VALUES[@]}"; do
    for ESM_LR in "${LR_VALUES[@]}"; do

        RUN_NUMBER=$((RUN_NUMBER + 1))

        TAG="layers_${LAYERS}_lr_${ESM_LR}"
        RUN_DIR="${SWEEP_ROOT}/${TAG}"
        RUN_LOG="${RUN_LOG_DIR}/${TAG}.log"

        echo
        echo "============================================================"
        echo "RUN ${RUN_NUMBER}/${TOTAL_RUNS}"
        echo "============================================================"
        echo "Tag:              ${TAG}"
        echo "Unfrozen layers:  ${LAYERS}"
        echo "ESM LR:           ${ESM_LR}"
        echo "Head LR:          3e-4"
        echo "Attention dim:    128"
        echo "Dropout:          0.2"
        echo "Batch size:       64"
        echo "Grad accumulation: 2"
        echo "Effective batch:  128"
        echo "Start:            $(date)"
        echo "============================================================"
        echo

        # Remove output from the previous sweep configuration.
        rm -rf "$BASE_OUTPUT"

        python src/sequence/esm_finetune.py \
            --context "$CONTEXT" \
            --unfreeze-last-n-layers "$LAYERS" \
            --attention-dimension 128 \
            --auxiliary-hidden-dimension 128 \
            --hidden-dimensions 512 256 \
            --dropout 0.2 \
            --esm-learning-rate "$ESM_LR" \
            --head-learning-rate 3e-4 \
            --weight-decay 1e-4 \
            --batch-size 64 \
            --eval-batch-size 128 \
            --gradient-accumulation-steps 2 \
            --max-epochs 30 \
            --patience 5 \
            --gradient-clip 1.0 \
            2>&1 | tee "$RUN_LOG"

        # Make sure the run produced a valid result.
        if [[ ! -f "${BASE_OUTPUT}/metrics.json" ]]; then
            echo
            echo "ERROR:"
            echo "metrics.json was not produced for:"
            echo "  ${TAG}"
            exit 1
        fi

        # Archive this complete model before the next run starts.
        mv "$BASE_OUTPUT" "$RUN_DIR"

        # ------------------------------------------------------
        # Add main metrics to sweep_results.csv
        # ------------------------------------------------------

        python - \
            "${RUN_DIR}/metrics.json" \
            "$RESULTS_CSV" \
            "$TAG" \
            "$LAYERS" \
            "$ESM_LR" <<'PY'
import csv
import json
import sys
from pathlib import Path

metrics_path = Path(sys.argv[1])
results_path = Path(sys.argv[2])

tag = sys.argv[3]
layers = int(sys.argv[4])
esm_lr = float(sys.argv[5])

with metrics_path.open() as handle:
    data = json.load(handle)

train = data["metrics"]["train"]
validation = data["metrics"]["validation"]

row = {
    "tag": tag,
    "unfrozen_layers": layers,
    "esm_learning_rate": esm_lr,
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

write_header = not results_path.exists()

with results_path.open("a", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=row.keys(),
    )

    if write_header:
        writer.writeheader()

    writer.writerow(row)
PY

        echo
        echo "Finished:"
        echo "  ${TAG}"
        echo
        echo "Saved to:"
        echo "  ${RUN_DIR}"
        echo
        echo "Time:"
        echo "  $(date)"
        echo

    done
done

# ==========================================================
# Final ranking
# ==========================================================

echo
echo "============================================================"
echo "SWEEP COMPLETE"
echo "============================================================"
echo "Finished: $(date)"
echo
echo "Results:"
echo "  ${RESULTS_CSV}"
echo
echo "Ranking by validation MAE:"
echo

python - "$RESULTS_CSV" <<'PY'
import csv
import sys

path = sys.argv[1]

with open(path, newline="") as handle:
    rows = list(csv.DictReader(handle))

rows.sort(key=lambda row: float(row["validation_mae"]))

print(
    f"{'Rank':<6}"
    f"{'Layers':<10}"
    f"{'ESM LR':<12}"
    f"{'Val MAE':<12}"
    f"{'RMSE':<12}"
    f"{'R2':<12}"
    f"{'Spearman':<12}"
    f"{'Epoch':<8}"
)

print("-" * 82)

for rank, row in enumerate(rows, start=1):
    print(
        f"{rank:<6}"
        f"{row['unfrozen_layers']:<10}"
        f"{float(row['esm_learning_rate']):<12.1e}"
        f"{float(row['validation_mae']):<12.4f}"
        f"{float(row['validation_rmse']):<12.4f}"
        f"{float(row['validation_r2']):<12.4f}"
        f"{float(row['validation_spearman']):<12.4f}"
        f"{row['best_epoch']:<8}"
    )

best = rows[0]

print()
print("BEST CONFIGURATION")
print("------------------")
print(f"Unfrozen layers:       {best['unfrozen_layers']}")
print(f"ESM learning rate:     {float(best['esm_learning_rate']):.1e}")
print(f"Best epoch:            {best['best_epoch']}")
print(f"Validation MAE:        {float(best['validation_mae']):.4f}")
print(f"Validation RMSE:       {float(best['validation_rmse']):.4f}")
print(f"Validation R2:         {float(best['validation_r2']):.4f}")
print(f"Validation Spearman:   {float(best['validation_spearman']):.4f}")
PY

echo
echo "============================================================"
echo "Sweep finished successfully."
echo "A Slurm END email should now be sent."
echo "============================================================"
