#!/bin/bash
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=05:00:00
#SBATCH --output=logs/hybrid/%x_%j.out
#SBATCH --error=logs/hybrid/%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
CONDA_ENV="/storage/homefs/dw18d007/conda-envs/research-project"

OUTPUT_ROOT="${PROJECT_DIR}/artifacts/hybrid_esm_rf"
SUMMARY_CSV="${OUTPUT_ROOT}/context_results.csv"

cd "$PROJECT_DIR"

module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV"

export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-32}"

mkdir -p logs/hybrid
mkdir -p "$OUTPUT_ROOT"

FEATURE_SETS=("esm" "esm_kmer")
CONTEXTS=("none" "gram" "species")

TOTAL_RUNS=$(( ${#FEATURE_SETS[@]} * ${#CONTEXTS[@]} ))
RUN_NUMBER=0

# Rebuild the summary from completed runs.
rm -f "$SUMMARY_CSV"

append_metrics_to_summary() {
    local METRICS_FILE="$1"
    local FEATURE_SET="$2"
    local CONTEXT="$3"

    python - \
        "$METRICS_FILE" \
        "$SUMMARY_CSV" \
        "$FEATURE_SET" \
        "$CONTEXT" <<'PY'
import csv
import json
import sys
from pathlib import Path

metrics_path = Path(sys.argv[1])
summary_path = Path(sys.argv[2])
feature_set = sys.argv[3]
context = sys.argv[4]

with metrics_path.open() as handle:
    data = json.load(handle)

train = data["metrics"]["train"]
validation = data["metrics"]["validation"]
parameters = data["best_parameters"]

row = {
    "feature_set": feature_set,
    "context": context,
    "n_estimators": data["n_estimators"],
    "max_depth": parameters["max_depth"],
    "min_samples_leaf": parameters["min_samples_leaf"],
    "max_features": parameters["max_features"],
    "kmer_size": data["kmer_size"],
    "kmer_components": data["kmer_components"],
    "kmer_explained_variance": data["kmer_explained_variance"],
    "total_model_features": data["total_model_features"],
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
}

echo "============================================================"
echo "Frozen ESM-2 Random Forest hybrid benchmark"
echo "============================================================"
echo "Date:            $(date)"
echo "Host:            $(hostname)"
echo "Job ID:          ${SLURM_JOB_ID}"
echo "CPU workers:     ${SLURM_CPUS_PER_TASK:-32}"
echo "Trees/model:     300"
echo "k-mer size:      4"
echo "k-mer SVD dims:  256"
echo "Total runs:      ${TOTAL_RUNS}"
echo "Resume mode:     enabled"
echo "============================================================"
echo

for FEATURE_SET in "${FEATURE_SETS[@]}"; do
    for CONTEXT in "${CONTEXTS[@]}"; do

        RUN_NUMBER=$((RUN_NUMBER + 1))

        METRICS_FILE="${OUTPUT_ROOT}/${FEATURE_SET}/${CONTEXT}/metrics.json"

        echo
        echo "============================================================"
        echo "RUN ${RUN_NUMBER}/${TOTAL_RUNS}"
        echo "Feature set: ${FEATURE_SET}"
        echo "Context:     ${CONTEXT}"
        echo "============================================================"
        echo

        if [[ -f "$METRICS_FILE" ]]; then
            echo "Completed metrics already exist."
            echo "Skipping model fitting:"
            echo "  ${METRICS_FILE}"
            echo

            append_metrics_to_summary \
                "$METRICS_FILE" \
                "$FEATURE_SET" \
                "$CONTEXT"

            continue
        fi

        echo "Start: $(date)"
        echo

        python src/sequence/hybrid/hybrid_esm_rf.py \
            --feature-set "$FEATURE_SET" \
            --context "$CONTEXT" \
            --output-root "$OUTPUT_ROOT" \
            --kmer-size 4 \
            --kmer-components 256 \
            --n-estimators 300 \
            --n-jobs "${SLURM_CPUS_PER_TASK:-32}"

        if [[ ! -f "$METRICS_FILE" ]]; then
            echo
            echo "ERROR: metrics.json missing for:"
            echo "  feature_set=${FEATURE_SET}"
            echo "  context=${CONTEXT}"
            exit 1
        fi

        append_metrics_to_summary \
            "$METRICS_FILE" \
            "$FEATURE_SET" \
            "$CONTEXT"

        echo
        echo "Finished:"
        echo "  feature_set=${FEATURE_SET}"
        echo "  context=${CONTEXT}"
        echo "  $(date)"
        echo

    done
done

echo
echo "============================================================"
echo "ALL RF HYBRID RUNS COMPLETE"
echo "============================================================"
echo

python - "$SUMMARY_CSV" <<'PY'
import csv
import sys

with open(sys.argv[1], newline="") as handle:
    rows = list(csv.DictReader(handle))

rows.sort(
    key=lambda row: float(
        row["validation_mae"]
    )
)

print(
    f"{'Features':<14}"
    f"{'Context':<10}"
    f"{'Val MAE':<12}"
    f"{'RMSE':<12}"
    f"{'R2':<12}"
    f"{'Spearman':<12}"
)

print("-" * 72)

for row in rows:
    print(
        f"{row['feature_set']:<14}"
        f"{row['context']:<10}"
        f"{float(row['validation_mae']):<12.4f}"
        f"{float(row['validation_rmse']):<12.4f}"
        f"{float(row['validation_r2']):<12.4f}"
        f"{float(row['validation_spearman']):<12.4f}"
    )
PY

echo
echo "Summary:"
echo "  ${SUMMARY_CSV}"
echo
echo "Finished:"
echo "  $(date)"
echo "============================================================"