#!/bin/bash
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/hybrid/%x_%j.out
#SBATCH --error=logs/hybrid/%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
CONDA_ENV="/storage/homefs/dw18d007/conda-envs/research-project"

OUTPUT_ROOT="${PROJECT_DIR}/artifacts/hybrid_esm_kmer_mlp"
SUMMARY_CSV="${OUTPUT_ROOT}/context_results.csv"

cd "$PROJECT_DIR"

module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV"

export PYTHONUNBUFFERED=1
export TOKENIZERS_PARALLELISM=false
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p logs/hybrid
mkdir -p "$OUTPUT_ROOT"

rm -f "$SUMMARY_CSV"

CONTEXTS=("none" "gram" "species")

echo "============================================================"
echo "Frozen ESM-2 + k-mer + MLP hybrid"
echo "============================================================"
echo "Date:            $(date)"
echo "Host:            $(hostname)"
echo "Job ID:          ${SLURM_JOB_ID}"
echo "k-mer size:      4"
echo "k-mer SVD dims:  256"
echo "Batch size:      512"
echo "Max epochs:      100"
echo "Patience:        10"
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
    echo "Context: ${CONTEXT}"
    echo "Start:   $(date)"
    echo "============================================================"
    echo

    rm -rf "${OUTPUT_ROOT}/${CONTEXT}"

    python src/sequence/hybrid/hybrid_esm_kmer_mlp.py \
        --context "$CONTEXT" \
        --output-root "$OUTPUT_ROOT" \
        --kmer-size 4 \
        --kmer-components 256 \
        --batch-size 512 \
        --max-epochs 100 \
        --patience 10

    METRICS_FILE="${OUTPUT_ROOT}/${CONTEXT}/metrics.json"

    if [[ ! -f "$METRICS_FILE" ]]; then
        echo "ERROR: metrics.json missing for ${CONTEXT}"
        exit 1
    fi

    python - \
        "$METRICS_FILE" \
        "$SUMMARY_CSV" \
        "$CONTEXT" <<'PY'
import csv
import json
import sys
from pathlib import Path

metrics_path = Path(sys.argv[1])
summary_path = Path(sys.argv[2])
context = sys.argv[3]

with metrics_path.open() as handle:
    data = json.load(handle)

train = data["metrics"]["train"]
validation = data["metrics"]["validation"]
config = data["best_configuration"]

row = {
    "context": context,
    "kmer_size": data["kmer_range"][0],
    "kmer_components": data["kmer_components"],
    "kmer_explained_variance": data["kmer_explained_variance"],
    "hidden_dims": "-".join(map(str, config["hidden_dims"])),
    "dropout": config["dropout"],
    "learning_rate": config["learning_rate"],
    "weight_decay": config["weight_decay"],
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

done

echo
echo "============================================================"
echo "HYBRID CONTEXT RUNS COMPLETE"
echo "============================================================"
echo

python - "$SUMMARY_CSV" <<'PY'
import csv
import sys

with open(sys.argv[1], newline="") as handle:
    rows = list(csv.DictReader(handle))

print(
    f"{'Context':<10}"
    f"{'Val MAE':<12}"
    f"{'RMSE':<12}"
    f"{'R2':<12}"
    f"{'Spearman':<12}"
    f"{'Epoch':<8}"
)

print("-" * 66)

for row in rows:
    print(
        f"{row['context']:<10}"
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
echo "Finished: $(date)"
echo "============================================================"