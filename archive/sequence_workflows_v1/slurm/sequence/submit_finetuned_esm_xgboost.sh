#!/usr/bin/env bash
#SBATCH --job-name=ftesm_xgb
#SBATCH --partition=pibu_el8
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=0-5%3
#SBATCH --output=logs/finetuned_esm_xgboost/%A_%a.out
#SBATCH --error=logs/finetuned_esm_xgboost/%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/data/users/dwalker/Research-Project"
UV="/data/users/dwalker/conda-envs/research-project/bin/uv"

cd "$PROJECT_DIR"

mkdir -p logs/finetuned_esm_xgboost

CONTEXTS=(
    "none"
    "gram"
    "species"
    "none"
    "gram"
    "species"
)

FEATURE_SETS=(
    "esm"
    "esm"
    "esm"
    "esm_kmer"
    "esm_kmer"
    "esm_kmer"
)

CONTEXT="${CONTEXTS[$SLURM_ARRAY_TASK_ID]}"
FEATURE_SET="${FEATURE_SETS[$SLURM_ARRAY_TASK_ID]}"

EMBEDDINGS="artifacts/embeddings/esm2_t30_150M_finetuned_${CONTEXT}_mean.npz"

echo "Array task: $SLURM_ARRAY_TASK_ID"
echo "Context: $CONTEXT"
echo "Feature set: $FEATURE_SET"
echo "Embeddings: $EMBEDDINGS"
echo "CPUs: $SLURM_CPUS_PER_TASK"

"$UV" run --frozen python \
    src/sequence/hybrid_esm_xgboost.py \
    --embeddings "$EMBEDDINGS" \
    --feature-set "$FEATURE_SET" \
    --context "$CONTEXT" \
    --output-root artifacts/finetuned_esm_xgboost \
    --n-jobs "$SLURM_CPUS_PER_TASK"
