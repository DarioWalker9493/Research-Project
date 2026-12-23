#!/bin/bash

#SBATCH --job-name=esm_xgb
#SBATCH --partition=pibu_el8
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=0-5%3

#SBATCH --output=logs/hybrid_esm_xgboost/%A_%a.out
#SBATCH --error=logs/hybrid_esm_xgboost/%A_%a.err

#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/data/users/dwalker/Research-Project"
UV="/data/users/dwalker/conda-envs/research-project/bin/uv"

cd "$PROJECT_DIR"

FEATURE_SETS=(
    "esm"
    "esm"
    "esm"
    "esm_kmer"
    "esm_kmer"
    "esm_kmer"
)

CONTEXTS=(
    "none"
    "gram"
    "species"
    "none"
    "gram"
    "species"
)

FEATURE_SET="${FEATURE_SETS[$SLURM_ARRAY_TASK_ID]}"
CONTEXT="${CONTEXTS[$SLURM_ARRAY_TASK_ID]}"

echo "=========================================="
echo "Frozen ESM-2 + XGBoost"
echo "=========================================="
echo "Job ID:       $SLURM_JOB_ID"
echo "Array task:   $SLURM_ARRAY_TASK_ID"
echo "Feature set:  $FEATURE_SET"
echo "Context:      $CONTEXT"
echo "CPUs:         $SLURM_CPUS_PER_TASK"
echo "Node:         $(hostname)"
echo "Start:        $(date)"
echo "=========================================="

"$UV" run --frozen python \
    src/sequence/hybrid/hybrid_esm_xgboost.py \
    --feature-set "$FEATURE_SET" \
    --context "$CONTEXT" \
    --n-jobs "$SLURM_CPUS_PER_TASK"

echo "=========================================="
echo "Finished: $(date)"
echo "=========================================="
