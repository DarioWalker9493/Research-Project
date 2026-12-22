#!/usr/bin/env bash
#SBATCH --job-name=ftesm_emb
#SBATCH --partition=pibu_el8
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=16G
#SBATCH --array=0-2%3
#SBATCH --output=logs/finetuned_esm_embeddings/%A_%a.out
#SBATCH --error=logs/finetuned_esm_embeddings/%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/data/users/dwalker/Research-Project"
UV="/data/users/dwalker/conda-envs/research-project/bin/uv"

cd "$PROJECT_DIR"

export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export NUMEXPR_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export TOKENIZERS_PARALLELISM=false

CONTEXTS=(
    "none"
    "gram"
    "species"
)

CONTEXT="${CONTEXTS[$SLURM_ARRAY_TASK_ID]}"

echo "Context: $CONTEXT"

"$UV" run --frozen python \
    src/sequence/generate_finetuned_esm_embeddings.py \
    --context "$CONTEXT" \
    --device cpu \
    --cpu-threads "$SLURM_CPUS_PER_TASK" \
    --batch-size 32
