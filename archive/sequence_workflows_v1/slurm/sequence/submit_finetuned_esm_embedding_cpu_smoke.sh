#!/usr/bin/env bash
#SBATCH --job-name=ftesm_emb_smoke
#SBATCH --partition=pibu_el8
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH --output=logs/finetuned_esm_embeddings/%j.out
#SBATCH --error=logs/finetuned_esm_embeddings/%j.err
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

"$UV" run --frozen python \
    src/sequence/generate_finetuned_esm_embeddings.py \
    --context species \
    --device cpu \
    --cpu-threads "$SLURM_CPUS_PER_TASK" \
    --batch-size 32 \
    --limit 1000 \
    --output-root artifacts/embeddings/smoke
