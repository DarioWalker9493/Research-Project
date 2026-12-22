#!/usr/bin/env bash
#SBATCH --job-name=ftesm_kmlp
#SBATCH --partition=pibu_el8
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --array=0-2%3
#SBATCH --output=logs/finetuned_esm_kmer_mlp/%A_%a.out
#SBATCH --error=logs/finetuned_esm_kmer_mlp/%A_%a.err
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

EMBEDDINGS="artifacts/embeddings/esm2_t30_150M_finetuned_${CONTEXT}_mean.npz"

echo "Array task: $SLURM_ARRAY_TASK_ID"
echo "Context: $CONTEXT"
echo "Embeddings: $EMBEDDINGS"
echo "CPUs: $SLURM_CPUS_PER_TASK"

"$UV" run --frozen python \
    src/sequence/finetuned_esm_kmer_mlp.py \
    --embeddings "$EMBEDDINGS" \
    --context "$CONTEXT" \
    --output-root artifacts/finetuned_esm_kmer_mlp \
    --device cpu \
    --cpu-threads "$SLURM_CPUS_PER_TASK" \
    --batch-size 512 \
    --max-epochs 100 \
    --patience 10
