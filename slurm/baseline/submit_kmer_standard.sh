#!/bin/bash

#SBATCH --job-name=h60_kmer
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --array=0-2
#SBATCH --output=logs/baseline/h60_kmer_%A_%a.out
#SBATCH --error=logs/baseline/h60_kmer_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=4
export MKL_NUM_THREADS=4
export PYTHONDONTWRITEBYTECODE=1

PYTHON=".venv/bin/python"

CONTEXTS=(none gram species)
CONTEXT="${CONTEXTS[$SLURM_ARRAY_TASK_ID]}"

DATASET="dataset/split/homology_split/mic_observations.csv"

echo "===== HOMOLOGY60 KMER STANDARD ====="
echo "Context: $CONTEXT"
echo "N-gram range: 3 3"
echo "Alpha: 1.0"
echo "Fits: 1"
echo "Commit: $(git rev-parse HEAD)"

echo "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970bfcd081fd5931f766311d7cbb27db35  $DATASET" |
    sha256sum --check --strict

"$PYTHON" -B -u \
    src/baseline/baseline_kmer.py \
    --context "$CONTEXT" \
    --mode standard \
    --ngram-range 3 3 \
    --alpha 1.0

echo "KMER_STANDARD: PASS"
