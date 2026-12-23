#!/bin/bash

#SBATCH --job-name=h60_esm_kmer_ridge
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --array=0-2
#SBATCH --output=logs/sequence/h60_esm_kmer_ridge_%A_%a.out
#SBATCH --error=logs/sequence/h60_esm_kmer_ridge_%A_%a.err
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
EMBEDDINGS="artifacts/embeddings/esm2_t30_150M_mean.npz"

OUT="artifacts/sequence/homology60_v1/standard/esm_kmer_ridge/$CONTEXT"

test ! -e "$OUT"

echo "===== S9 STANDARD ESM KMER RIDGE ====="
echo "Context: $CONTEXT"
echo "Alpha: 1.0; k-mer: 4"

echo "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970bfcd081fd5931f766311d7cbb27db35  $DATASET" |
    sha256sum --check --strict

echo "70128feae8427451498ba12835879e73c1a72a5f2b30154a01d09711d52f1567  $EMBEDDINGS" |
    sha256sum --check --strict

"$PYTHON" -B -u \
    src/sequence/hybrid/hybrid_esm_kmer_ridge.py \
    --input "$DATASET" \
    --embeddings "$EMBEDDINGS" \
    --context "$CONTEXT" \
    --mode standard \
    --alpha 1.0

"$PYTHON" -B - "$OUT" <<'PY'
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])

r = json.loads(
    (out / "validation_summary.json").read_text()
)

assert r["model_id"] == "S9"
assert r["alpha"] == 1.0
assert r["ngram_range"] == [4, 4]
assert r["unique_fits"] == 1
assert r["total_model_fits"] == 1
assert r["train_observations"] == 27805
assert r["validation_observations"] == 3467
assert r["embedding_dimension"] == 640
assert r["test_evaluated"] is False
assert r["sd_validation_mae_across_seeds"] == 0.0

print("ESM_KMER_RIDGE_STANDARD: PASS")
PY
