#!/bin/bash

#SBATCH --job-name=h60_esm_kmer_sweep
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-1
#SBATCH --output=logs/sequence/h60_esm_kmer_sweep_%A_%a.out
#SBATCH --error=logs/sequence/h60_esm_kmer_sweep_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

PYTHON=".venv/bin/python"

MODELS=(esm_kmer_rf esm_kmer_xgb)
MODEL_IDS=(S10 S11)
SCRIPTS=(hybrid_esm_rf.py hybrid_esm_xgboost.py)
TREES=(300 500)

TASK="$SLURM_ARRAY_TASK_ID"

MODEL="${MODELS[$TASK]}"
MODEL_ID="${MODEL_IDS[$TASK]}"
SCRIPT="${SCRIPTS[$TASK]}"
N_ESTIMATORS="${TREES[$TASK]}"

DATASET="dataset/split/homology_split/mic_observations.csv"
EMBEDDINGS="artifacts/embeddings/esm2_t30_150M_mean.npz"

OUT="artifacts/sequence/homology60_v1/sweep/$MODEL/species"
STANDARD="artifacts/sequence/homology60_v1/standard/$MODEL/species"

test ! -e "$OUT"

echo "===== ESM KMER SPECIES SWEEP ====="
echo "Model: $MODEL_ID | $MODEL"
echo "Trees: $N_ESTIMATORS"
echo "Seed: 42"
echo "Context: species"

echo "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970bfcd081fd5931f766311d7cbb27db35  $DATASET" |
    sha256sum --check --strict

echo "70128feae8427451498ba12835879e73c1a72a5f2b30154a01d09711d52f1567  $EMBEDDINGS" |
    sha256sum --check --strict

"$PYTHON" -B -u \
    "src/sequence/hybrid/$SCRIPT" \
    --input "$DATASET" \
    --embeddings "$EMBEDDINGS" \
    --feature-set esm_kmer \
    --context species \
    --mode sweep \
    --n-estimators "$N_ESTIMATORS" \
    --n-jobs "$SLURM_CPUS_PER_TASK"

"$PYTHON" -B - "$OUT" "$STANDARD" "$MODEL_ID" <<'PY'
import csv
import json
import math
import sys
from pathlib import Path

out = Path(sys.argv[1])
standard = Path(sys.argv[2])
model_id = sys.argv[3]

r = json.loads(
    (out / "metrics.json").read_text()
)

assert r["model_id"] == model_id
assert r["mode"] == "sweep"
assert r["context"] == "species"
assert r["feature_set"] == "esm_kmer"
assert r["kmer_size"] == 4
assert r["kmer_components"] == 256
assert r["random_state"] == 42
assert r["test_evaluated"] is False
assert "test" not in r["metrics"]

assert r["metrics"]["train"]["n"] == 27805
assert r["metrics"]["validation"]["n"] == 3467

rows = r["parameter_search"]

assert len(rows) == 6

for row in rows:
    assert row["n"] == 3467
    assert math.isfinite(row["mae"])

ranked = sorted(
    rows,
    key=lambda row: row["mae"],
)

assert math.isclose(
    ranked[0]["mae"],
    r["metrics"]["validation"]["mae"],
    rel_tol=0,
    abs_tol=1e-8,
)

with (standard / "validation_metrics_by_seed.csv").open() as f:
    standard_rows = list(csv.DictReader(f))

standard42 = next(
    x for x in standard_rows
    if int(x["seed"]) == 42
)

assert math.isclose(
    float(standard42["mae"]),
    rows[0]["mae"],
    rel_tol=0,
    abs_tol=1e-6,
)

print("STANDARD_SEED42_REPRODUCIBILITY: PASS")

print("\n===== TOP THREE CONFIGURATIONS =====")

for rank, row in enumerate(ranked[:3], 1):
    print("Rank:", rank)
    print(json.dumps(row, indent=2))

print("\nESM_KMER_TREE_SPECIES_SWEEP: PASS")
PY
