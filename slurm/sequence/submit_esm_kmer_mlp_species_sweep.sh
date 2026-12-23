#!/bin/bash

#SBATCH --job-name=h60_esm_kmer_mlp_sweep
#SBATCH --partition=pgpu
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=2
#SBATCH --output=logs/sequence/h60_esm_kmer_mlp_sweep_%A_%a.out
#SBATCH --error=logs/sequence/h60_esm_kmer_mlp_sweep_%A_%a.err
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

OUT="artifacts/sequence/homology60_v1/sweep/esm_kmer_mlp/$CONTEXT"

test ! -e "$OUT"

echo "===== S12 ESM KMER MLP SPECIES SWEEP ====="
echo "Context: $CONTEXT"
echo "Device: CUDA"

nvidia-smi

"$PYTHON" -B - <<'PY'
import torch

assert torch.cuda.is_available()
assert torch.cuda.device_count() == 1

print("PyTorch:", torch.__version__)
print("CUDA:", torch.version.cuda)
print("GPU:", torch.cuda.get_device_name(0))

print("CUDA_ENVIRONMENT: PASS")
PY

echo "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970bfcd081fd5931f766311d7cbb27db35  $DATASET" |
    sha256sum --check --strict

echo "70128feae8427451498ba12835879e73c1a72a5f2b30154a01d09711d52f1567  $EMBEDDINGS" |
    sha256sum --check --strict


"$PYTHON" -B -u \
    src/sequence/hybrid/hybrid_esm_kmer_mlp.py \
    --input "$DATASET" \
    --embeddings "$EMBEDDINGS" \
    --context species \
    --mode sweep \
    --device cuda \
    --seed 42 \
    --batch-size 512 \
    --max-epochs 100 \
    --patience 10

"$PYTHON" -B - "$OUT" <<'PYQC'
import json
import math
import sys
from pathlib import Path

out = Path(sys.argv[1])

r = json.loads(
    (out / "metrics.json").read_text()
)

standard = json.loads(
    Path(
        "artifacts/sequence/homology60_v1/"
        "standard/esm_kmer_mlp/species/seed_42/metrics.json"
    ).read_text()
)

assert r["model_id"] == "S12"
assert r["kmer_range"] == [4, 4]
assert r["kmer_components"] == 256
assert r["mode"] == "sweep"
assert r["context"] == "species"
assert r["seed"] == 42
assert r["device"] == "cuda"
assert r["test_evaluated"] is False

assert r["metrics"]["train"]["n"] == 27805
assert r["metrics"]["validation"]["n"] == 3467
assert "test" not in r["metrics"]

assert r["input_sha256"] == standard["input_sha256"]
assert r["embedding_sha256"] == standard["embedding_sha256"]
assert r["script_sha256"] == standard["script_sha256"]

rows = r["configuration_search"]

assert len(rows) == 4
assert {row["config_index"] for row in rows} == {1, 2, 3, 4}

for row in rows:
    assert row["n"] == 3467
    assert math.isfinite(row["mae"])

first = next(
    row for row in rows
    if row["config_index"] == 1
)

assert math.isclose(
    first["mae"],
    standard["metrics"]["validation"]["mae"],
    rel_tol=0,
    abs_tol=1e-5,
)

print("STANDARD_SEED42_REPRODUCIBILITY: PASS")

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

print("\n===== MLP CONFIGURATION RANKING =====")

for rank, row in enumerate(ranked, 1):
    print("\nRank:", rank)
    print(json.dumps(row, indent=2))

print("\nESM_KMER_MLP_SPECIES_SWEEP: PASS")
PYQC
