#!/bin/bash

#SBATCH --job-name=h60_esm_kmer_mlp_refine
#SBATCH --partition=pgpu
#SBATCH --gres=gpu:nvidia_l40s:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-2
#SBATCH --output=logs/sequence/h60_esm_kmer_mlp_refine_%A_%a.out
#SBATCH --error=logs/sequence/h60_esm_kmer_mlp_refine_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=4
export MKL_NUM_THREADS=4
export PYTHONDONTWRITEBYTECODE=1

PYTHON=".venv/bin/python"

CONTEXT=species
RANK=$((SLURM_ARRAY_TASK_ID + 1))

CONFIG_INDEX=$("$PYTHON" -B - "$RANK" <<'PYRANK'
import json
import sys
from pathlib import Path

rank = int(sys.argv[1])

r = json.loads(
    Path(
        "artifacts/sequence/homology60_v1/"
        "sweep/esm_kmer_mlp/species/metrics.json"
    ).read_text()
)

assert r["test_evaluated"] is False

ranked = sorted(
    r["configuration_search"],
    key=lambda row: row["mae"],
)

print(ranked[rank - 1]["config_index"])
PYRANK
)

SEEDS=(42 123 456 789 2026)

DATASET="dataset/split/homology_split/mic_observations.csv"
EMBEDDINGS="artifacts/embeddings/esm2_t30_150M_mean.npz"

OUT="artifacts/sequence/homology60_v1/refine/esm_kmer_mlp/$CONTEXT/config_$CONFIG_INDEX"

test ! -e "$OUT"

echo "===== S12 ESM KMER MLP SPECIES REFINEMENT ====="
echo "Context: $CONTEXT"
echo "Rank: $RANK"
echo "Configuration: $CONFIG_INDEX"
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

for SEED in "${SEEDS[@]}"; do

    echo "===== SEED $SEED ====="

    "$PYTHON" -B -u \
        src/sequence/hybrid/hybrid_esm_kmer_mlp.py \
        --input "$DATASET" \
        --embeddings "$EMBEDDINGS" \
        --context "$CONTEXT" \
        --mode refine \
        --config-index "$CONFIG_INDEX" \
        --device cuda \
        --seed "$SEED" \
        --batch-size 512 \
        --max-epochs 100 \
        --patience 10

done

"$PYTHON" -B - "$OUT" "$CONTEXT" "$CONFIG_INDEX" "$RANK" <<'PY'
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from src.sequence.hybrid.hybrid_esm_kmer_mlp import calculate_metrics

out = Path(sys.argv[1])
context = sys.argv[2]
config_index = int(sys.argv[3])
rank = int(sys.argv[4])

seeds = [42, 123, 456, 789, 2026]
metric_names = ("mae", "rmse", "r2", "spearman")

runs = []
predictions = []
keys = None

for seed in seeds:

    directory = out / f"seed_{seed}"

    r = json.loads(
        (directory / "metrics.json").read_text()
    )

    assert r["model_id"] == "S12"
    assert r["mode"] == "refine"
    assert r["seed"] == seed
    assert r["context"] == context
    assert r["kmer_range"] == [4, 4]
    assert r["kmer_components"] == 256
    assert r["device"] == "cuda"
    assert r["test_evaluated"] is False

    assert r["metrics"]["train"]["n"] == 27805
    assert r["metrics"]["validation"]["n"] == 3467
    assert "test" not in r["metrics"]

    assert len(r["configuration_search"]) == 1
    assert r["configuration_search"][0]["config_index"] == config_index

    assert (directory / "model.pt").is_file()
    assert (directory / "preprocessing.joblib").is_file()

    pred = pd.read_csv(
        directory / "validation_predictions.csv"
    )

    assert len(pred) == 3467
    assert np.isfinite(pred["prediction"]).all()

    current_keys = pred.drop(columns="prediction")

    if keys is None:
        keys = current_keys.copy()
        reference = r
    else:
        assert keys.equals(current_keys)
        assert r["best_configuration"] == reference["best_configuration"]
        assert r["input_sha256"] == reference["input_sha256"]
        assert r["embedding_sha256"] == reference["embedding_sha256"]
        assert r["script_sha256"] == reference["script_sha256"]

    predictions.append(
        pred["prediction"].to_numpy()
    )

    runs.append({
        "seed": seed,
        "best_epoch": r["best_epoch"],
        **r["metrics"]["validation"],
    })

sweep = json.loads(
    Path(
        "artifacts/sequence/homology60_v1/"
        "sweep/esm_kmer_mlp/species/metrics.json"
    ).read_text()
)

candidate = next(
    row for row in sweep["configuration_search"]
    if row["config_index"] == config_index
)

assert np.isclose(
    runs[0]["mae"],
    candidate["mae"],
    rtol=0,
    atol=1e-5,
)

print("STAGE1_SEED42_REPRODUCIBILITY: PASS")

table = pd.DataFrame(runs)

table.to_csv(
    out / "validation_metrics_by_seed.csv",
    index=False,
)

matrix = np.stack(predictions)
ensemble = matrix.mean(axis=0)

y = keys["log10_mic_ug_ml"].to_numpy()

ensemble_metrics = calculate_metrics(y, ensemble)

for seed, pred in zip(seeds, predictions):
    keys[f"prediction_seed_{seed}"] = pred

keys["prediction_mean"] = ensemble

keys["prediction_sd_across_seeds"] = (
    matrix.std(axis=0, ddof=1)
)

keys.to_csv(
    out / "validation_deep_ensemble_predictions.csv",
    index=False,
)

summary = {
    "model_id": "S12",
    "model_type": "frozen_esm2_mean_kmer_svd_mlp",
    "mode": "refine",
    "config_index": config_index,
    "candidate_rank": rank,
    "context": context,
    "deterministic": False,
    "parameters": reference["best_configuration"],
    "device": "cuda",
    "gpu": torch.cuda.get_device_name(0),
    "torch_version": str(torch.__version__),
    "cuda_version": torch.version.cuda,
    "embedding_dimension": 640,
    "kmer_range": [4, 4],
    "kmer_components": 256,
    "kmer_explained_variance": reference["kmer_explained_variance"],
    "seeds": seeds,
    "num_seeds": 5,
    "unique_fits": 5,
    "train_observations": 27805,
    "validation_observations": 3467,
    "mean_validation_metrics": {
        k: float(table[k].mean())
        for k in metric_names
    },
    "sd_validation_metrics": {
        k: float(table[k].std(ddof=1))
        for k in metric_names
    },
    "mean_validation_mae": float(
        table["mae"].mean()
    ),
    "sd_validation_mae_across_seeds": float(
        table["mae"].std(ddof=1)
    ),
    "ensemble_validation_metrics": ensemble_metrics,
    "input_sha256": reference["input_sha256"],
    "embedding_sha256": reference["embedding_sha256"],
    "script_sha256": reference["script_sha256"],
    "test_evaluated": False,
}

(out / "validation_summary.json").write_text(
    json.dumps(summary, indent=2) + chr(10)
)

print(json.dumps(summary, indent=2))
print("ESM_KMER_MLP_SPECIES_REFINE: PASS")
PY
