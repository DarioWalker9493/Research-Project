#!/bin/bash
#SBATCH --job-name=egnn_bootstrap
#SBATCH --partition=epyc2
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=logs/gnn/egnn_bootstrap_%j.out
#SBATCH --error=logs/gnn/egnn_bootstrap_%j.err

set -euo pipefail

cd /storage/homefs/dw18d007/Research-Project

PYTHON=/storage/homefs/dw18d007/conda-envs/research-project/bin/python
SCRIPT=src/structure/evaluation/bootstrap_ca_ensembles.py
BASE=artifacts/gnn/af3_ca

EGNN_SP=$BASE/egnn/spatial_sweep_v1/final_five_seeds/G0097
EGNN_SEQ=$BASE/egnn/sequence_only_sweep_v1/final_five_seeds/G0037
CONTACT=$BASE/spatial_sweep_v2/final_five_seeds/G0172
SEQ_EDGE=$BASE/sequence_edge_sweep_v2/final_five_seeds/L0003

OUT=$BASE/egnn/bootstrap_comparison_v1
mkdir -p "$OUT"

run_bootstrap() {
    local name="$1"
    local model_a="$2"
    local model_b="$3"

    echo "===== $name ====="

    "$PYTHON" "$SCRIPT" \
        --af3 "$model_a" \
        --sequence-edge "$model_b" \
        --output "$OUT/$name" \
        --replicates 5000 \
        --seed 2026
}

run_bootstrap "egnn_spatial_vs_egnn_sequence" \
    "$EGNN_SP" "$EGNN_SEQ"

run_bootstrap "egnn_spatial_vs_contact_gnn" \
    "$EGNN_SP" "$CONTACT"

run_bootstrap "egnn_spatial_vs_sequence_edge_gnn" \
    "$EGNN_SP" "$SEQ_EDGE"

echo "===== ALL BOOTSTRAPS COMPLETED ====="
