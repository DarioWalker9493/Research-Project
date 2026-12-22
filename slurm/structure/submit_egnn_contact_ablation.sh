#!/bin/bash
#SBATCH --job-name=egnn_edge_ablation
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:h100:1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/gnn/egnn_edge_ablation_%j.out
#SBATCH --error=logs/gnn/egnn_edge_ablation_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT=/storage/homefs/dw18d007/Research-Project
cd "$PROJECT"

PYTHON=/storage/homefs/dw18d007/conda-envs/research-project/bin/python
TRAIN=src/structure/training/train_ca_egnn.py
BOOTSTRAP=src/structure/evaluation/bootstrap_ca_ensembles.py
BASE=artifacts/gnn/af3_ca
OUT="$BASE/egnn/controlled_contact_ablation_v1"

COMMON=(
  --labels "$BASE/af3_ca_mic_screen_pass.csv"
  --graphs "$BASE/ca_graphs.npz"
  --graph-summary "$BASE/ca_graph_summary.json"
  --device cuda
  --epochs 160
  --patience 20
  --seeds 42 123 456 789 2026
)

mkdir -p "$OUT"

# Pair A: hold spatial-sweep winner G0097 hyperparameters fixed.
# Existing spatial G0097 is not retrained.
echo '===== G0097 hyperparameters: NEW sequence_only EGNN ====='
"$PYTHON" "$TRAIN" "${COMMON[@]}" \
  --graph-mode sequence_only \
  --batch-size 64 --width 192 --layers 3 \
  --dropout 0.13163 --coord-step 0.21756 \
  --lr 0.001316875 --weight-decay 9.51111e-05 \
  --output "$OUT/G0097_sequence_only"

# Pair B: hold sequence-only-sweep winner G0037 hyperparameters fixed.
# Existing sequence_only G0037 is not retrained.
echo '===== G0037 hyperparameters: NEW spatial EGNN ====='
"$PYTHON" "$TRAIN" "${COMMON[@]}" \
  --graph-mode spatial \
  --batch-size 128 --width 128 --layers 2 \
  --dropout 0.10508 --coord-step 0.37506 \
  --lr 0.001419823 --weight-decay 0.0010875543 \
  --output "$OUT/G0037_spatial"

# Paired peptide-cluster bootstraps on validation only.
# --af3 = first comparison model (spatial), --sequence-edge = second (sequence_only).
echo '===== G0097: spatial vs sequence_only (same hyperparameters) ====='
"$PYTHON" "$BOOTSTRAP" \
  --af3 "$BASE/egnn/spatial_sweep_v1/final_five_seeds/G0097" \
  --sequence-edge "$OUT/G0097_sequence_only" \
  --output "$OUT/bootstrap_G0097_spatial_vs_sequence_only" \
  --replicates 5000 --seed 2026

echo '===== G0037: spatial vs sequence_only (same hyperparameters) ====='
"$PYTHON" "$BOOTSTRAP" \
  --af3 "$OUT/G0037_spatial" \
  --sequence-edge "$BASE/egnn/sequence_only_sweep_v1/final_five_seeds/G0037" \
  --output "$OUT/bootstrap_G0037_spatial_vs_sequence_only" \
  --replicates 5000 --seed 2026

echo '===== CONTROLLED EGNN CONTACT ABLATIONS COMPLETE ====='
