#!/usr/bin/env bash
#SBATCH --job-name=af3_ca_egnn
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/gnn/af3_ca_egnn_%j.out
#SBATCH --error=logs/gnn/af3_ca_egnn_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from Research-Project root}"
PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS=1
MODE="${1:-pilot}"

echo "===== AF3-Ca EGNN ====="
echo "Job: ${SLURM_JOB_ID:-unknown}; node: $(hostname); mode: $MODE"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
"$PYTHON" src/structure/tests/test_ca_egnn.py

case "$MODE" in
  pilot)
    # Same data/architecture; only edge sets differ. Pilot is NOT reportable.
    for GRAPH_MODE in spatial sequence_only; do
      "$PYTHON" -u src/structure/training/train_ca_egnn.py \
        --device cuda --pilot --epochs 3 --patience 3 \
        --batch-size 64 --width 128 --layers 3 --seeds 42 \
        --graph-mode "$GRAPH_MODE" \
        --output "artifacts/gnn/af3_ca/egnn/pilot_${GRAPH_MODE}"
    done
    ;;
  full_spatial|full_sequence_only)
    GRAPH_MODE="${MODE#full_}"
    "$PYTHON" -u src/structure/training/train_ca_egnn.py \
      --device cuda --epochs 100 --patience 12 \
      --batch-size 128 --width 128 --layers 3 \
      --seeds 42 123 456 789 2026 \
      --graph-mode "$GRAPH_MODE" \
      --output "artifacts/gnn/af3_ca/egnn/${GRAPH_MODE}_v1"
    ;;
  *) echo "Usage: $0 pilot|full_spatial|full_sequence_only" >&2; exit 2 ;;
esac

echo "===== EGNN FINISHED SUCCESSFULLY ====="
