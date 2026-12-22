#!/usr/bin/env bash
#SBATCH --job-name=af3_ca_egnn_sw
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/gnn/af3_ca_egnn_sweep_%x_%j.out
#SBATCH --error=logs/gnn/af3_ca_egnn_sweep_%x_%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from Research-Project root}"
PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS=1

MODE="${1:?Usage: sbatch slurm/structure/submit_af3_ca_egnn_sweep.sh spatial|sequence_only}"
case "$MODE" in
  spatial|sequence_only) ;;
  *) echo "Invalid EGNN graph mode: $MODE" >&2; exit 2 ;;
esac

OUT="artifacts/gnn/af3_ca/egnn/${MODE}_sweep_v1"

echo "===== AF3 C-alpha EGNN H100 sweep ====="
echo "Job=${SLURM_JOB_ID:-unknown}, mode=$MODE, host=$(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
"$PYTHON" -u src/structure/tests/test_ca_egnn.py
"$PYTHON" -u src/structure/training/sweep_ca_egnn.py \
  --device cuda \
  --graph-mode "$MODE" \
  --global-trials 200 \
  --local-trials 120 \
  --top-k 6 \
  --screen-epochs 100 \
  --screen-patience 12 \
  --final-epochs 160 \
  --final-patience 20 \
  --search-hours 6.0 \
  --total-hours 11.65 \
  --screen-trial-minutes 25 \
  --final-trial-minutes 55 \
  --output "$OUT"

echo "===== EGNN SWEEP FINISHED ====="
