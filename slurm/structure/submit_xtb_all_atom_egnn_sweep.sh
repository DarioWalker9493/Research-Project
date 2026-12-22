#!/usr/bin/env bash
#SBATCH --job-name=xtb_egnn_sweep
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:h100:1
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=logs/gnn/xtb_all_atom_egnn_sweep_%j.out
#SBATCH --error=logs/gnn/xtb_all_atom_egnn_sweep_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:?Submit from Research-Project root}"

PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"

MODE="${1:?Usage: sbatch submit_xtb_all_atom_egnn_sweep.sh bond_only|spatial}"

case "$MODE" in
    bond_only|spatial) ;;
    *)
        echo "Invalid graph mode: $MODE" >&2
        exit 2
        ;;
esac

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS=1

OUT="artifacts/gnn/xtb_all_atom/egnn/${MODE}_sweep_v1"

echo "===== XTB ALL-ATOM EGNN SWEEP ====="
echo "Job: ${SLURM_JOB_ID:-unknown}"
echo "Mode: $MODE"
echo "Node: $(hostname)"
echo "Output: $OUT"

nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

# Architecture and equivariance tests
"$PYTHON" -u src/structure/tests/test_xtb_all_atom_egnn.py

# Validation-only hyperparameter optimization
"$PYTHON" -u src/structure/training/sweep_xtb_all_atom_egnn.py \
    --device cuda \
    --graph-mode "$MODE" \
    --global-trials 150 \
    --local-trials 100 \
    --top-k 6 \
    --screen-epochs 100 \
    --screen-patience 12 \
    --final-epochs 160 \
    --final-patience 20 \
    --search-hours 12.0 \
    --total-hours 23.65 \
    --screen-trial-minutes 90 \
    --final-trial-minutes 240 \
    --output "$OUT"

echo "===== XTB EGNN SWEEP FINISHED ====="
