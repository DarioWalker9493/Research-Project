#!/usr/bin/env bash
#SBATCH --job-name=bb_contact_sw
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:h100:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/gnn/bb_contact_sweep_%x_%j.out
#SBATCH --error=logs/gnn/bb_contact_sweep_%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail
PROJECT="/storage/homefs/dw18d007/Research-Project"
PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"
cd "$PROJECT"
MODE="${1:?Usage: sbatch slurm/structure/submit_af3_backbone_gnn_sweep.sh bond_only|spatial}"
case "$MODE" in
    bond_only|spatial) ;;
    *) echo "Invalid backbone mode: $MODE" >&2; exit 2 ;;
esac

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS=1
export PYTHONUNBUFFERED=1

OUT="artifacts/gnn/af3_backbone/contact_gnn/${MODE}_sweep_v1"
echo "===== AF3 BACKBONE CONTACT GNN SWEEP ====="
echo "Job=$SLURM_JOB_ID; mode=$MODE; host=$(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

# Fast structural/model check before starting the costly search.
"$PYTHON" -u src/structure/tests/test_backbone_gnn.py
"$PYTHON" -u src/structure/training/sweep_backbone_gnn.py \
    --device cuda \
    --graph-mode "$MODE" \
    --global-trials 180 \
    --local-trials 80 \
    --top-k 6 \
    --screen-epochs 70 \
    --screen-patience 10 \
    --final-epochs 150 \
    --final-patience 20 \
    --search-hours 7.25 \
    --total-hours 11.65 \
    --screen-trial-minutes 16 \
    --final-trial-minutes 70 \
    --output "$OUT"

echo "===== BACKBONE CONTACT SWEEP FINISHED: $MODE ====="
