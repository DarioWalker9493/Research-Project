#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_orca_v6_2
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --array=0-48%49
#SBATCH --exclude=binfservas22
#SBATCH --output=logs/qm/production/fullmsa_orca_v6_2_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_orca_v6_2_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

PY=/data/users/dwalker/conda-envs/research-project/bin/python
ORCA_DIR=/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg
MPI_DIR=/data/users/dwalker/software/openmpi/4.1.8

RUNNER=src/qm/xTB_DFT_production/scripts/plan_run_full_msa_orca_recovery_v6_2.py

export PATH="${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${LD_LIBRARY_PATH:-}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export ORCA_TIMEOUT_SECONDS=82800

[[ -x "$PY" && -x "$ORCA_DIR/orca" && -s "$RUNNER" ]] || {
    echo "Missing Python/ORCA/runner" >&2
    exit 2
}

: "${SLURM_ARRAY_TASK_ID:?SLURM array task ID required}"

echo "V6.2 START job=$SLURM_JOB_ID task=$SLURM_ARRAY_TASK_ID host=$(hostname)"

exec "$PY" -u "$RUNNER" \
  --task-id "$SLURM_ARRAY_TASK_ID"
