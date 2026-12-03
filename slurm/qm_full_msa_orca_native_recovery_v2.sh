#!/usr/bin/env bash
# Full-MSA ORCA-native GFN2-xTB recovery v2: 192 interrupted cases, TightOpt.
#SBATCH --job-name=fullmsa_orca_r2
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --array=0-191%191
#SBATCH --output=logs/qm/production/fullmsa_orca_r2_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_orca_r2_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch
set -euo pipefail
PROJECT=/data/users/dwalker/Research-Project
PYTHON=/data/users/dwalker/conda-envs/research-project/bin/python
ORCA_DIR=/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg
MPI_DIR=/data/users/dwalker/software/openmpi/4.1.8
export PATH="${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export ORCA_TIMEOUT_SECONDS=82800
cd "$PROJECT"
[[ -x "$PYTHON" && -x "$ORCA_DIR/orca" ]] || { echo 'Missing ORCA/Python' >&2; exit 2; }
: "${SLURM_ARRAY_TASK_ID:?Submit as Slurm array}"
exec "$PYTHON" -u src/qm/xTB_DFT_production/scripts/plan_run_full_msa_orca_recovery_v2.py \
    --task-id "$SLURM_ARRAY_TASK_ID"
