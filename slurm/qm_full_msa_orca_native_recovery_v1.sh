#!/usr/bin/env bash
# FULL-MSA ORCA Native-GFN2-xTB TightOpt RESTART
# Subset array indices map to a frozen recovery manifest (not original task IDs).
# Original production 21739840 and 320 successful outputs remain untouched.
#SBATCH --job-name=fullmsa_orca_recovery_v1
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/qm/production/fullmsa_orca_rec_v1_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_orca_rec_v1_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch
set -euo pipefail
PROJECT=/data/users/dwalker/Research-Project
PYTHON=/data/users/dwalker/conda-envs/research-project/bin/python
MPI_DIR=/data/users/dwalker/software/openmpi/4.1.8
ORCA_DIR=/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg
export PATH="${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export ORCA_TIMEOUT_SECONDS=82800
cd "$PROJECT"
[[ -x "$PYTHON" && -x "${ORCA_DIR}/orca" ]] || { echo 'Missing Python or ORCA'; exit 2; }
: "${SLURM_ARRAY_TASK_ID:?SLURM array index required}"
echo "START ORCA_NATIVE_RECOVERY_V1 job=$SLURM_JOB_ID task=$SLURM_ARRAY_TASK_ID node=$(hostname) date=$(date -Is)"
"$PYTHON" -u src/qm/xTB_DFT_production/scripts/plan_run_full_msa_orca_recovery_v1.py \
  --task-id "$SLURM_ARRAY_TASK_ID"
echo "FINISH ORCA_NATIVE_RECOVERY_V1 date=$(date -Is)"
