#!/usr/bin/env bash
# FULL-MSA PRODUCTION: ORCA 6.1.1 native GFN2-xTB (NOT standalone xTB)
# All 1225 frozen candidates. TightOpt production; LooseOpt reserved for recovery.
# Uniform method; preserve failed standalone history.
#SBATCH --job-name=fullmsa_orca_gfn2
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --array=0-1224%25
#SBATCH --output=logs/qm/production/fullmsa_orca_gfn2_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_orca_gfn2_%A_%a.err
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
export ORCA_TIMEOUT_SECONDS=82800  # 23 hours, before SLURM 24h walltime

cd "$PROJECT"
[[ -x "$PYTHON" && -x "${ORCA_DIR}/orca" ]] || {
  echo 'Missing Python or ORCA executable' >&2; exit 2;
}
: "${SLURM_ARRAY_TASK_ID:?SLURM array index required}"

echo "ORCA_NATIVE_FULL_MSA_PRODUCTION job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} "
echo "node=$(hostname) start=$(date -Is) mpi_ranks=${SLURM_NTASKS}"
"$PYTHON" -u src/qm/xTB_DFT_production/scripts/run_full_msa_orca_native_gfn2_v1.py \
    --task-id "$SLURM_ARRAY_TASK_ID"
echo "ORCA_TASK_FINISHED $(date -Is)"
