#!/bin/bash

#SBATCH --job-name=xtb_sp_prod
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/qm/production/%x_%A_%a.out
#SBATCH --error=logs/qm/production/%x_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"

PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

export ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"

MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"

module purge
module load GCC/10.3.0

export PATH="${ORCA_DIR}:${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${ORCA_DIR}:${LD_LIBRARY_PATH:-}"

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

export PYTHONNOUSERSITE=1
export PYTHONDONTWRITEBYTECODE=1
export XTB_SP_MODE=production

: "${XTB_SP_MAXCORE_MB:?Missing MaxCore configuration}"
: "${SLURM_ARRAY_TASK_ID:?Missing array task ID}"

unset PYTHONPATH PYTHONHOME

cd "$PROJECT"

echo "===== ORCA NATIVE GFN2-xTB SINGLE POINT ====="

hostname

echo "Scratch: ${SCRATCH}"

df -h "$SCRATCH"

"$PYTHON" -B -u \
    src/qm/xtb_singlepoint/scripts/run_xtb_singlepoint.py
