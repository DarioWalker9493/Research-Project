#!/bin/bash

#SBATCH --job-name=qm_prep_nacyl
#SBATCH --partition=pshort_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --array=0-156%100
#SBATCH --output=logs/qm/production/nacyl_prep_%A_%a.out
#SBATCH --error=logs/qm/production/nacyl_prep_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

mkdir -p "${PROJECT}/logs/qm/production"
cd "${PROJECT}"

"${PYTHON}" \
  src/qm/xTB_DFT_production/scripts/prepare_one_terminal_n_acyl.py \
  --task-id "${SLURM_ARRAY_TASK_ID}"
