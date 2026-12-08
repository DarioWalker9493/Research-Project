#!/usr/bin/env bash
#SBATCH --job-name=msa_clash_repair
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=0-9%5
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=logs/qm/recovery/msa_clash_%A_%a.out
#SBATCH --error=logs/qm/recovery/msa_clash_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

/data/users/dwalker/conda-envs/research-project/bin/python -u \
  src/qm/xTB_DFT_production/scripts/repair_msa_free_terminal_clashes_v1.py \
  "${SLURM_ARRAY_TASK_ID}"
