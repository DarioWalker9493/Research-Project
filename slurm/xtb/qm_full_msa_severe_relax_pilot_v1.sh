#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_relax_pilot
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --array=0-8%3
#SBATCH --output=logs/qm/production/fullmsa_relax_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_relax_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

/data/users/dwalker/conda-envs/research-project/bin/python -u \
  src/qm/xTB_DFT_production/scripts/relax_full_msa_severe_pilot_v1.py \
  --index "$SLURM_ARRAY_TASK_ID"
