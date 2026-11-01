#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_relax81
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --array=0-80%6
#SBATCH --output=logs/qm/production/fullmsa_relax81_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_relax81_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

(
    cd artifacts/qm_full_msa

    sha256sum -c full_msa_severe_recovery_plan_v1.sha256

    sha256sum -c full_msa_remaining32_torsion_screen_v1.sha256

    sha256sum -c full_msa_severe_relaxed_independent_qc_v2.sha256
)

/data/users/dwalker/conda-envs/research-project/bin/python -u \
  src/qm/xTB_DFT_production/scripts/relax_full_msa_screen27_v1.py \
  --index "$SLURM_ARRAY_TASK_ID"
