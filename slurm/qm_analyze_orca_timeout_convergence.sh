#!/bin/bash
#SBATCH --job-name=xtb_conv_qc
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=02:00:00
#SBATCH --output=logs/qm/production/orca_timeout_convergence_%j.out
#SBATCH --error=logs/qm/production/orca_timeout_convergence_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch
set -euo pipefail
cd /data/users/dwalker/Research-Project
PYTHON_BIN=/data/users/dwalker/conda-envs/research-project/bin/python
if [[ ! -x "$PYTHON_BIN" ]]; then
    echo "Cannot locate project Python: $PYTHON_BIN" >&2
    exit 1
fi
"$PYTHON_BIN" -u src/qm/xTB_DFT_production/scripts/analyze_orca_timeout_convergence.py --job-id 19516671
