#!/bin/bash
#SBATCH --job-name=xtb_frames
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=logs/qm/production/orca_frame_recovery_%j.out
#SBATCH --error=logs/qm/production/orca_frame_recovery_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch
set -euo pipefail
PROJECT=/data/users/dwalker/Research-Project
PYTHON=/data/users/dwalker/conda-envs/research-project/bin/python
MODE="${1:?Usage: sbatch $0 completed|timeout}"
if [[ "$MODE" != 'completed' && "$MODE" != 'timeout' ]]; then
  echo "ERROR: invalid mode: $MODE" >&2
  exit 2
fi
cd "$PROJECT"
exec "$PYTHON" -u src/qm/xTB_DFT_production/scripts/recover_orca_trajectory_frames.py --mode "$MODE"
