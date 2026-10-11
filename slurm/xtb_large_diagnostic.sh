#!/bin/bash
#SBATCH --job-name=xtb_large_diag
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --array=0-2
#SBATCH --output=logs/qm/xtb_large_diag_%A_%a.out
#SBATCH --error=logs/qm/xtb_large_diag_%A_%a.err

set -euo pipefail

XTB="/data/users/dwalker/conda-envs/research-project/bin/xtb"
PROJECT="/data/users/dwalker/Research-Project"

SRC="${PROJECT}/data/qm/msa_free/xtb/gfn2_alpb_water/dbaaspr_10049/input.xyz"
ROOT="${PROJECT}/data/qm/msa_free/xtb/recovery_diagnostics/dbaaspr_10049"

mkdir -p "$ROOT"

case "$SLURM_ARRAY_TASK_ID" in
    0)
        NAME="gfn2_alpb_sp"
        ARGS=(--gfn 2 --chrg 6 --uhf 0 --alpb water)
        ;;
    1)
        NAME="gfn2_gas_sp"
        ARGS=(--gfn 2 --chrg 6 --uhf 0)
        ;;
    2)
        NAME="gfn1_alpb_sp"
        ARGS=(--gfn 1 --chrg 6 --uhf 0 --alpb water)
        ;;
esac

DIR="${ROOT}/${NAME}"
mkdir -p "$DIR"
cp "$SRC" "${DIR}/input.xyz"
cd "$DIR"

echo "Test: $NAME"
echo "Started: $(date)"

set +e
"$XTB" input.xyz \
    "${ARGS[@]}" \
    --parallel "$SLURM_CPUS_PER_TASK" \
    > xtb.out 2>&1
RC=$?
set -e

echo "$RC" > exit_code.txt
echo "Finished: $(date)"
echo "Exit code: $RC"

exit "$RC"
