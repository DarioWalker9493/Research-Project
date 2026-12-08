#!/usr/bin/env bash
#SBATCH --job-name=amd5_300k
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=logs/qm/recovery/amd5_300k_%j.out
#SBATCH --error=logs/qm/recovery/amd5_300k_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

BASE="data/qm/msa_free/xtb_recovery/amd5_restart_probe_v1/dbaasps_10646"
DEST="$BASE/continuation_300K"

if [[ ! -s "$BASE/xtbrestart" ]]; then
    echo "FATAL: 1000K SCC restart missing" >&2
    exit 2
fi

if [[ -e "$DEST" ]]; then
    echo "FATAL: output already exists" >&2
    exit 2
fi

mkdir "$DEST"

cp "$BASE/input.xyz" "$DEST/input.xyz"
cp "$BASE/xtbrestart" "$DEST/xtbrestart"

cat > "$DEST/xcontrol" <<'EOF'
$scc
 maxiterations=2000
 broydamp=0.2
$end
EOF

cd "$DEST"

XTB="/data/users/dwalker/conda-envs/research-project/bin/xtb"

set +e

"$XTB" input.xyz \
    --gfn 2 \
    --chrg 14 \
    --uhf 0 \
    --alpb water \
    --parallel 4 \
    --etemp 300 \
    --iterations 2000 \
    --input xcontrol \
    --restart \
    --sp \
    > xtb.out 2> xtb.err

RC=$?

set -e

echo "XTB_RETURN_CODE=$RC"

grep -i -E "restarted\?|electronic temp" xtb.out || true

if grep -qi "normal termination of xtb" xtb.out xtb.err; then
    echo "NORMAL_TERMINATION=YES"
else
    echo "NORMAL_TERMINATION=NO"
fi

if [[ -s xtbrestart ]]; then
    echo "RESTART_300K_PRESENT=YES"
else
    echo "RESTART_300K_PRESENT=NO"
fi

if [[ "$RC" -eq 0 ]] \
   && grep -qi "normal termination of xtb" xtb.out xtb.err \
   && grep -Eiq "restarted\?[[:space:]]*true" xtb.out \
   && [[ -s xtbrestart ]]; then
    echo "AMD5_300K_RESTART_PASS"
else
    echo "AMD5_300K_RESTART_REVIEW"
    exit 3
fi
