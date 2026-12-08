#!/bin/bash
#SBATCH --job-name=amd_scc_temp
#SBATCH --partition=pibu_el8
#SBATCH --array=0-1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=logs/qm/recovery/amd_scc_temp_%A_%a.out
#SBATCH --error=logs/qm/recovery/amd_scc_temp_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

ROOT=/data/users/dwalker/Research-Project
ENV=/data/users/dwalker/conda-envs/research-project
PYTHON="$ENV/bin/python"
XTB="$ENV/bin/xtb"

export PATH="$ENV/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

case "${SLURM_ARRAY_TASK_ID}" in
    0)
        PID=dbaasps_10646
        SOURCE="$ROOT/data/qm/msa_free/xtb_recovery/amd22_scc_opt_restart_v3_24h_loose/$PID/optimization/input.xyz"
        ;;
    1)
        PID=dbaasps_10391
        SOURCE="$ROOT/data/qm/msa_free/xtb_recovery/amd4_original_loose_scc_v1/$PID/input.xyz"
        ;;
    *)
        echo "Invalid array index" >&2
        exit 1
        ;;
esac

DEST="$ROOT/data/qm/msa_free/xtb_recovery/amd_scc_temperature_pilot_v1/$PID"

mkdir -p "$(dirname "$DEST")"
mkdir "$DEST"

# Verify chemical topology and obtain charge from the manifest.
export ROOT PID SOURCE

CHARGE=$("$PYTHON" - <<'PY'
import os
import csv
import sys
from pathlib import Path

root = Path(os.environ["ROOT"])
pid = os.environ["PID"]
source = Path(os.environ["SOURCE"])

sys.path.insert(
    0,
    str(root / "src/qm/xTB_DFT_production/scripts")
)

from audit_amd28_restart_topology_v2 import (
    build_topology,
    check_candidate,
    read_xyz,
)

manifest = (
    root / "artifacts/qm_xtb_recovery_20261009/"
    "msa_free_remaining_recovery_v1.csv"
)

with manifest.open(newline="") as f:
    matches = [
        row for row in csv.DictReader(f)
        if row["peptide_id"] == pid
        and row["group"] == "amd_only"
    ]

if len(matches) != 1:
    raise ValueError("Invalid AMD manifest match")

meta = matches[0]

if int(meta["multiplicity"]) != 1:
    raise ValueError("Unexpected multiplicity")

top, elements, original = build_topology(
    pid, meta["sequence"]
)

actual_elements, coords = read_xyz(source)

if elements != actual_elements:
    raise ValueError("Source atom order mismatch")

check_candidate(
    top, elements, original, coords,
    len(meta["sequence"])
)

print(meta["charge"])
PY
)

echo "Peptide=$PID Charge=$CHARGE"

mkdir "$DEST/1000K"
cp "$SOURCE" "$DEST/1000K/input.xyz"

cat > "$DEST/1000K/xcontrol" <<'EOF'
$scc
 maxiterations=2000
 broydamp=0.2
$end
EOF

cd "$DEST/1000K"

set +e
"$XTB" input.xyz \
    --gfn 2 \
    --chrg "$CHARGE" \
    --uhf 0 \
    --alpb water \
    --etemp 1000 \
    --input xcontrol \
    --parallel "$SLURM_CPUS_PER_TASK" \
    --iterations 2000 \
    --norestart \
    --sp \
    > xtb.out 2> xtb.err
RC=$?
set -e

echo "$RC" > exit_code.txt

if (( RC != 0 )) || \
   ! grep -Eiq "normal termination of xtb" xtb.out xtb.err; then
    echo "$PID: 1000 K SCC FAILED"
    exit 2
fi

echo "$PID: 1000 K SCC PASS"

if [[ ! -s xtbrestart ]]; then
    echo "$PID: No SCC restart file; 300 K test skipped"
    exit 3
fi

mkdir "$DEST/300K"
cp input.xyz xcontrol xtbrestart "$DEST/300K/"

cd "$DEST/300K"

set +e
"$XTB" input.xyz \
    --gfn 2 \
    --chrg "$CHARGE" \
    --uhf 0 \
    --alpb water \
    --etemp 300 \
    --input xcontrol \
    --parallel "$SLURM_CPUS_PER_TASK" \
    --iterations 2000 \
    --restart \
    --sp \
    > xtb.out 2> xtb.err
RC=$?
set -e

echo "$RC" > exit_code.txt

if (( RC == 0 )) && \
   grep -Eiq "normal termination of xtb" xtb.out xtb.err; then
    echo "$PID: 300 K SCC PASS"
else
    echo "$PID: 300 K SCC FAILED"
    exit 4
fi
