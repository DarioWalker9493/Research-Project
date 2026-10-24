#!/bin/bash
#SBATCH --partition=pibu_el8
#SBATCH --job-name=amd_amid_v1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/qm/production/amd_amid_v1_%A_%a.out
#SBATCH --error=logs/qm/production/amd_amid_v1_%A_%a.err

set -euo pipefail

cd /data/users/dwalker/Research-Project

PY="/data/users/dwalker/conda-envs/research-project/bin/python"
SCRIPT="src/qm/xTB_DFT_production/scripts/prepare_amd_linear_recovery_inputs.py"
MANIFEST="artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv"

PID="$("$PY" - "$MANIFEST" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv
import sys

with open(sys.argv[1], newline="") as f:
    rows = list(csv.DictReader(f))

i = int(sys.argv[2])

assert len(rows) == 47
assert len({r["peptide_id"] for r in rows}) == 47
assert 0 <= i < len(rows)
assert "dbaasps_11379" not in {r["peptide_id"] for r in rows}

print(rows[i]["peptide_id"])
PY
)"

OUT="data/qm/msa_free/conformer_recovery/$PID/amidated_v1"

if [[ -e "$OUT" ]]; then
    echo "Refusing to overwrite: $OUT" >&2
    exit 1
fi

echo "Preparing peptide: $PID"

"$PY" "$SCRIPT" --peptide-id "$PID"

echo "AMIDATION TASK COMPLETE: $PID"
