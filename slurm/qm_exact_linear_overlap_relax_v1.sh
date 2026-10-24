#!/bin/bash
#SBATCH --job-name=exact_linear_relax
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --array=0-13%4
#SBATCH --output=logs/qm/production/exact_linear_relax_%A_%a.out
#SBATCH --error=logs/qm/production/exact_linear_relax_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

MANIFEST="$PROJECT/artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv"

SCRIPT="$PROJECT/src/qm/xTB_DFT_production/scripts/relax_exact_linear_recovery_conformers.py"

cd "$PROJECT"

PEPTIDE_ID="$("$PYTHON" - "$MANIFEST" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv
import sys

manifest = sys.argv[1]
index = int(sys.argv[2])

with open(manifest, newline="") as f:
    rows = list(csv.DictReader(f))

if len(rows) != 14:
    raise RuntimeError("Expected 14 peptides")

if [int(row["array_index"]) for row in rows] != list(range(14)):
    raise RuntimeError("Unexpected array index mapping")

if not 0 <= index < len(rows):
    raise IndexError(index)

print(rows[index]["peptide_id"])
PY
)"

echo "START: $(date -Is)"
echo "JOB=${SLURM_JOB_ID}"
echo "TASK=${SLURM_ARRAY_TASK_ID}"
echo "PEPTIDE=${PEPTIDE_ID}"

"$PYTHON" "$SCRIPT" --peptide-id "$PEPTIDE_ID"

echo "END: $(date -Is)"
