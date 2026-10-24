#!/bin/bash
#SBATCH --job-name=exact_linear_conf
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --array=0-12%4
#SBATCH --output=logs/qm/production/exact_linear_conf_%A_%a.out
#SBATCH --error=logs/qm/production/exact_linear_conf_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

MANIFEST="${PROJECT}/artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv"

GENERATOR="${PROJECT}/src/qm/xTB_DFT_production/scripts/generate_exact_linear_recovery_conformers.py"

cd "$PROJECT"

# Select the 13 unmodified peptides, excluding the completed pilot.
PEPTIDE_ID="$("$PYTHON" - "$MANIFEST" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv
import sys

manifest = sys.argv[1]
index = int(sys.argv[2])

with open(manifest, newline="") as f:
    rows = list(csv.DictReader(f))

ids = [r["peptide_id"] for r in rows]

if len(ids) != 14 or len(set(ids)) != 14:
    raise RuntimeError("Expected 14 unique peptides")

if "dbaasps_5036" not in ids:
    raise RuntimeError("Pilot missing from manifest")

remaining = [pid for pid in ids if pid != "dbaasps_5036"]

if len(remaining) != 13:
    raise RuntimeError("Expected 13 remaining peptides")

print(remaining[index])
PY
)"

OUT="${PROJECT}/data/qm/msa_free/exact_linear_recovery/${PEPTIDE_ID}/linear_v1"

if [[ -e "$OUT" ]]; then
    echo "ERROR: Output already exists: $OUT" >&2
    exit 2
fi

echo "===== EXACT LINEAR CONFORMER RECOVERY ====="
echo "Job ID: ${SLURM_JOB_ID}"
echo "Array index: ${SLURM_ARRAY_TASK_ID}"
echo "Peptide: ${PEPTIDE_ID}"
echo "Start: $(date -Is)"

"$PYTHON" "$GENERATOR" \
    --peptide-id "$PEPTIDE_ID" \
    --candidates 5

# Require all five PDB candidates and a completed manifest.
test -s "$OUT/manifest.csv"

for i in 01 02 03 04 05; do
    test -s "$OUT/candidate_${i}/linear.pdb"
    test -s "$OUT/candidate_${i}/linear.xyz"
done

echo "===== GENERATION PASS ====="
echo "Peptide: ${PEPTIDE_ID}"
echo "End: $(date -Is)"
