#!/bin/bash
#SBATCH --job-name=af3_disulfide_qc
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=logs/alphafold3/%x_%j.out
#SBATCH --error=logs/alphafold3/%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

# ============================================================
# Paths
# ============================================================

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"

PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"

SCRIPT="${PROJECT_DIR}/src/structure/check_af3_disulfides.py"

OUTPUT="${PROJECT_DIR}/artifacts/alphafold3/af3_disulfide_topology_report.csv"

BOND_OUTPUT="${PROJECT_DIR}/artifacts/alphafold3/af3_disulfide_bonds.csv"

cd "$PROJECT_DIR"

mkdir -p artifacts/alphafold3

# ============================================================
# Job information
# ============================================================

echo "============================================================"
echo "AlphaFold 3 - Disulfide Topology QC"
echo "============================================================"
echo "Date:        $(date)"
echo "Host:        $(hostname)"
echo "Job ID:      ${SLURM_JOB_ID}"
echo "CPUs:        ${SLURM_CPUS_PER_TASK}"
echo "Python:      ${PYTHON}"
echo "Peptides:    1482"
echo "Output:      ${OUTPUT}"
echo "Bond output: ${BOND_OUTPUT}"
echo "============================================================"

# ============================================================
# Validate inputs and environment
# ============================================================

test -x "$PYTHON"
test -f "$SCRIPT"
test -f data/processed/af3_structure_manifest.csv
test -f artifacts/alphafold3/af3_quality_report.csv

"$PYTHON" -c "from Bio.PDB.MMCIF2Dict import MMCIF2Dict"

# ============================================================
# Run disulfide topology QC
# ============================================================

START_TIME=$(date +%s)

srun "$PYTHON" -u "$SCRIPT" \
    --output "$OUTPUT" \
    --bond-output "$BOND_OUTPUT" \
    --ss-min 1.7 \
    --ss-max 2.5

END_TIME=$(date +%s)

# ============================================================
# Validate results
# ============================================================

test -s "$OUTPUT"
test -s "$BOND_OUTPUT"

"$PYTHON" - "$OUTPUT" "$BOND_OUTPUT" <<'PY'
import csv
import sys
from collections import Counter

with open(sys.argv[1], newline="") as f:
    rows = list(csv.DictReader(f))

with open(sys.argv[2], newline="") as f:
    bonds = list(csv.DictReader(f))

assert len(rows) == 1482, (
    f"Expected 1482 peptides, found {len(rows)}"
)

ids = [r["dbaasp_id"] for r in rows]
assert len(set(ids)) == 1482, "Duplicate peptide IDs"

statuses = Counter(r["topology_status"] for r in rows)

print("\n===== FINAL VALIDATION =====")
print("Peptides:", len(rows))
print("Annotated bond records:", len(bonds))
print("Topology statuses:", dict(statuses))

assert statuses["ERROR"] == 0, (
    f"{statuses['ERROR']} processing errors detected"
)

print("RESULT: Processing PASS")
print("Topology REVIEW and UNRESOLVED flags are retained.")
PY

echo
echo "============================================================"
echo "Disulfide QC completed"
echo "Elapsed seconds: $((END_TIME - START_TIME))"
echo "Finished: $(date)"
echo "============================================================"
