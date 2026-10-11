#!/bin/bash
#SBATCH --job-name=af3_geometry_qc
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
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

SCRIPT="${PROJECT_DIR}/src/structure/check_af3_geometry.py"

OUTPUT="${PROJECT_DIR}/artifacts/alphafold3/af3_geometry_report.csv"

cd "$PROJECT_DIR"

mkdir -p artifacts/alphafold3

# ============================================================
# Job information
# ============================================================

echo "============================================================"
echo "AlphaFold 3 - Geometry Quality Control"
echo "============================================================"
echo "Date:       $(date)"
echo "Host:       $(hostname)"
echo "Job ID:     ${SLURM_JOB_ID}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Python:     ${PYTHON}"
echo "Input:      af3_quality_report.csv"
echo "Output:     ${OUTPUT}"
echo "============================================================"

# ============================================================
# Validate environment
# ============================================================

test -x "$PYTHON"
test -f "$SCRIPT"
test -f artifacts/alphafold3/af3_quality_report.csv
test -f data/processed/af3_structure_manifest.csv

"$PYTHON" -c "from Bio.PDB.MMCIF2Dict import MMCIF2Dict"

# ============================================================
# Run geometry QC for all 10,105 peptides
# ============================================================

START_TIME=$(date +%s)

srun "$PYTHON" -u "$SCRIPT" \
    --output "$OUTPUT"

END_TIME=$(date +%s)

# ============================================================
# Verify output
# ============================================================

test -s "$OUTPUT"

"$PYTHON" - "$OUTPUT" <<'PY'
import csv
import sys

with open(sys.argv[1], newline="") as f:
    rows = list(csv.DictReader(f))

assert len(rows) == 10105, (
    f"Expected 10105 rows, found {len(rows)}"
)

print(f"Validated report rows: {len(rows)}")
PY

echo
echo "============================================================"
echo "Geometry QC completed"
echo "Elapsed seconds: $((END_TIME - START_TIME))"
echo "Finished: $(date)"
echo "============================================================"
