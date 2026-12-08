#!/usr/bin/env bash
#SBATCH --job-name=exotic41_gfn2
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --array=0-35%36
#SBATCH --output=logs/qm/production/exotic41_%A_%a.out
#SBATCH --error=logs/qm/production/exotic41_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT=/data/users/dwalker/Research-Project
PY=/data/users/dwalker/conda-envs/research-project/bin/python
XTB=/data/users/dwalker/conda-envs/research-project/bin/xtb

MANIFEST="$PROJECT/src/qm/xTB_DFT_production/manifests/exotic41_xtb36_tasks_v1.csv"
CHECKSUM="${MANIFEST%.csv}.sha256"

OUTPUT_ROOT="$PROJECT/data/qm/msa_free/xtb/exotic41_gfn2_alpb_water_24h_v1"

: "${SLURM_ARRAY_TASK_ID:?Array task ID missing}"

[[ -x "$PY" && -x "$XTB" ]] || {
    echo "ERROR: Python or xTB missing" >&2
    exit 2
}

[[ -s "$MANIFEST" && -s "$CHECKSUM" ]] || {
    echo "ERROR: Frozen task manifest missing" >&2
    exit 2
}

# Validate frozen manifest.
cd "$(dirname "$MANIFEST")"
sha256sum -c "$(basename "$CHECKSUM")"
cd "$PROJECT"

# Read exactly one task, including its verified input hash.
ROW=$("$PY" - "$MANIFEST" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv
import sys

manifest = sys.argv[1]
index = int(sys.argv[2])

with open(manifest, newline="", encoding="utf-8") as f:
    rows = [
        r for r in csv.DictReader(f)
        if int(r["task_id"]) == index
    ]

if len(rows) != 1:
    raise SystemExit(
        f"Expected one task for index {index}: {len(rows)}"
    )

r = rows[0]
keys = [
    "peptide_id", "variant", "charge",
    "multiplicity", "natoms", "input_xyz",
    "input_sha256"
]

print("\t".join(r[key] for key in keys))
PY
)

IFS=$'\t' read -r \
    ID VARIANT CHARGE MULT NATOMS INPUT_REL INPUT_HASH \
    <<< "$ROW"

INPUT="$PROJECT/$INPUT_REL"
OUT="$OUTPUT_ROOT/${ID}__${VARIANT}"

[[ -s "$INPUT" ]] || {
    echo "ERROR: Input missing: $INPUT" >&2
    exit 2
}

[[ -f "$(dirname "$INPUT")/_PREP_COMPLETE" ]] || {
    echo "ERROR: Preparation marker missing" >&2
    exit 2
}

ACTUAL_HASH=$(sha256sum "$INPUT" | awk '{print $1}')

[[ "$ACTUAL_HASH" == "$INPUT_HASH" ]] || {
    echo "ERROR: Input SHA256 mismatch" >&2
    exit 2
}

[[ "$MULT" == "1" ]] || {
    echo "ERROR: Unexpected multiplicity" >&2
    exit 2
}

[[ "$(head -n 1 "$INPUT" | tr -d '[:space:]')" == "$NATOMS" ]] || {
    echo "ERROR: XYZ atom count mismatch" >&2
    exit 2
}

# Never overwrite a previous attempt.
mkdir -p "$OUTPUT_ROOT"

if [[ -d "$OUT" ]]; then
    if [[ -f "$OUT/_XTB_COMPLETE" ]]; then
        echo "ALREADY_COMPLETE: $ID $VARIANT"
        exit 0
    fi
    echo "ERROR: Previous incomplete output exists: $OUT" >&2
    echo "Preserving it for a separate recovery run." >&2
    exit 2
fi

mkdir "$OUT"

# Mark clean failures without deleting partial results.
trap 'rc=$?; if [[ "$rc" -ne 0 ]]; then touch "$OUT/_XTB_FAILED"; fi' EXIT

cp -- "$INPUT" "$OUT/input.xyz"
cd "$OUT"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OMP_MAX_ACTIVE_LEVELS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_STACKSIZE=512M

START=$(date +%s)
touch _XTB_STARTED

cat > provenance.txt <<EOF
peptide_id=$ID
variant=$VARIANT
slurm_job_id=$SLURM_JOB_ID
slurm_array_task_id=$SLURM_ARRAY_TASK_ID
source_xyz=$INPUT_REL
source_sha256=$INPUT_HASH
charge=$CHARGE
multiplicity=$MULT
natoms=$NATOMS
method=GFN2-xTB
solvation=ALPB_water
geometry_optimization=tight
singlepoint=GFN2-xTB_ALPB_water
cpus=$OMP_NUM_THREADS
memory=32G
time_limit=24h
start=$(date -Is)
EOF

echo "===================================================="
echo "EXOTIC41 - GFN2-xTB"
echo "START: $(date -Is)"
echo "ID: $ID"
echo "Variant: $VARIANT"
echo "Atoms: $NATOMS"
echo "Charge: $CHARGE"
echo "Task: $SLURM_ARRAY_TASK_ID / 35"
echo "Host: $(hostname)"
echo "Output: $OUT"
echo "===================================================="

"$XTB" --version

# Step 1: full geometry optimization.
"$XTB" input.xyz \
    --gfn 2 \
    --chrg "$CHARGE" \
    --uhf 0 \
    --alpb water \
    --opt tight \
    --parallel "$OMP_NUM_THREADS" \
    > xtb_opt.out 2>&1

[[ -s xtbopt.xyz ]] || {
    echo "ERROR: Optimized geometry not generated" >&2
    exit 1
}

grep -qi "GEOMETRY OPTIMIZATION CONVERGED" xtb_opt.out || {
    echo "ERROR: Geometry not confirmed converged" >&2
    exit 1
}

grep -qi "normal termination of xtb" xtb_opt.out || {
    echo "ERROR: Optimization termination abnormal" >&2
    exit 1
}

if [[ -f NOT_CONVERGED ]]; then
    echo "ERROR: xTB NOT_CONVERGED marker detected" >&2
    exit 1
fi

[[ "$(head -n 1 xtbopt.xyz | tr -d '[:space:]')" == "$NATOMS" ]] || {
    echo "ERROR: Optimized atom count mismatch" >&2
    exit 1
}

OPT_END=$(date +%s)
touch _OPT_COMPLETE

# Step 2: electronic single-point calculation.
"$XTB" xtbopt.xyz \
    --gfn 2 \
    --chrg "$CHARGE" \
    --uhf 0 \
    --alpb water \
    --pop \
    --wbo \
    --dipole \
    --parallel "$OMP_NUM_THREADS" \
    > xtb_sp.out 2>&1

grep -qi "normal termination of xtb" xtb_sp.out || {
    echo "ERROR: Single-point termination abnormal" >&2
    exit 1
}

[[ -s charges && -s wbo ]] || {
    echo "ERROR: Atomic charges or WBO missing" >&2
    exit 1
}

END=$(date +%s)

cat > runtime.txt <<EOF
peptide_id=$ID
variant=$VARIANT
optimization_seconds=$((OPT_END - START))
singlepoint_seconds=$((END - OPT_END))
total_seconds=$((END - START))
completion=$(date -Is)
EOF

touch _XTB_COMPLETE

echo "===================================================="
echo "XTB SUCCESS: $ID / $VARIANT"
echo "Optimization: $((OPT_END - START)) seconds"
echo "Single point: $((END - OPT_END)) seconds"
echo "Total: $((END - START)) seconds"
echo "===================================================="
