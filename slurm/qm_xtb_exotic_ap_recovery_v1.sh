#!/usr/bin/env bash
#SBATCH --job-name=exotic_ap_rcv
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --array=0-3%4
#SBATCH --output=logs/qm/production/ap_recovery_%A_%a.out
#SBATCH --error=logs/qm/production/ap_recovery_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

ROOT=/data/users/dwalker/Research-Project
PYTHON=/data/users/dwalker/conda-envs/research-project/bin/python
XTB=/data/users/dwalker/conda-envs/research-project/bin/xtb

MANIFEST="$ROOT/src/qm/xTB_DFT_production/manifests/exotic_ap_recovery_tasks_v1.csv"
CHECKSUM="${MANIFEST%.csv}.sha256"
OUTPUT_ROOT="$ROOT/data/qm/msa_free/xtb/exotic_ap_recovery_gfn2_alpb_water_v1"

: "${SLURM_ARRAY_TASK_ID:?Missing array task ID}"

[[ -x "$PYTHON" && -x "$XTB" ]] || exit 2
[[ -s "$MANIFEST" && -s "$CHECKSUM" ]] || exit 2

cd "$(dirname "$MANIFEST")"
sha256sum -c "$(basename "$CHECKSUM")"
cd "$ROOT"

ROW=$("$PYTHON" - "$MANIFEST" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv
import sys

manifest = sys.argv[1]
task_id = int(sys.argv[2])

with open(manifest, newline="") as f:
    rows = list(csv.DictReader(f))

assert len(rows) == 4
assert [int(r["task_id"]) for r in rows] == list(range(4))

row = rows[task_id]

assert row["charge"] == "-1"
assert row["multiplicity"] == "1"
assert row["natoms"] in ("24", "31")

fields = [
    "peptide_id",
    "candidate",
    "charge",
    "multiplicity",
    "natoms",
    "input_xyz",
    "input_sha256",
    "reference_sdf",
    "reference_sdf_sha256",
    "parent_input_xyz",
    "parent_input_sha256",
]

print("\t".join(row[k] for k in fields))
PY
)

IFS=$'\t' read -r \
    ID CANDIDATE CHARGE MULT NATOMS \
    INPUT_REL INPUT_HASH SDF_REL SDF_HASH \
    PARENT_REL PARENT_HASH <<< "$ROW"

INPUT="$ROOT/$INPUT_REL"
SDF="$ROOT/$SDF_REL"
PARENT="$ROOT/$PARENT_REL"

[[ -s "$INPUT" && -s "$SDF" && -s "$PARENT" ]] || exit 2
[[ -f "$(dirname "$INPUT")/_PREP_COMPLETE" ]] || exit 2

[[ "$(sha256sum "$INPUT" | cut -d' ' -f1)" == "$INPUT_HASH" ]] || exit 2
[[ "$(sha256sum "$SDF" | cut -d' ' -f1)" == "$SDF_HASH" ]] || exit 2
[[ "$(sha256sum "$PARENT" | cut -d' ' -f1)" == "$PARENT_HASH" ]] || exit 2
[[ "$(head -n1 "$INPUT" | tr -d '[:space:]')" == "$NATOMS" ]] || exit 2

OUT="$OUTPUT_ROOT/${ID}__${CANDIDATE}"

mkdir -p "$OUTPUT_ROOT"

if [[ -e "$OUT" ]]; then
    echo "ERROR: Existing output $OUT"
    exit 2
fi

mkdir "$OUT"

trap 'rc=$?; if [[ "$rc" -ne 0 ]]; then touch "$OUT/_XTB_FAILED"; fi' EXIT

cp -- "$INPUT" "$OUT/input.xyz"
cp -- "$SDF" "$OUT/reference.sdf"
cp -- "$(dirname "$INPUT")/metadata.json" \
    "$OUT/preparation_metadata.json"

cd "$OUT"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OMP_MAX_ACTIVE_LEVELS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_STACKSIZE=512M

"$XTB" --version > xtb_version.txt

START=$(date +%s)
touch _XTB_STARTED

cat > provenance.txt <<EOF
peptide_id=$ID
candidate=$CANDIDATE
slurm_job_id=$SLURM_JOB_ID
array_task_id=$SLURM_ARRAY_TASK_ID
source_xyz=$INPUT_REL
source_sha256=$INPUT_HASH
reference_sdf=$SDF_REL
reference_sdf_sha256=$SDF_HASH
parent_xyz=$PARENT_REL
parent_sha256=$PARENT_HASH
charge=$CHARGE
multiplicity=$MULT
natoms=$NATOMS
method=GFN2-xTB
solvation=ALPB_water
optimization=tight
singlepoint=GFN2-xTB_ALPB_water
cpus=$OMP_NUM_THREADS
start=$(date -Is)
EOF

echo "RECOVERY START: $ID $CANDIDATE"
echo "Atoms: $NATOMS / Charge: $CHARGE"

"$XTB" input.xyz \
    --gfn 2 \
    --chrg "$CHARGE" \
    --uhf 0 \
    --alpb water \
    --opt tight \
    --parallel "$OMP_NUM_THREADS" \
    > xtb_opt.out 2>&1

[[ -s xtbopt.xyz ]] || exit 1

grep -qi "GEOMETRY OPTIMIZATION CONVERGED" xtb_opt.out
grep -qi "normal termination of xtb" xtb_opt.out

[[ ! -e NOT_CONVERGED ]] || exit 1
[[ "$(head -n1 xtbopt.xyz | tr -d '[:space:]')" == "$NATOMS" ]] || exit 1

OPT_END=$(date +%s)
touch _OPT_COMPLETE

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

grep -qi "normal termination of xtb" xtb_sp.out
[[ -s charges && -s wbo ]] || exit 1

END=$(date +%s)

cat > runtime.txt <<EOF
optimization_seconds=$((OPT_END-START))
singlepoint_seconds=$((END-OPT_END))
total_seconds=$((END-START))
completion=$(date -Is)
EOF

sha256sum \
    input.xyz \
    reference.sdf \
    xtbopt.xyz \
    xtb_opt.out \
    xtb_sp.out \
    charges \
    wbo \
    > output_sha256.txt

touch _XTB_COMPLETE

echo "XTB_RECOVERY_COMPLETE: $ID $CANDIDATE"
echo "Runtime: $((END-START)) seconds"
