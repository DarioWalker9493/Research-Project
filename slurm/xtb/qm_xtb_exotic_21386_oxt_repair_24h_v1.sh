#!/usr/bin/env bash
#SBATCH --job-name=exotic21386_repair
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/qm/production/exotic21386_repair_%j.out
#SBATCH --error=logs/qm/production/exotic21386_repair_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

ROOT=/data/users/dwalker/Research-Project
PY=/data/users/dwalker/conda-envs/research-project/bin/python
XTB=/data/users/dwalker/conda-envs/research-project/bin/xtb

QC="$ROOT/src/qm/xTB_DFT_production/scripts/qc_exotic_i3ca_oxt_repair_v1.py"

SRC="$ROOT/data/qm/msa_free/exotic_i3ca6_oxt_repair_v1/dbaasps_21386/repaired_input.xyz"

OUT="$ROOT/data/qm/msa_free/xtb/exotic41_gfn2_alpb_water_24h_oxt_recovery_v1/dbaasps_21386__main"

[[ -x "$PY" && -x "$XTB" && -s "$SRC" ]] || {
    echo "ERROR: Missing Python, xTB or input" >&2
    exit 2
}

# Read-only independent input QC before calculation.
"$PY" "$QC"

[[ ! -e "$OUT" ]] || {
    echo "ERROR: Recovery output already exists: $OUT" >&2
    exit 2
}

mkdir -p "$(dirname "$OUT")"
mkdir "$OUT"

trap 'rc=$?; if [[ "$rc" -ne 0 ]]; then touch "$OUT/_XTB_FAILED"; fi' EXIT

cp -- "$SRC" "$OUT/input.xyz"
cd "$OUT"

sha256sum input.xyz > input.sha256

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_MAX_ACTIVE_LEVELS=1
export OMP_STACKSIZE=512M

START=$(date +%s)

cat > provenance.txt <<EOF
peptide_id=dbaasps_21386
source=I3CA_GY_OXT_REPAIR_V1
original_array=20738158
original_task=17
charge=-1
multiplicity=1
atoms=46
method=GFN2-xTB
solvent=ALPB_WATER
optimization=tight
max_walltime=24h
job_id=${SLURM_JOB_ID}
start=$(date -Is)
EOF

echo "RECOVERY START: $(date -Is)"
echo "HOST: $(hostname)"
echo "OUTPUT: $OUT"

touch _XTB_STARTED

"$XTB" input.xyz \
    --gfn 2 \
    --chrg -1 \
    --uhf 0 \
    --alpb water \
    --opt tight \
    --parallel "$OMP_NUM_THREADS" \
    > xtb_opt.out 2>&1

[[ -s xtbopt.xyz ]] || {
    echo "ERROR: No optimized XYZ" >&2
    exit 1
}

grep -qi "GEOMETRY OPTIMIZATION CONVERGED" xtb_opt.out || {
    echo "ERROR: Geometry optimization not confirmed" >&2
    exit 1
}

grep -qi "normal termination of xtb" xtb_opt.out || {
    echo "ERROR: Abnormal optimization termination" >&2
    exit 1
}

[[ ! -e NOT_CONVERGED ]] || {
    echo "ERROR: NOT_CONVERGED marker exists" >&2
    exit 1
}

[[ "$(head -n1 xtbopt.xyz | tr -d '[:space:]')" == "46" ]] || {
    echo "ERROR: Atom count changed" >&2
    exit 1
}

OPT_END=$(date +%s)
touch _OPT_COMPLETE

"$XTB" xtbopt.xyz \
    --gfn 2 \
    --chrg -1 \
    --uhf 0 \
    --alpb water \
    --pop \
    --wbo \
    --dipole \
    --parallel "$OMP_NUM_THREADS" \
    > xtb_sp.out 2>&1

grep -qi "normal termination of xtb" xtb_sp.out || {
    echo "ERROR: Abnormal electronic single point" >&2
    exit 1
}

[[ -s charges && -s wbo ]] || {
    echo "ERROR: Missing electronic feature files" >&2
    exit 1
}

END=$(date +%s)

cat > runtime.txt <<EOF
optimization_seconds=$((OPT_END-START))
singlepoint_seconds=$((END-OPT_END))
total_seconds=$((END-START))
finished=$(date -Is)
EOF

touch _XTB_COMPLETE

echo "RECOVERY XTB SUCCESS"
echo "TOTAL SECONDS: $((END-START))"
