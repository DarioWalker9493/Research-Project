#!/bin/bash
#SBATCH --job-name=xtb_timeout_r1
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --array=0-254%64
#SBATCH --output=logs/qm/production/orca_xtb_timeout_r1_%A_%a.out
#SBATCH --error=logs/qm/production/orca_xtb_timeout_r1_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"
ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"
MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"
ORCA="${ORCA_DIR}/orca"
DEFAULT_MANIFEST="${PROJECT}/artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv"
MANIFEST="${1:-$DEFAULT_MANIFEST}"

export PATH="${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

[[ -x "$PYTHON" && -x "$ORCA" && -r "$MANIFEST" ]] || {
    echo "ERROR: Required Python, ORCA or retry manifest missing" >&2
    exit 2
}
: "${SLURM_ARRAY_TASK_ID:?This script must run as a SLURM array}"

# The preflight script freezes a sorted, validated, indexed cohort.
# The shell receives only shlex-quoted values from a trusted local manifest.
eval "$("$PYTHON" - "$MANIFEST" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv, shlex, sys
manifest, index = sys.argv[1], int(sys.argv[2])
with open(manifest, newline='', encoding='utf-8') as fh:
    matches = [r for r in csv.DictReader(fh) if int(r['array_index']) == index]
if len(matches) != 1:
    raise SystemExit(f'Expected exactly 1 row for array index {index}, got {len(matches)}')
row = matches[0]
for key in ('recovery_id','group','source_task_id','peptide_id','charge','natoms',
            'convergence_category','restart_xyz','restart_sha256','output_dir'):
    print(key.upper() + '=' + shlex.quote(row[key]))
PY
)"

SRC="$RESTART_XYZ"
OUT="$OUTPUT_DIR"
[[ -s "$SRC" ]] || { echo "ERROR: No restart XYZ: $SRC" >&2; exit 2; }
ACTUAL_HASH=$(sha256sum "$SRC" | awk '{print $1}')
[[ "$ACTUAL_HASH" == "$RESTART_SHA256" ]] || {
    echo "ERROR: Restart geometry changed since preflight: $SRC" >&2
    exit 2
}

# Always write to a NEW isolated directory, atomically refusing reuse.
mkdir -p "$(dirname "$OUT")"
if ! mkdir "$OUT"; then
    echo "ERROR: Output directory exists; refusing to overwrite: $OUT" >&2
    exit 2
fi
cd "$OUT"
cp -- "$SRC" input.xyz
[[ "$(head -n1 input.xyz | tr -d '[:space:]')" == "$NATOMS" ]] || {
    echo "ERROR: Atom-count mismatch" >&2
    touch _ORCA_XTB_FAILED
    exit 2
}

cat > orca.inp <<EOF
! Native-GFN2-xTB ALPB(Water) L-Opt LooseOpt

%pal
  nprocs ${SLURM_NTASKS}
end

%geom
  MaxIter 1800
end

* xyzfile ${CHARGE} 1 input.xyz
EOF

cat > metadata.txt <<EOF
array_job_id=${SLURM_ARRAY_JOB_ID}
array_index=${SLURM_ARRAY_TASK_ID}
recovery_id=${RECOVERY_ID}
peptide_id=${PEPTIDE_ID}
original_group=${GROUP}
original_source_task_id=${SOURCE_TASK_ID}
natoms=${NATOMS}
charge=${CHARGE}
original_convergence_category=${CONVERGENCE_CATEGORY}
starting_geometry=${SRC}
starting_sha256=${RESTART_SHA256}
method=ORCA Native-GFN2-xTB ALPB(Water) L-Opt LooseOpt
mpi_ranks=${SLURM_NTASKS}
requested_memory=64G
time_limit=24h
optimizer_history_restored=false
EOF

START=$(date +%s)
echo "START: $(date -Is) | ${PEPTIDE_ID} | original task ${RECOVERY_ID} | ${NATOMS} atoms | charge=${CHARGE}"
echo "Geometry restart (not optimizer state): $SRC"
echo "Output: $OUT"

# Intentionally DO NOT delete orca.xyz, orca.out, orca.err, orca_trj.xyz.
# Slurm TIMEOUT may kill this script abruptly; all interim ORCA output stays.
set +e
"$ORCA" orca.inp > orca.out 2> orca.err
RC=$?
set -e
printf '%s\n' "$(( $(date +%s) - START ))" > runtime_seconds.txt
if [[ "$RC" -ne 0 ]]; then
    echo "ORCA failed: exit code $RC" >&2
    touch _ORCA_XTB_FAILED
    exit "$RC"
fi
if ! grep -q 'ORCA TERMINATED NORMALLY' orca.out || \
   ! grep -qi 'OPTIMIZATION HAS CONVERGED' orca.out || \
   [[ ! -s orca.xyz ]]; then
    echo 'ORCA ended without confirmed converged geometry and final orca.xyz' >&2
    touch _ORCA_XTB_FAILED
    exit 1
fi
touch _ORCA_XTB_COMPLETE
echo "SUCCESS: $PEPTIDE_ID | $(date -Is)"
