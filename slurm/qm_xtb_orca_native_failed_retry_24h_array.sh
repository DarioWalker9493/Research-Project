#!/bin/bash
#SBATCH --job-name=xtb_failed_r1
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --array=0-4%5
#SBATCH --output=logs/qm/production/orca_xtb_failed_r1_%A_%a.out
#SBATCH --error=logs/qm/production/orca_xtb_failed_r1_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail
PROJECT="/data/users/dwalker/Research-Project"
PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"
ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"
MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"
ORCA="${ORCA_DIR}/orca"
MANIFEST="${PROJECT}/artifacts/qm_xtb_recovery_20261009/failed_retries_24h_v1_manifest.csv"

export PATH="${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

[[ -x "$PYTHON" && -x "$ORCA" && -r "$MANIFEST" ]] || {
  echo 'ERROR: missing explicit Python, ORCA or prepared manifest' >&2
  exit 2
}
: "${SLURM_ARRAY_TASK_ID:?Must run as a SLURM array}"

# Load one immutable, preflight-validated entry.
eval "$("$PYTHON" - "$MANIFEST" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv, shlex, sys
path, index = sys.argv[1], int(sys.argv[2])
with open(path, newline='', encoding='utf-8') as fh:
    rows = [r for r in csv.DictReader(fh) if int(r['array_index']) == index]
if len(rows) != 1:
    raise SystemExit(f'Expected 1 manifest row for array index {index}, got {len(rows)}')
for key in ('recovery_id','group','source_task_id','peptide_id','charge','natoms',
            'start_type','start_xyz','start_sha256','output_dir'):
    print(key.upper() + '=' + shlex.quote(rows[0][key]))
PY
)"

[[ -s "$START_XYZ" ]] || { echo "ERROR: missing XYZ: $START_XYZ" >&2; exit 2; }
[[ "$(sha256sum "$START_XYZ" | awk '{print $1}')" == "$START_SHA256" ]] || {
  echo 'ERROR: restart XYZ changed since preflight' >&2
  exit 2
}
# The destination must be new; no files from original array, TIMEOUT or OOM can be replaced.
mkdir -p "$(dirname "$OUTPUT_DIR")"
if ! mkdir "$OUTPUT_DIR"; then
    echo "ERROR: retry directory already exists: $OUTPUT_DIR" >&2
    exit 2
fi
cd "$OUTPUT_DIR"
cp -- "$START_XYZ" input.xyz
[[ "$(head -n 1 input.xyz | tr -d '[:space:]')" == "$NATOMS" ]] || {
   touch _ORCA_XTB_FAILED
   echo 'ERROR: incorrect XYZ atom count' >&2
   exit 2
}

cat > orca.inp <<EOF
! Native-GFN2-xTB ALPB(Water) L-Opt LooseOpt
%maxcore 16000

%pal
 nprocs 1
end

%geom
 MaxIter 1800
end

* xyzfile ${CHARGE} 1 input.xyz
EOF

cat > metadata.txt <<EOF
original_recovery_id=${RECOVERY_ID}
original_group=${GROUP}
source_task_id=${SOURCE_TASK_ID}
peptide_id=${PEPTIDE_ID}
natoms=${NATOMS}
charge=${CHARGE}
starting_geometry_type=${START_TYPE}
starting_geometry_path=${START_XYZ}
starting_geometry_sha256=${START_SHA256}
method=ORCA Native-GFN2-xTB ALPB(Water) L-Opt LooseOpt
maxcore_mb=16000
mpi_ranks=1
slurm_requested_memory=64G
slurm_time_limit=24h
optimizer_state_restored=false
EOF

start_seconds=$(date +%s)
echo "START: $(date -Is) | original task ${RECOVERY_ID} | ${PEPTIDE_ID} | ${NATOMS} atoms | charge ${CHARGE}"
echo "Restart type: $START_TYPE"
echo "New ORCA output: $OUTPUT_DIR"
# Do not install a cleanup trap. Preserve *.out, *.err, *.xyz and trajectories.
set +e
"$ORCA" orca.inp > orca.out 2> orca.err
rc=$?
set -e
printf '%s\n' "$(( $(date +%s) - start_seconds ))" > runtime_seconds.txt
if [[ "$rc" -ne 0 ]]; then
    echo "ORCA failed with exit $rc; keep original and new logs for diagnosis" >&2
    touch _ORCA_XTB_FAILED
    exit "$rc"
fi
if ! grep -q 'ORCA TERMINATED NORMALLY' orca.out || \
   ! grep -qi 'OPTIMIZATION HAS CONVERGED' orca.out || \
   [[ ! -s orca.xyz ]]; then
    echo 'No confirmed converged final geometry in new ORCA run' >&2
    touch _ORCA_XTB_FAILED
    exit 1
fi
touch _ORCA_XTB_COMPLETE
echo "SUCCESS: $PEPTIDE_ID | $(date -Is)"
