#!/bin/bash
#SBATCH --job-name=xtb_scf_v3
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --array=2-4%3
#SBATCH --output=logs/qm/production/orca_xtb_failed_scf_v3_%A_%a.out
#SBATCH --error=logs/qm/production/orca_xtb_failed_scf_v3_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail
PROJECT='/data/users/dwalker/Research-Project'
PYTHON='/data/users/dwalker/conda-envs/research-project/bin/python'
ORCA_DIR='/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg'
MPI_DIR='/data/users/dwalker/software/openmpi/4.1.8'
ORCA="${ORCA_DIR}/orca"
MANIFEST="${PROJECT}/artifacts/qm_xtb_recovery_20261009/failed_scf_retries_v3_veryslowconv_manifest.csv"

export PATH="${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

[[ -x "$PYTHON" && -x "$ORCA" && -r "$MANIFEST" ]] || {
  echo 'ERROR: missing executable or v3 manifest' >&2
  exit 2
}
: "${SLURM_ARRAY_TASK_ID:?Must run as a SLURM array}"
eval "$("$PYTHON" - "$MANIFEST" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv, shlex, sys
path, index = sys.argv[1], int(sys.argv[2])
if index not in (2, 3, 4):
    raise SystemExit('Allowed array indexes: 2,3,4')
with open(path, newline='', encoding='utf-8') as f:
    rows = [r for r in csv.DictReader(f) if int(r['array_index']) == index]
if len(rows) != 1:
    raise SystemExit(f'Expected exactly one entry, found {len(rows)}')
for key in ('array_index', 'recovery_id', 'peptide_id', 'group', 'source_task_id',
            'natoms', 'charge', 'start_xyz', 'start_sha256', 'previous_failed_dir',
            'output_dir', 'scf_settings'):
    print(key.upper() + '=' + shlex.quote(rows[0][key]))
PY
)"
[[ "$SCF_SETTINGS" == 'UseXTBMixer=false;VerySlowConv=true;MaxIter=500' ]] || {
  echo 'ERROR: unexpected v3 SCF settings' >&2
  exit 2
}
[[ -s "$START_XYZ" ]] || { echo "ERROR: absent XYZ $START_XYZ" >&2; exit 2; }
[[ "$(sha256sum "$START_XYZ" | awk '{print $1}')" == "$START_SHA256" ]] || {
  echo 'ERROR: start geometry modified after preflight' >&2
  exit 2
}
[[ -f "$PREVIOUS_FAILED_DIR/_ORCA_XTB_FAILED" && -f "$PREVIOUS_FAILED_DIR/orca.out" ]] || {
  echo 'ERROR: required v2 failure output missing' >&2
  exit 2
}
grep -q 'SCF NOT CONVERGED AFTER 499 CYCLES' "$PREVIOUS_FAILED_DIR/orca.out" || {
  echo 'ERROR: v2 SCF failure not confirmed' >&2
  exit 2
}
mkdir -p "$(dirname "$OUTPUT_DIR")"
if ! mkdir "$OUTPUT_DIR"; then
  echo "ERROR: output dir already exists, refusing overwrite: $OUTPUT_DIR" >&2
  exit 2
fi
cd "$OUTPUT_DIR"
cp -- "$START_XYZ" input.xyz
[[ "$(head -n 1 input.xyz | tr -d '[:space:]')" == "$NATOMS" ]] || {
  echo 'ERROR: XYZ atom count mismatch' >&2
  touch _ORCA_XTB_FAILED
  exit 2
}
cat > orca.inp <<EOF
! Native-GFN2-xTB ALPB(Water) L-Opt LooseOpt VerySlowConv
%maxcore 16000

%pal
 nprocs 1
end

%scf
 UseXTBMixer false
 MaxIter 500
end

%geom
 MaxIter 1800
end

* xyzfile ${CHARGE} 1 input.xyz
EOF
cat > metadata.txt <<EOF
original_recovery_id=${RECOVERY_ID}
peptide_id=${PEPTIDE_ID}
natoms=${NATOMS}
charge=${CHARGE}
start_xyz=${START_XYZ}
start_sha256=${START_SHA256}
previous_failed_dir=${PREVIOUS_FAILED_DIR}
method=ORCA Native-GFN2-xTB ALPB(Water) L-Opt LooseOpt
scf_intervention=UseXTBMixer false; VerySlowConv; MaxIter 500
geom_maxiter=1800
maxcore_mb=16000
mpi_ranks=1
slurm_mem=64G
slurm_time=24h
started_at=$(date -Is)
EOF

echo "START $(date -Is): array=$ARRAY_INDEX original=$RECOVERY_ID peptide=$PEPTIDE_ID n=$NATOMS charge=$CHARGE"
echo 'SCF intervention v3: UseXTBMixer false + VerySlowConv + MaxIter 500'
echo "Output: $OUTPUT_DIR"
# Deliberately NO cleanup trap: preserve ORCA outputs on failure and success.
start_seconds=$(date +%s)
set +e
"$ORCA" orca.inp > orca.out 2> orca.err
rc=$?
set -e
printf '%s\n' "$(( $(date +%s) - start_seconds ))" > runtime_seconds.txt
if [[ "$rc" -ne 0 ]]; then
  echo "ORCA exited code $rc; keeping diagnostics" >&2
  touch _ORCA_XTB_FAILED
  exit "$rc"
fi
if ! grep -q 'ORCA TERMINATED NORMALLY' orca.out || \
   ! grep -qi 'OPTIMIZATION HAS CONVERGED' orca.out || \
   [[ ! -s orca.xyz ]]; then
  echo 'ORCA did not confirm geometry convergence' >&2
  touch _ORCA_XTB_FAILED
  exit 1
fi
touch _ORCA_XTB_COMPLETE
echo "SUCCESS $(date -Is): $PEPTIDE_ID"
