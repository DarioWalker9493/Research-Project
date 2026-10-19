#!/bin/bash
#SBATCH --job-name=xtb_oom_restart
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/qm/production/orca_xtb_oom_restart_%j.out
#SBATCH --error=logs/qm/production/orca_xtb_oom_restart_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"
MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"
MANIFEST="${PROJECT}/artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv"
RETRY_ROOT="${PROJECT}/data/qm/msa_free/xtb_orca_native/crash_recovery_retries_20261017/oom"
ORCA="${ORCA_DIR}/orca"

TASK_ID="${1:-16}"
PREVIOUS_RUN="${2:?Usage: sbatch --ntasks=2 this_script.sh 16 /absolute/path/to/previous/run}"
if [[ ! "$TASK_ID" =~ ^[0-9]+$ ]]; then
    echo "ERROR: recovery_id must be an integer: $TASK_ID" >&2
    exit 2
fi
if [[ ! -d "$PREVIOUS_RUN" || ! -s "$PREVIOUS_RUN/orca_trj.xyz" ]]; then
    echo "ERROR: Missing prior trajectory: $PREVIOUS_RUN/orca_trj.xyz" >&2
    exit 2
fi
if [[ -e "$PREVIOUS_RUN/_ORCA_XTB_COMPLETE" ]]; then
    echo "ERROR: Prior run already has success marker; do not repeat" >&2
    exit 2
fi

NPROCS="${SLURM_NTASKS:?Submit this script through sbatch}"
case "$NPROCS" in
    1) MAXCORE_MB=32000 ;;
    2) MAXCORE_MB=24000 ;;
    4) MAXCORE_MB=40000 ;;
    *) echo "ERROR: Only 1, 2 or 4 MPI ranks supported (got $NPROCS)" >&2; exit 2 ;;
esac

export PATH="${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

eval "$(
python - "$MANIFEST" "$TASK_ID" <<'PY_MANIFEST'
import csv, shlex, sys
manifest, task_id = sys.argv[1], int(sys.argv[2])
with open(manifest, newline='', encoding='utf-8') as f:
    rows = [r for r in csv.DictReader(f) if int(r['recovery_id']) == task_id]
if len(rows) != 1:
    raise ValueError(f'Expected 1 manifest row for {task_id}; got {len(rows)}')
for key in ('peptide_id', 'charge', 'natoms', 'group', 'source_task_id'):
    print(key.upper() + '=' + shlex.quote(str(rows[0][key])))
PY_MANIFEST
)"

# Do not allow a trajectory from another peptide to enter this run.
PREVIOUS_RUN="$(readlink -f "$PREVIOUS_RUN")"
case "$PREVIOUS_RUN" in
    "${RETRY_ROOT}/${PEPTIDE_ID}/"*) ;;
    *) echo "ERROR: Previous run is outside expected peptide directory: $PREVIOUS_RUN" >&2; exit 2 ;;
esac
SRC="${PROJECT}/data/qm/msa_free/xtb/gfn2_alpb_water/${PEPTIDE_ID}/input.xyz"
[[ -s "$SRC" ]] || { echo "ERROR: Missing original input: $SRC" >&2; exit 2; }

# SLURM job ID ensures each retry gets its own never-overwritten directory.
OUT="${RETRY_ROOT}/${PEPTIDE_ID}/retry_${SLURM_JOB_ID}_r${NPROCS}_mc${MAXCORE_MB}"
if [[ -e "$OUT" ]]; then
    echo "ERROR: Refusing to overwrite existing run: $OUT" >&2
    exit 2
fi
mkdir -p "$OUT"

# Extract the last *complete* geometry from the interrupted ORCA trajectory.
# Compare atom count and element order to the original input (no QM changes).
python - "$PREVIOUS_RUN/orca_trj.xyz" "$SRC" "$OUT/input.xyz" "$NATOMS" <<'PY_FRAME'
import math, sys
from pathlib import Path
traj, original, output = (Path(x) for x in sys.argv[1:4])
expected = int(sys.argv[4])
orig = original.read_text().splitlines()
if int(orig[0].strip()) != expected or len(orig) < expected + 2:
    raise ValueError('Invalid original XYZ / manifest atom count')
original_elements = [line.split()[0] for line in orig[2:2 + expected]]
frames, last = 0, None
with traj.open(encoding='utf-8') as stream:
    while True:
        header = stream.readline()
        if not header:
            break
        if not header.strip():
            continue
        try:
            count = int(header.strip())
        except ValueError as exc:
            raise ValueError(f'Invalid XYZ frame header after {frames} frames') from exc
        if count != expected:
            raise ValueError(f'Trajectory atom count {count} != {expected}')
        comment = stream.readline()
        atoms = [stream.readline() for _ in range(count)]
        if not comment or any(not line for line in atoms):
            print(f'WARNING: Ignoring incomplete trailing frame after {frames} complete frames')
            break
        elements = []
        for line in atoms:
            tokens = line.split()
            if len(tokens) < 4 or not all(math.isfinite(float(v)) for v in tokens[1:4]):
                raise ValueError(f'Invalid coordinate in frame {frames+1}')
            elements.append(tokens[0])
        if elements != original_elements:
            raise ValueError('Trajectory atom ordering/elements differ from original XYZ')
        frames += 1
        last = header + comment + ''.join(atoms)
if last is None:
    raise ValueError('No valid complete trajectory frame')
output.write_text(last)
print(f'Validated complete frames: {frames}; restarting from frame {frames}')
PY_FRAME
cp "$SRC" "$OUT/original_input.xyz"
cd "$OUT"

cat > orca.inp <<EOF_INP
! Native-GFN2-xTB ALPB(Water) L-Opt LooseOpt
%maxcore ${MAXCORE_MB}

%pal
  nprocs ${NPROCS}
end

%geom
  MaxIter 1800
end

* xyzfile ${CHARGE} 1 input.xyz
EOF_INP

cat > metadata.txt <<EOF_META
recovery_id=${TASK_ID}
peptide_id=${PEPTIDE_ID}
group=${GROUP}
source_task_id=${SOURCE_TASK_ID}
natoms=${NATOMS}
charge=${CHARGE}
method=ORCA Native-GFN2-xTB ALPB(Water) L-Opt LooseOpt
mpi_ranks=${NPROCS}
maxcore_mb_per_rank=${MAXCORE_MB}
requested_memory_mb=${SLURM_MEM_PER_NODE:-unknown}
starting_geometry=last_complete_frame_of_previous_trajectory
previous_run=${PREVIOUS_RUN}
slurm_job_id=${SLURM_JOB_ID}
EOF_META

echo "START: $(date -Is) | peptide=$PEPTIDE_ID | atoms=$NATOMS | charge=$CHARGE"
echo "SOURCE=$PREVIOUS_RUN/orca_trj.xyz"
echo "OUTPUT=$OUT | MPI ranks=$NPROCS | MaxCore/rank=${MAXCORE_MB}MB"
START=$(date +%s)
set +e
"$ORCA" orca.inp > orca.out 2> orca.err
RC=$?
set -e
printf '%s\n' "$(($(date +%s) - START))" > runtime_seconds.txt

if [[ "$RC" -ne 0 ]]; then
    echo "ERROR: ORCA exited with code $RC" >&2
    touch _ORCA_XTB_FAILED
    exit "$RC"
fi
if ! grep -q 'ORCA TERMINATED NORMALLY' orca.out || \
   ! grep -qi 'OPTIMIZATION HAS CONVERGED' orca.out || [[ ! -s orca.xyz ]]; then
    echo 'ERROR: ORCA did not confirm geometry convergence / normal termination' >&2
    touch _ORCA_XTB_FAILED
    exit 1
fi
touch _ORCA_XTB_COMPLETE
echo "SUCCESS: $PEPTIDE_ID | $(date -Is)"
