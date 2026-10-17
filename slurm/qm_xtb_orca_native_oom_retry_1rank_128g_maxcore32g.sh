#!/bin/bash
#SBATCH --job-name=xtb_oom_mc32
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/qm/production/orca_xtb_oom_mc32ank_%j.out
#SBATCH --error=logs/qm/production/orca_xtb_oom_mc32ank_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"
MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"
ORCA="${ORCA_DIR}/orca"
MANIFEST="${PROJECT}/artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv"
RETRY_ROOT="${PROJECT}/data/qm/msa_free/xtb_orca_native/crash_recovery_retries_20261017/oom"

TASK_ID="${1:-16}"
if [[ ! "$TASK_ID" =~ ^[0-9]+$ ]]; then
    echo "ERROR: Expected integer recovery_id, got: $TASK_ID" >&2
    exit 2
fi

export PATH="${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

eval "$(
python - "$MANIFEST" "$TASK_ID" <<'PY'
import csv
import shlex
import sys

path, task_id = sys.argv[1], int(sys.argv[2])
with open(path, newline="", encoding="utf-8") as f:
    rows = [row for row in csv.DictReader(f) if int(row["recovery_id"]) == task_id]
if len(rows) != 1:
    raise ValueError(f"Expected exactly one manifest row for recovery_id {task_id}, found {len(rows)}")
row = rows[0]
for key in ("peptide_id", "charge", "natoms", "group", "source_task_id"):
    print(key.upper() + "=" + shlex.quote(str(row[key])))
PY
)"

SRC="${PROJECT}/data/qm/msa_free/xtb/gfn2_alpb_water/${PEPTIDE_ID}/input.xyz"
OUT="${RETRY_ROOT}/${PEPTIDE_ID}/one_rank_128g_maxcore32g"

if [[ ! -s "$SRC" ]]; then
    echo "ERROR: Missing original input geometry: $SRC" >&2
    exit 2
fi
# Refuse to overwrite ANY previous retry, including one still in progress.
if [[ -e "$OUT" ]]; then
    echo "ERROR: Retry directory already exists; refusing to overwrite: $OUT" >&2
    exit 2
fi
mkdir -p "$OUT"
cd "$OUT"
cp "$SRC" input.xyz

# Check original manifest atom count against the XYZ header before launching.
ACTUAL_NATOMS=$(head -n 1 input.xyz | tr -d '[:space:]')
if [[ "$ACTUAL_NATOMS" != "$NATOMS" ]]; then
    echo "ERROR: natoms mismatch manifest=$NATOMS input=$ACTUAL_NATOMS" >&2
    touch _ORCA_XTB_FAILED
    exit 2
fi

cat > orca.inp <<EOF_INP
! Native-GFN2-xTB ALPB(Water) L-Opt LooseOpt
%maxcore 32000

%pal
  nprocs 1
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
method=ORCA Native-GFN2-xTB ALPB(Water) L-Opt
mpi_ranks=1
requested_memory=128G
starting_geometry=original_input_xyz
EOF_META

START=$(date +%s)
echo "START: $(date -Is) | recovery_id=$TASK_ID | peptide=$PEPTIDE_ID | atoms=$NATOMS | charge=$CHARGE"
echo "ORCA=$ORCA"
echo "OUTPUT=$OUT"
echo "CPU=1 | MPI ranks=1 | requested memory=128G"

# Crucial: NO cleanup trap that removes orca.xyz, orca.out, orca_trj.xyz.
set +e
"$ORCA" orca.inp > orca.out 2> orca.err
RC=$?
set -e
printf '%s\n' "$(($(date +%s) - START))" > runtime_seconds.txt

if [[ "$RC" -ne 0 ]]; then
    echo "ERROR: ORCA exited with code $RC; see orca.err/orca.out" >&2
    touch _ORCA_XTB_FAILED
    exit "$RC"
fi
if ! grep -q 'ORCA TERMINATED NORMALLY' orca.out || ! grep -qi 'OPTIMIZATION HAS CONVERGED' orca.out || [[ ! -s orca.xyz ]]; then
    echo 'ERROR: Missing normal termination, convergence confirmation, or orca.xyz' >&2
    touch _ORCA_XTB_FAILED
    exit 1
fi

touch _ORCA_XTB_COMPLETE
echo "SUCCESS: $PEPTIDE_ID | $(date -Is)"
