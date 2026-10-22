#!/bin/bash
#SBATCH --job-name=xtb_21078_conf
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --array=0-4%5
#SBATCH --output=logs/qm/production/xtb_21078_conf_%A_%a.out
#SBATCH --error=logs/qm/production/xtb_21078_conf_%A_%a.err

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
PYTHON="${PROJECT}/../../dwalker/conda-envs/research-project/bin/python"
XTB="/data/users/dwalker/conda-envs/research-project/bin/xtb"

# Use the known absolute Python path.
PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

BASE="${PROJECT}/data/qm/msa_free/conformer_recovery/dbaasps_21078"
SOURCE="${BASE}/amidated_v1"
RUN_ROOT="${BASE}/xtb_gfn2_alpb_v1"

CANDIDATE=$(printf "candidate_%02d" "$((SLURM_ARRAY_TASK_ID + 1))")
INPUT="${SOURCE}/${CANDIDATE}/input.xyz"
OUT="${RUN_ROOT}/${CANDIDATE}"

# Verify immutable source against its recorded SHA256.
"${PYTHON}" - "${SOURCE}/manifest.csv" "${INPUT}" "${CANDIDATE}" <<'PY'
import csv
import hashlib
import math
import sys
from pathlib import Path

manifest, source, candidate = sys.argv[1:]
rows = list(csv.DictReader(open(manifest, newline="")))

assert len(rows) == 5
assert {r["candidate"] for r in rows} == {
    f"candidate_{i:02d}" for i in range(1, 6)
}

row = next(r for r in rows if r["candidate"] == candidate)

assert row["peptide_id"] == "dbaasps_21078"
assert int(row["charge"]) == 7
assert int(row["multiplicity"]) == 1
assert int(row["natoms"]) == 307

data = Path(source).read_bytes()
assert hashlib.sha256(data).hexdigest() == row["input_xyz_sha256"]

lines = data.decode().splitlines()
assert int(lines[0]) == 307
assert len(lines) == 309

for line in lines[2:]:
    fields = line.split()
    assert len(fields) == 4
    assert all(math.isfinite(float(x)) for x in fields[1:])

print("INPUT VALIDATION PASS:", candidate)
PY

if [[ ! -x "${XTB}" ]]; then
    echo "ERROR: xTB executable missing"
    exit 1
fi

# Never delete or overwrite previous runs.
mkdir -p "${RUN_ROOT}"

if [[ -e "${OUT}" ]]; then
    echo "ERROR: Output directory already exists: ${OUT}"
    exit 1
fi

mkdir "${OUT}"
cp "${INPUT}" "${OUT}/input.xyz"

trap 'rc=$?; if (( rc != 0 )); then echo "exit_code=${rc}" > "${OUT}/_XTB_FAILED"; fi' EXIT

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

cd "${OUT}"

{
    echo "Peptide: dbaasps_21078"
    echo "Candidate: ${CANDIDATE}"
    echo "Job: ${SLURM_JOB_ID}"
    echo "Array index: ${SLURM_ARRAY_TASK_ID}"
    echo "Host: $(hostname)"
    echo "Method: GFN2-xTB ALPB(Water)"
    echo "Charge: +7"
    echo "Multiplicity: 1"
    echo "Source SHA256: $(sha256sum input.xyz)"
} > run_metadata.txt

echo "Starting xTB optimization: ${CANDIDATE}"

"${XTB}" input.xyz \
    --gfn 2 \
    --chrg 7 \
    --uhf 0 \
    --alpb water \
    --opt tight \
    --parallel "${SLURM_CPUS_PER_TASK}" \
    > xtb_opt.out 2>&1

test -s xtbopt.xyz

grep -qi "normal termination of xtb" xtb_opt.out
grep -qi "GEOMETRY OPTIMIZATION CONVERGED" xtb_opt.out

# Ensure optimized geometry preserves atom count and ordering.
"${PYTHON}" - <<'PY'
from pathlib import Path
import math

def read_xyz(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0])
    assert len(lines) >= n + 2
    atoms = []
    for line in lines[2:2+n]:
        p = line.split()
        assert len(p) == 4
        assert all(math.isfinite(float(v)) for v in p[1:])
        atoms.append(p[0])
    return atoms

initial = read_xyz("input.xyz")
optimized = read_xyz("xtbopt.xyz")

assert len(initial) == len(optimized) == 307
assert initial == optimized
print("OPTIMIZED XYZ VALIDATION PASS")
PY

echo "Starting xTB single point: ${CANDIDATE}"

"${XTB}" xtbopt.xyz \
    --gfn 2 \
    --chrg 7 \
    --uhf 0 \
    --alpb water \
    --pop \
    --wbo \
    --dipole \
    --parallel "${SLURM_CPUS_PER_TASK}" \
    > xtb_sp.out 2>&1

grep -qi "normal termination of xtb" xtb_sp.out

touch _XTB_COMPLETE

echo "XTB RECOVERY SUCCESS: ${CANDIDATE}"
