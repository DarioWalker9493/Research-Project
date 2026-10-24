#!/usr/bin/env bash
#SBATCH --partition=pibu_el8
#SBATCH --job-name=amd_linear_rec
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/qm/production/amd_linear_rec_%A_%a.out
#SBATCH --error=logs/qm/production/amd_linear_rec_%A_%a.err

set -Eeuo pipefail

PROJECT=/data/users/dwalker/Research-Project
PYTHON=/data/users/dwalker/conda-envs/research-project/bin/python
MANIFEST="$PROJECT/artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv"
GENERATOR="$PROJECT/src/qm/xTB_DFT_production/scripts/generate_amd_linear_recovery_conformers.py"
RELAXER="$PROJECT/src/qm/xTB_DFT_production/scripts/relax_amd_linear_recovery_conformers.py"
export OMP_NUM_THREADS=2
export OPENMM_CPU_THREADS=2
cd "$PROJECT"

[[ -f "$MANIFEST" && -f "$GENERATOR" && -f "$RELAXER" ]] || {
  echo 'Missing recovery manifest or source script' >&2; exit 1;
}

# Print only the requested manifest row's peptide ID. Revalidate original
# AF3 and xTB inputs against the immutable source hashes before calculation.
PID=$("$PYTHON" - "$MANIFEST" "${SLURM_ARRAY_TASK_ID:?}" "$PROJECT" <<'PY'
import csv
import hashlib
from pathlib import Path
import sys

manifest = Path(sys.argv[1])
index = int(sys.argv[2])
project = Path(sys.argv[3])
with manifest.open(newline='') as f:
    rows = list(csv.DictReader(f))
if len(rows) != 47 or len({r['peptide_id'] for r in rows}) != 47:
    raise RuntimeError('Unexpected cohort size or duplicate peptide IDs')
row = next((r for r in rows if int(r['array_index']) == index), None)
if row is None:
    raise IndexError(f'Array index {index} not present')

pid = row['peptide_id']
if not pid.startswith(('dbaasps_', 'dbaaspr_', 'dbaaspn_')) or not pid.split('_')[-1].isdigit():
    raise ValueError(f'Unexpected peptide identifier: {pid}')
xtb_xyz = project / 'data/qm/msa_free/xtb/gfn2_alpb_water' / pid / 'input.xyz'
with (project / 'src/qm/xTB_DFT_production/manifests/terminal_amd_only_manifest.csv').open(newline='') as f:
    matches = [r for r in csv.DictReader(f) if r['peptide_id'] == pid]
if len(matches) != 1 or matches[0]['sequence'] != row['sequence']:
    raise ValueError('AMD-only metadata mismatch')
af3 = Path(matches[0]['af3_model_cif'])
if not af3.is_absolute():
    af3 = project / af3
for path, key in ((xtb_xyz, 'original_xtb_input_sha256'), (af3, 'original_af3_sha256')):
    if hashlib.sha256(path.read_bytes()).hexdigest() != row[key]:
        raise ValueError(f'Unexpected source change: {path}')
for version in ('linear_v1', 'linear_relaxed_v1'):
    if (project / 'data/qm/msa_free/conformer_recovery' / pid / version).exists():
        raise FileExistsError(f'Output already exists: {pid}/{version}')
print(pid)
PY
)

echo "==== $PID (array ${SLURM_ARRAY_TASK_ID}) ===="
echo 'STEP 1: generate 5 candidates'
"$PYTHON" "$GENERATOR" --peptide-id "$PID"
echo 'STEP 2: OpenMM relaxation'
"$PYTHON" "$RELAXER" --peptide-id "$PID"
echo "RECOVERY_PREPARATION_COMPLETE $PID"
