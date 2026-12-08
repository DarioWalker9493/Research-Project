#!/usr/bin/env bash
#SBATCH --job-name=amd5_probe
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=logs/qm/recovery/amd5_probe_%j.out
#SBATCH --error=logs/qm/recovery/amd5_probe_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="data/qm/msa_free/xtb_recovery"
DEST="$ROOT/amd5_restart_probe_v1/dbaasps_10646"

if [[ -e "$DEST" ]]; then
    echo "FATAL: Output already exists: $DEST" >&2
    exit 2
fi

mkdir -p "$DEST"

python - <<'PY'
import json
import shutil
from pathlib import Path
import sys

root = Path.cwd()
sys.path.insert(
    0, str(root / "src/qm/xTB_DFT_production/scripts")
)

from audit_amd28_restart_topology_v2 import sha

pid = "dbaasps_10646"
base = root / "data/qm/msa_free/xtb_recovery"

previous = (
    base / "amd5_gfn1_warmstart_v1"
    / pid / "result.json"
)
report = json.loads(previous.read_text())

source = Path(report["source"])

expected = (
    base / "amd9_non_scc_recovery_v1"
    / pid / "preopt_gfnff" / "xtbopt.xyz"
)

assert report["status"] == "NOT_FINAL_QM_RESULT"
assert source.resolve() == expected.resolve()
assert source.is_file()
assert sha(source) == report["source_sha256"]
assert report["charge"] == 14

dest = base / "amd5_restart_probe_v1" / pid
shutil.copyfile(source, dest / "input.xyz")

assert sha(source) == sha(dest / "input.xyz")

(dest / "source_provenance.json").write_text(
    json.dumps({
        "peptide_id": pid,
        "source": str(source),
        "source_sha256": sha(source),
        "charge": 14,
        "method": "GFN2-xTB",
        "electronic_temperature_K": 1000,
        "purpose": "SCC restart generation probe"
    }, indent=2) + "\n"
)

print("SOURCE PROVENANCE PASS", flush=True)
PY

cd "$DEST"

cat > xcontrol <<'EOF'
$scc
 maxiterations=2000
 broydamp=0.2
$end
EOF

XTB="/data/users/dwalker/conda-envs/research-project/bin/xtb"

set +e

"$XTB" input.xyz \
    --gfn 2 \
    --chrg 14 \
    --uhf 0 \
    --alpb water \
    --parallel 4 \
    --etemp 1000 \
    --iterations 2000 \
    --input xcontrol \
    --sp \
    > xtb.out 2> xtb.err

RC=$?

set -e

echo "XTB_RETURN_CODE=$RC"

if grep -qi "normal termination of xtb" xtb.out xtb.err; then
    echo "NORMAL_TERMINATION=YES"
else
    echo "NORMAL_TERMINATION=NO"
fi

if [[ -s xtbrestart ]]; then
    echo "RESTART_PRESENT=YES"
    ls -lh xtbrestart
else
    echo "RESTART_PRESENT=NO"
fi

if [[ "$RC" -eq 0 ]] \
    && grep -qi "normal termination of xtb" xtb.out xtb.err \
    && [[ -s xtbrestart ]]; then
    echo "AMD5_RESTART_PROBE_PASS"
else
    echo "AMD5_RESTART_PROBE_REVIEW"
    exit 3
fi
