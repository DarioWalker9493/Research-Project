#!/bin/bash
#SBATCH --job-name=amd_geomtemp
#SBATCH --partition=pibu_el8
#SBATCH --array=0-3
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=logs/qm/recovery/amd_geomtemp_%A_%a.out
#SBATCH --error=logs/qm/recovery/amd_geomtemp_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

ROOT=/data/users/dwalker/Research-Project
ENV=/data/users/dwalker/conda-envs/research-project
BASE="$ROOT/data/qm/msa_free/xtb_recovery"

export PATH="$ENV/bin:$PATH"
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

case "$SLURM_ARRAY_TASK_ID" in
    0) PID=dbaasps_10646; TEMP=300 ;;
    1) PID=dbaasps_10646; TEMP=1000 ;;
    2) PID=dbaasps_10391; TEMP=300 ;;
    3) PID=dbaasps_10391; TEMP=1000 ;;
    *) exit 1 ;;
esac

SOURCE="$BASE/amd_scc_critical_frame_sp_v2/$PID"
DEST="$BASE/amd_scc_geomtemp_pilot_v3/$PID/${TEMP}K"

mkdir -p "$(dirname "$DEST")"
mkdir "$DEST"

export ROOT PID TEMP SOURCE DEST

# Independently verify the saved restart geometry and charge.
CHARGE=$("$ENV/bin/python" - <<'PY'
import csv
import json
import os
import sys
from pathlib import Path

root = Path(os.environ["ROOT"])
pid = os.environ["PID"]
source = Path(os.environ["SOURCE"])

sys.path.insert(
    0, str(root / "src/qm/xTB_DFT_production/scripts")
)

from audit_amd28_restart_topology_v2 import (
    build_topology, check_candidate, read_xyz, sha
)

manifest = root / (
    "artifacts/qm_xtb_recovery_20261009/"
    "msa_free_remaining_recovery_v1.csv"
)

with manifest.open(newline="") as f:
    rows = [
        r for r in csv.DictReader(f)
        if r["peptide_id"] == pid
        and r["group"] == "amd_only"
    ]

if len(rows) != 1:
    raise ValueError("AMD manifest mismatch")

meta = rows[0]
info = json.loads((source / "source_info.json").read_text())
xyz = source / "input.xyz"

if int(meta["multiplicity"]) != 1:
    raise ValueError("Unexpected multiplicity")

if info["peptide_id"] != pid:
    raise ValueError("Source peptide ID mismatch")

if int(info["charge"]) != int(meta["charge"]):
    raise ValueError("Charge mismatch")

if sha(xyz) != info["xyz_sha256"]:
    raise ValueError("Source XYZ checksum mismatch")

top, elements, original = build_topology(
    pid, meta["sequence"]
)

actual, coords = read_xyz(xyz)
if actual != elements:
    raise ValueError("Atom ordering mismatch")

check_candidate(
    top, elements, original, coords,
    len(meta["sequence"])
)

print(meta["charge"])
PY
)

cp "$SOURCE/input.xyz" "$DEST/input.xyz"

cat > "$DEST/xcontrol" <<'EOF'
$scc
 maxiterations=2000
 broydamp=0.2
$end
EOF

cd "$DEST"

echo "PEPTIDE=$PID TEMPERATURE=$TEMP CHARGE=$CHARGE"
echo "SOURCE=$SOURCE/input.xyz"

set +e
timeout 13800 "$ENV/bin/xtb" input.xyz \
    --gfn 2 \
    --chrg "$CHARGE" \
    --uhf 0 \
    --alpb water \
    --etemp "$TEMP" \
    --input xcontrol \
    --parallel 4 \
    --iterations 2000 \
    --opt loose \
    --cycles 600 \
    --norestart \
    > xtb.out 2> xtb.err
RC=$?
set -e

echo "$RC" > exit_code.txt
export RC

# Classify convergence and chemistry QC without changing xTB outputs.
"$ENV/bin/python" - <<'PY'
import csv
import json
import os
import re
import sys
from pathlib import Path

root = Path(os.environ["ROOT"])
dest = Path(os.environ["DEST"])
pid = os.environ["PID"]
temp = int(os.environ["TEMP"])
rc = int(os.environ["RC"])

sys.path.insert(
    0, str(root / "src/qm/xTB_DFT_production/scripts")
)

from audit_amd28_restart_topology_v2 import (
    build_topology, check_candidate, read_xyz, sha
)

manifest = root / (
    "artifacts/qm_xtb_recovery_20261009/"
    "msa_free_remaining_recovery_v1.csv"
)

with manifest.open(newline="") as f:
    meta = next(
        r for r in csv.DictReader(f)
        if r["peptide_id"] == pid and r["group"] == "amd_only"
    )

out = (dest / "xtb.out").read_text(errors="replace")
err = (dest / "xtb.err").read_text(errors="replace")
combined = out + "\n" + err
xyz = dest / "xtbopt.xyz"

report = {
    "peptide_id": pid,
    "temperature_K": temp,
    "method": "GFN2-xTB",
    "solvent": "ALPB water",
    "optimization": "loose",
    "charge": int(meta["charge"]),
    "input_sha256": sha(dest / "input.xyz"),
    "xtb_exit_code": rc,
    "qc_status": "NOT_RUN",
    "status": "XTB_FAILED",
}

normal = bool(re.search(
    r"normal termination of xtb", combined, re.I
))
converged = bool(re.search(
    r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
    combined, re.I
))

if rc == 0 and normal and converged and xyz.is_file():
    report["status"] = "XTB_CONVERGED"

    try:
        top, elements, original = build_topology(
            pid, meta["sequence"]
        )
        actual, coords = read_xyz(xyz)

        if actual != elements:
            raise ValueError("Final atom ordering mismatch")

        metrics = check_candidate(
            top, elements, original, coords,
            len(meta["sequence"])
        )

        report["qc_status"] = "PASS"
        report["qc_metrics"] = metrics
        report["optimized_sha256"] = sha(xyz)

    except Exception as exc:
        report["qc_status"] = "REVIEW"
        report["qc_reason"] = str(exc)

elif rc == 124:
    report["status"] = "INTERNAL_TIMEOUT"
elif rc == 0 and normal:
    report["status"] = "GEOMETRY_NOT_CONVERGED"

with (dest / "qc_summary.json").open("x") as f:
    json.dump(report, f, indent=2)
    f.write("\n")

print(
    f"FINAL_RESULT={pid} {temp}K "
    f"{report['status']} "
    f"QC={report['qc_status']}"
)
PY
