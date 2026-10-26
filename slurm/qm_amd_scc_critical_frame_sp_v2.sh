#!/bin/bash
#SBATCH --job-name=amd_critical_sp
#SBATCH --partition=pibu_el8
#SBATCH --array=0-1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --output=logs/qm/recovery/amd_critical_sp_%A_%a.out
#SBATCH --error=logs/qm/recovery/amd_critical_sp_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

ROOT=/data/users/dwalker/Research-Project
ENV=/data/users/dwalker/conda-envs/research-project
export PATH="$ENV/bin:$PATH"
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

case "$SLURM_ARRAY_TASK_ID" in
    0)
        PID=dbaasps_10646
        PARENT=amd22_scc_opt_restart_v3_24h_loose
        STAGE=optimization
        ;;
    1)
        PID=dbaasps_10391
        PARENT=amd4_original_loose_scc_v1
        STAGE=.
        ;;
    *)
        exit 1
        ;;
esac

BASE="$ROOT/data/qm/msa_free/xtb_recovery"
SOURCE="$BASE/$PARENT/$PID/$STAGE"
DEST="$BASE/amd_scc_critical_frame_sp_v2/$PID"

mkdir -p "$(dirname "$DEST")"
mkdir "$DEST"

export ROOT PID SOURCE DEST

CHARGE=$("$ENV/bin/python" - <<'PY'
import csv
import json
import os
import sys
import tempfile
from pathlib import Path

root = Path(os.environ["ROOT"])
pid = os.environ["PID"]
source = Path(os.environ["SOURCE"])
dest = Path(os.environ["DEST"])

sys.path.insert(
    0, str(root / "src/qm/xTB_DFT_production/scripts")
)

from audit_amd28_restart_topology_v2 import (
    build_topology, check_candidate, read_xyz, sha
)
from run_amd22_restart_last_v3 import recent_frames

manifest = root / (
    "artifacts/qm_xtb_recovery_20261009/"
    "msa_free_remaining_recovery_v1.csv"
)

with manifest.open(newline="") as f:
    rows = [
        r for r in csv.DictReader(f)
        if r["peptide_id"] == pid and r["group"] == "amd_only"
    ]

if len(rows) != 1:
    raise ValueError("AMD manifest mismatch")

meta = rows[0]
top, elements, original = build_topology(
    pid, meta["sequence"]
)

def validate(path):
    actual, coords = read_xyz(path)
    if actual != elements:
        raise ValueError("Atom ordering mismatch")
    return check_candidate(
        top, elements, original, coords,
        len(meta["sequence"])
    )

selected = None
metrics = None
label = None

last = source / "xtblast.xyz"

if last.is_file():
    try:
        metrics = validate(last)
        selected = last.read_text()
        label = "xtblast.xyz"
    except Exception as exc:
        print("Last geometry rejected:", exc, file=sys.stderr)

if selected is None:
    trajectory = source / "xtbopt.log"
    if not trajectory.is_file():
        raise FileNotFoundError(trajectory)

    _, frames = recent_frames(trajectory, elements)

    with tempfile.TemporaryDirectory() as temp:
        temp_xyz = Path(temp) / "candidate.xyz"

        for frame_number, contents in reversed(frames):
            temp_xyz.write_text(contents)
            try:
                metrics = validate(temp_xyz)
                selected = contents
                label = f"trajectory_frame_{frame_number}"
                break
            except Exception:
                continue

if selected is None:
    raise ValueError(
        "No chemistry-QC-passing geometry found "
        "among xtblast and last 25 frames"
    )

output = dest / "input.xyz"
output.write_text(selected)

validate(output)

(dest / "source_info.json").write_text(
    json.dumps({
        "peptide_id": pid,
        "source_stage": str(source),
        "selected_geometry": label,
        "xyz_sha256": sha(output),
        "charge": int(meta["charge"]),
        "geometry_qc": metrics,
    }, indent=2) + "\n"
)

print(
    f"Selected geometry: {label}",
    file=sys.stderr
)

print(meta["charge"])
PY
)

echo "PEPTIDE=$PID CHARGE=$CHARGE"
cat "$DEST/source_info.json"

for TEMP in 300 1000; do
    RUN="$DEST/${TEMP}K"
    mkdir "$RUN"

    cp "$DEST/input.xyz" "$RUN/input.xyz"

    cat > "$RUN/xcontrol" <<'EOF'
$scc
 maxiterations=2000
 broydamp=0.2
$end
EOF

    cd "$RUN"

    if "$ENV/bin/xtb" input.xyz \
        --gfn 2 \
        --chrg "$CHARGE" \
        --uhf 0 \
        --alpb water \
        --etemp "$TEMP" \
        --input xcontrol \
        --parallel 4 \
        --iterations 2000 \
        --norestart \
        --sp \
        > xtb.out 2> xtb.err; then
        RC=0
    else
        RC=$?
    fi

    echo "$RC" > exit_code.txt

    if (( RC == 0 )) && \
       grep -Eiq "normal termination of xtb" xtb.out xtb.err && \
       grep -Eiq "TOTAL ENERGY" xtb.out; then
        echo "$PID ${TEMP}K: SCC PASS"
    else
        echo "$PID ${TEMP}K: SCC FAILED"
    fi
done

echo "COMPARISON COMPLETE: $PID"
