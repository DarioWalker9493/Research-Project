#!/usr/bin/env python3
"""Three targeted AMD GFN2-FIRE recoveries; old results read-only."""
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from run_amd5_gfn2_restart_v1 import XTB, context
from run_amd9_non_scc_recovery_v1 import BASE
from audit_amd28_restart_topology_v2 import read_xyz, check_candidate, sha

# Expected 1-based topology atom indices.
CASES = (
    ("dbaasps_10646", "LEU", 14, "ARG", 11, 273, 274, 208),
    ("dbaasps_10647", "GLY", 18, "LYS", 15, 355, 356, 297),
    ("dbaasps_5970",  "ARG", 7,  "ARG", 5,  110, 111, 71),
)
DEST = BASE / "amd3_fire_nh_release_v1"


def atom_named(top, residue, pos, name):
    matches = [
        a for a in top.atoms()
        if a.residue.name == residue
        and a.residue.index + 1 == pos
        and a.name == name
    ]
    if len(matches) != 1:
        raise ValueError(f"Nonunique atom: {residue}{pos}:{name}")
    return matches[0]


def prepare(spec):
    pid, donor_res, donor_pos, accept_res, accept_pos, ni, hi, oi = spec
    meta, top, elements, original, source, *_ = context(pid)

    n = atom_named(top, donor_res, donor_pos, "N")
    h = atom_named(top, donor_res, donor_pos, "H")
    o = atom_named(top, accept_res, accept_pos, "O")

    if (n.index+1, h.index+1, o.index+1) != (ni, hi, oi):
        raise ValueError(f"Unexpected atom indices for {pid}")

    bonds = {
        frozenset((a.index, b.index))
        for a, b in top.bonds()
    }
    if frozenset((n.index, h.index)) not in bonds:
        raise ValueError(f"Donor N-H not covalent: {pid}")

    c = atom_named(top, accept_res, accept_pos, "C")
    if frozenset((c.index, o.index)) not in bonds:
        raise ValueError(f"Acceptor O not a peptide carbonyl: {pid}")

    symbols, xyz = read_xyz(source)
    if symbols != elements:
        raise ValueError("Source atom order differs")

    qc = check_candidate(
        top, elements, original, xyz, len(meta["sequence"])
    )
    nh = float(np.linalg.norm(xyz[n.index] - xyz[h.index]))
    oh = float(np.linalg.norm(xyz[o.index] - xyz[h.index]))

    print(
        f"READY {pid}: q={int(meta['charge']):+d} "
        f"atoms={len(elements)} N-H={nh:.3f} A "
        f"H...O={oh:.3f} A constraint={ni},{hi} "
        f"sha={sha(source)[:12]}",
        flush=True
    )

    if nh > 1.15 or oh < 1.40:
        print(
            f"  WARNING {pid}: shared/elongated source proton; "
            "constrained restoration is exploratory",
            flush=True
        )

    return meta, top, elements, original, source, qc, n.index, h.index, o.index


def save(path, report):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(report, indent=2) + "\n")
    tmp.replace(path)


def do_stage(out, name, input_xyz, meta, top, elements,
             original, ni, hi, oi, constrained):

    folder = out / name
    folder.mkdir(exist_ok=False)
    shutil.copyfile(input_xyz, folder / "input.xyz")

    xcontrol = (
        "$scc\n"
        " maxiterations=2000\n"
        " broydamp=0.2\n"
        "$end\n"
        "$opt\n"
        " engine=inertial\n"
        "$end\n"
    )
    if constrained:
        xcontrol += (
            "$constrain\n"
            " force constant=0.20\n"
            f" distance: {ni+1}, {hi+1}, 1.03\n"
            "$end\n"
        )
    (folder / "xcontrol").write_text(xcontrol)

    cmd = [
        str(XTB), "input.xyz",
        "--gfn", "2",
        "--chrg", str(int(meta["charge"])),
        "--uhf", "0",
        "--alpb", "water",
        "--parallel", str(int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))),
        "--etemp", "300",
        "--iterations", "2000",
        "--input", "xcontrol",
        "--norestart",
        "--opt", "loose",
        "--cycles", "200" if constrained else "400",
    ]
    (folder / "command.json").write_text(
        json.dumps(cmd, indent=2) + "\n"
    )

    began = time.monotonic()
    timeout = False
    rc = None

    print(f"RUN {name}", flush=True)
    with (
        (folder / "xtb.out").open("x") as so,
        (folder / "xtb.err").open("x") as se
    ):
        try:
            rc = subprocess.run(
                cmd, cwd=folder, stdout=so, stderr=se,
                timeout=2*3600 if constrained else 3*3600,
                check=False,
            ).returncode
        except subprocess.TimeoutExpired:
            timeout = True

    combined = (
        (folder / "xtb.out").read_text(errors="replace")
        + "\n"
        + (folder / "xtb.err").read_text(errors="replace")
    )

    normal = bool(re.search(
        r"^\s*normal termination of xtb\s*$",
        combined, re.I | re.M
    ))
    converged = bool(re.search(
        r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
        combined, re.I
    ))
    fatal = bool(re.search(
        r"abnormal termination of xtb|"
        r"self consistent charge iterator did not converge|"
        r"scf: Setup of Coulomb evaluator failed",
        combined, re.I
    ))
    constraint_seen = (
        bool(re.search(
            rf"constraining bond\s+{ni+1}\s+{hi+1}\b",
            combined, re.I
        ))
        if constrained else None
    )

    result = {
        "return_code": rc,
        "timed_out": timeout,
        "normal_termination": normal,
        "geometry_converged": converged,
        "fatal_error": fatal,
        "constrained": constrained,
        "constraint_confirmed": constraint_seen,
        "elapsed_sec": round(time.monotonic()-began, 1),
        "chemistry_qc": "NOT_CHECKED",
        "input_sha256": sha(folder / "input.xyz"),
    }

    xyz_path = folder / "xtbopt.xyz"

    if xyz_path.is_file():
        result["xyz_sha256"] = sha(xyz_path)
        try:
            symbols, xyz = read_xyz(xyz_path)
            if symbols != elements:
                raise ValueError("Atom order changed")

            metrics = check_candidate(
                top, elements, original, xyz,
                len(meta["sequence"])
            )
            nh = float(np.linalg.norm(xyz[ni] - xyz[hi]))
            oh = float(np.linalg.norm(xyz[oi] - xyz[hi]))

            result.update({
                "N_H_A": nh,
                "H_O_A": oh,
                "chemistry_metrics": metrics,
            })

            # Conservative screening: shared protons require review.
            if not (0.90 <= nh <= 1.15 and oh >= 1.40):
                raise ValueError(
                    f"Proton-sharing/transfer review: "
                    f"N-H={nh:.3f}, H...O={oh:.3f} A"
                )
            result["chemistry_qc"] = "PASS"

        except Exception as exc:
            result["chemistry_qc"] = "REVIEW"
            result["chemistry_reason"] = str(exc)

    can_continue = (
        rc == 0 and not timeout and normal and not fatal
        and result["chemistry_qc"] == "PASS"
        and (not constrained or constraint_seen)
    )
    accepted = can_continue and (constrained or converged)

    result["status"] = (
        "QC_PASS_INTERMEDIATE"
        if constrained and accepted
        else "FREE_QM_QC_PASS_PENDING_AUDIT"
        if accepted else "REVIEW"
    )

    print(
        f"STAGE {name}: {result['status']} "
        f"converged={converged} QC={result['chemistry_qc']}",
        flush=True
    )
    return result, accepted


def main():
    if len(sys.argv) == 2 and sys.argv[1] == "--preflight":
        for spec in CASES:
            prepare(spec)
        print("AMD3_FIRE_PREFLIGHT_PASS")
        return 0

    if len(sys.argv) != 2:
        raise ValueError("Usage: --preflight | 0 | 1 | 2")

    idx = int(sys.argv[1])
    if not 0 <= idx < len(CASES):
        raise ValueError("Array index must be 0..2")

    job = os.environ.get("SLURM_JOB_ID")
    if not job:
        raise ValueError("Submit via sbatch")

    spec = CASES[idx]
    pid = spec[0]

    meta, top, elems, original, source, qc, ni, hi, oi = (
        prepare(spec)
    )

    out = DEST / pid / f"job_{job}"
    out.mkdir(parents=True, exist_ok=False)

    report = {
        "peptide_id": pid,
        "source": str(source),
        "source_sha256": sha(source),
        "source_chemistry_qc": qc,
        "status": "STARTED",
        "stages": {},
        "independent_chemistry_review_required": True,
    }
    result_path = out / "result.json"
    save(result_path, report)

    first, ok = do_stage(
        out, "constrained_fire", source,
        meta, top, elems, original,
        ni, hi, oi, constrained=True
    )
    report["stages"]["constrained_fire"] = first
    save(result_path, report)

    if not ok:
        report["status"] = "CONSTRAINED_STAGE_REVIEW"
        save(result_path, report)
        return 3

    second, ok = do_stage(
        out, "unconstrained_fire",
        out / "constrained_fire" / "xtbopt.xyz",
        meta, top, elems, original,
        ni, hi, oi, constrained=False
    )
    report["stages"]["unconstrained_fire"] = second

    if ok:
        report["status"] = (
            "FREE_GFN2_QC_PASS_PENDING_INDEPENDENT_AUDIT"
        )
        report["selected_xyz"] = str(
            out / "unconstrained_fire" / "xtbopt.xyz"
        )
    else:
        report["status"] = "NOT_FINAL_QM_RESULT"

    save(result_path, report)
    print("FINAL:", report["status"], flush=True)
    return 0 if ok else 3


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(
            f"FATAL {type(exc).__name__}: {exc}",
            file=sys.stderr, flush=True
        )
        sys.exit(2)
