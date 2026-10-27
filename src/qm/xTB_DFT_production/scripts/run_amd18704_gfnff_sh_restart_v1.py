#!/usr/bin/env python3
"""Resume a validated GFN-FF intermediate with GFN2, without modifying old data.

Targeted QC exception: CYS15 SG-HG (atoms 296-297), upper limit 1.360 A.
All other AMD-specific chemistry checks are unchanged from the v2 audit.
"""
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
from openmm import unit

from audit_amd28_restart_topology_v2 import read_xyz, sha
from prepare_amd_linear_recovery_inputs import validate as amd_validate
from run_amd9_non_scc_recovery_v1 import (
    BASE, XTB, load_context, run_xtb, write_report,
)

PID = "dbaasps_18704"
OLD = BASE / "amd9_non_scc_recovery_v1" / PID
DEST = BASE / "amd18704_gfnff_sh_restart_v1" / PID
SH_PAIR = (295, 296)  # Zero-based: atoms 296-297, CYS15 SG-HG
SH_MAX = 1.360
SCC_ERRORS = re.compile(
    r"self consistent charge iterator did not converge|"
    r"scf (?:is )?not converged|geometry optimization did not converge",
    re.I,
)


def chemistry_qc(path, top, elements, original, sequence):
    actual, xyz = read_xyz(path)
    if actual != elements:
        raise ValueError("Atom types/order changed")
    atoms = list(top.atoms())
    a, b = (atoms[i] for i in SH_PAIR)
    if not (
        a.name == "SG" and a.element.symbol == "S"
        and b.name == "HG" and b.element.symbol == "H"
        and a.residue.name == b.residue.name == "CYS"
        and a.residue.index == b.residue.index == 14
        and any({u.index, v.index} == set(SH_PAIR)
                for u, v in top.bonds())
    ):
        raise ValueError("The explicitly permitted CYS15 SG-HG bond differs")

    metrics = amd_validate(
        top, unit.Quantity(xyz, unit.angstrom), elements, len(sequence)
    )
    max_change = 0.0
    relaxed_distance = None
    for u, v in top.bonds():
        i, j = u.index, v.index
        d0 = float(np.linalg.norm(original[i] - original[j]))
        d1 = float(np.linalg.norm(xyz[i] - xyz[j]))
        max_change = max(max_change, abs(d1 - d0))
        if {i, j} == set(SH_PAIR):
            low, high = 0.68, SH_MAX
            relaxed_distance = d1
        elif "H" in (u.element.symbol, v.element.symbol):
            low, high = 0.68, 1.35
        else:
            low, high = 0.92, 1.95
        if not low <= d1 <= high:
            raise ValueError(
                f"Broken bond {i+1}-{j+1}: {d1:.5f} A "
                f"(allowed {low:.3f}-{high:.3f})"
            )
    if max_change > 0.45:
        raise ValueError(f"Max bonded-distance change {max_change:.5f} A > 0.45 A")
    if relaxed_distance is None:
        raise ValueError("Expected SG-HG bond missing")
    return {
        **metrics,
        "cys15_s_h_angstrom": round(relaxed_distance, 6),
        "max_bond_change_angstrom": round(max_change, 6),
        "sole_exception": "CYS15 SG-HG upper limit 1.360 A",
    }


def context():
    pid, meta, top, elements, original, _ = load_context(2)
    if pid != PID:
        raise ValueError("Cohort index no longer identifies dbaasps_18704")
    old = json.loads((OLD / "result.json").read_text())
    if old.get("peptide_id") != PID or old.get("pipeline_status") != "NO_QC_VALID_GFN2_START":
        raise ValueError("Unexpected historical AMD9 result status")
    pre = old.get("preoptimizations", {}).get("gfnff", {})
    if not (pre.get("status") == "RUN_OK"
            and pre.get("geometry_converged") is True
            and pre.get("chemistry_qc") == "REVIEW"):
        raise ValueError("Existing GFN-FF preoptimization is not as expected")
    src = OLD / "preopt_gfnff" / "xtbopt.xyz"
    if not src.is_file() or sha(src) != pre.get("xtbopt_sha256"):
        raise ValueError("Existing GFN-FF XYZ checksum mismatch")
    metrics = chemistry_qc(src, top, elements, original, meta["sequence"])
    if DEST.exists():
        raise FileExistsError(f"Refusing to overwrite {DEST}")
    if not XTB.is_file():
        raise FileNotFoundError(XTB)
    return meta, top, elements, original, src, metrics


def main(check_only=False):
    meta, top, elements, original, src, metrics = context()
    print(f"PRECHECK PASS {PID}: GFN-FF source {src}", flush=True)
    print(f"  S-H distance: {metrics['cys15_s_h_angstrom']:.6f} A", flush=True)
    if check_only:
        return 0

    DEST.parent.mkdir(parents=True, exist_ok=True)
    DEST.mkdir(exist_ok=False)
    report = {
        "peptide_id": PID,
        "charge": int(meta["charge"]),
        "multiplicity": int(meta["multiplicity"]),
        "source": str(src),
        "source_sha256": sha(src),
        "source_chemistry_qc": metrics,
        "status": "STARTED",
        "final_requires_independent_qc": True,
    }
    report_file = DEST / "result.json"
    write_report(report_file, report)
    deadline = time.monotonic() + 22.5 * 3600
    charge = int(meta["charge"])

    sp_dir = DEST / "gfn2_sp"
    sp = run_xtb(
        sp_dir, src, method="gfn2", charge=charge,
        optimize=0, timeout_sec=20 * 60, deadline=deadline,
    )
    report["singlepoint"] = sp
    write_report(report_file, report)
    if sp.get("status") != "RUN_OK" or "total_energy_Eh" not in sp:
        report["status"] = "GFN2_SINGLEPOINT_FAILED"
        write_report(report_file, report)
        print(f"FINAL_RESULT={PID} {report['status']}", flush=True)
        return 3

    stage = DEST / "gfn2_final"
    result = run_xtb(
        stage, src, method="gfn2", charge=charge,
        optimize=3000, timeout_sec=18 * 3600, deadline=deadline,
    )
    result["chemistry_qc"] = "NOT_CHECKED"
    final = stage / "xtbopt.xyz"
    if final.is_file():
        try:
            result["chemistry_metrics"] = chemistry_qc(
                final, top, elements, original, meta["sequence"]
            )
            result["chemistry_qc"] = "PASS"
        except Exception as exc:
            result["chemistry_qc"] = "REVIEW"
            result["chemistry_reason"] = str(exc)
    logs = ((stage / "xtb.out").read_text(errors="replace") + "\n"
            + (stage / "xtb.err").read_text(errors="replace"))
    negative_markers = bool(SCC_ERRORS.search(logs)) or (stage / "NOT_CONVERGED").exists()
    result["negative_convergence_markers"] = negative_markers
    report["final"] = result
    success = (
        result["status"] == "RUN_OK"
        and result["geometry_converged"] is True
        and result["chemistry_qc"] == "PASS"
        and not negative_markers
    )
    report["status"] = "XTB_CONVERGED_QC_PASS" if success else "NOT_FINAL_QM_RESULT"
    if success:
        report["selected_final"] = str(final)
        report["selected_final_sha256"] = sha(final)
    write_report(report_file, report)
    print(f"FINAL_RESULT={PID} {report['status']} QC={result['chemistry_qc']}", flush=True)
    return 0 if success else 3


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("--check", "--run"):
        sys.exit("Usage: script.py --check | --run")
    try:
        sys.exit(main(check_only=(sys.argv[1] == "--check")))
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        sys.exit(2)
