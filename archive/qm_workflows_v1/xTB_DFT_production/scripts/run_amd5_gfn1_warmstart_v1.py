#!/usr/bin/env python3
"""Recovery of five AMD peptides using GFN1 and GFN2 warmstarts.

All original data are read-only. Intermediates are not final QM results.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

from audit_amd28_restart_topology_v2 import (
    read_xyz, check_candidate, sha,
)
from run_amd9_non_scc_recovery_v1 import (
    BASE, XTB, SOURCES, load_context,
)

IDS = (
    "dbaasps_10646",
    "dbaasps_10647",
    "dbaasps_10648",
    "dbaasps_5852",
    "dbaasps_5970",
)

OLD = BASE / "amd9_non_scc_recovery_v1"
DEST = BASE / "amd5_gfn1_warmstart_v1"

GOOD = re.compile(
    r"^\s*normal termination of xtb\s*$", re.M | re.I
)
CONV = re.compile(
    r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED", re.I
)
BAD = re.compile(
    r"abnormal termination of xtb|"
    r"self consistent charge iterator did not converge|"
    r"scf (?:is )?not converged|"
    r"geometry optimization did not converge|"
    r"FAILED TO CONVERGE GEOMETRY OPTIMIZATION",
    re.I,
)
ENERGY = re.compile(
    r"\bTOTAL ENERGY\s+([+-]?\d+(?:\.\d+)?)\s+Eh",
    re.I,
)


def save(path, record):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(
        json.dumps(record, indent=2) + "\n",
        encoding="utf-8",
    )
    tmp.replace(path)


def context(pid):
    matching = [
        i for i, item in enumerate(SOURCES)
        if item[0] == pid
    ]

    if len(matching) != 1:
        raise ValueError(f"AMD9 cohort mismatch: {pid}")

    got, meta, top, elements, original, _ = (
        load_context(matching[0])
    )

    if got != pid:
        raise ValueError("Peptide ID mismatch")

    report = json.loads(
        (OLD / pid / "result.json").read_text()
    )

    if report.get("pipeline_status") != "NOT_FINAL_QM_RESULT":
        raise ValueError(f"Unexpected old result for {pid}")

    pre = report.get(
        "preoptimizations", {}
    ).get("gfnff", {})

    if not (
        pre.get("status") == "RUN_OK"
        and pre.get("geometry_converged") is True
        and pre.get("chemistry_qc") == "PASS_INTERMEDIATE_ONLY"
    ):
        raise ValueError(
            f"No accepted GFN-FF preoptimization: {pid}"
        )

    xyz = OLD / pid / "preopt_gfnff" / "xtbopt.xyz"

    if (
        not xyz.is_file()
        or sha(xyz) != pre.get("xtbopt_sha256")
    ):
        raise ValueError(
            f"GFN-FF source/checksum mismatch: {pid}"
        )

    actual, coords = read_xyz(xyz)

    if actual != elements:
        raise ValueError("Atom order mismatch")

    qc = check_candidate(
        top, elements, original, coords,
        len(meta["sequence"]),
    )

    if (DEST / pid).exists():
        raise FileExistsError(
            f"Refusing to overwrite: {DEST / pid}"
        )

    if not XTB.is_file():
        raise FileNotFoundError(XTB)

    return meta, top, elements, original, xyz, qc


def qc_structure(path, top, elements, original, seq):
    actual, coords = read_xyz(path)

    if actual != elements:
        raise ValueError("Atom order/composition changed")

    return check_candidate(
        top, elements, original, coords, len(seq)
    )


def run_xtb(
    folder, source, charge, method, *,
    temp=300, cycles=0, engine=None,
    restart=None, timeout=3600, deadline,
):
    folder.mkdir(exist_ok=False)
    shutil.copyfile(source, folder / "input.xyz")

    if restart is not None:
        if (
            not restart.is_file()
            or restart.stat().st_size == 0
        ):
            raise ValueError(
                f"Missing electronic restart: {restart}"
            )

        shutil.copyfile(
            restart, folder / "xtbrestart"
        )

    xcontrol = (
        "$scc\n"
        " maxiterations=2000\n"
        " broydamp=0.2\n"
        "$end\n"
    )

    if engine:
        xcontrol += (
            f"$opt\n engine={engine}\n$end\n"
        )

    (folder / "xcontrol").write_text(xcontrol)

    cmd = [
        str(XTB), "input.xyz",
        "--gfn", str(method),
        "--chrg", str(charge),
        "--uhf", "0",
        "--alpb", "water",
        "--parallel", str(
            int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
        ),
        "--etemp", str(temp),
        "--iterations", "2000",
        "--input", "xcontrol",
        "--restart" if restart else "--norestart",
    ]

    if cycles:
        cmd += [
            "--opt", "loose",
            "--cycles", str(cycles),
        ]
    else:
        cmd += ["--sp"]

    (folder / "command.json").write_text(
        json.dumps(cmd, indent=2) + "\n"
    )

    remaining = int(deadline - time.monotonic())

    if remaining < 180:
        return {
            "status": "NO_TIME",
            "command": cmd,
        }

    allowed = min(timeout, remaining)

    print(
        f"RUN {folder.name}: GFN{method}, "
        f"T={temp}K, cycles={cycles}, "
        f"timeout={allowed}s",
        flush=True,
    )

    began = time.monotonic()
    rc = None
    expired = False

    with (
        (folder / "xtb.out").open("x") as so,
        (folder / "xtb.err").open("x") as se,
    ):
        try:
            process = subprocess.run(
                cmd,
                cwd=folder,
                stdout=so,
                stderr=se,
                timeout=allowed,
                check=False,
            )
            rc = process.returncode
        except subprocess.TimeoutExpired:
            expired = True

    output = (
        (folder / "xtb.out").read_text(errors="replace")
        + "\n"
        + (folder / "xtb.err").read_text(errors="replace")
    )

    normal = bool(GOOD.search(output))
    converged = (
        bool(CONV.search(output)) if cycles else None
    )

    negative = (
        bool(BAD.search(output))
        or (folder / "NOT_CONVERGED").exists()
    )

    if expired:
        status = "TIMEOUT"
    elif rc != 0 or not normal or negative:
        status = "RUN_FAILED"
    elif cycles and not converged:
        status = "GEOMETRY_NOT_CONVERGED"
    else:
        status = "CONVERGED" if cycles else "SP_PASS"

    record = {
        "status": status,
        "return_code": rc,
        "timed_out": expired,
        "normal_termination": normal,
        "geometry_converged": converged,
        "negative_markers": negative,
        "elapsed_sec": round(
            time.monotonic() - began, 2
        ),
        "command": cmd,
        "input_sha256": sha(folder / "input.xyz"),
    }

    energies = ENERGY.findall(output)

    if energies:
        record["energy_Eh"] = float(energies[-1])

    opt = folder / "xtbopt.xyz"

    if opt.is_file():
        record["xtbopt_sha256"] = sha(opt)

    wavefunction = folder / "xtbrestart"

    if wavefunction.is_file():
        record["xtbrestart_sha256"] = sha(
            wavefunction
        )

    return record


def run(index):
    pid = IDS[index]

    meta, top, elements, original, source, source_qc = (
        context(pid)
    )

    folder = DEST / pid
    folder.parent.mkdir(parents=True, exist_ok=True)
    folder.mkdir(exist_ok=False)

    report = {
        "peptide_id": pid,
        "source": str(source),
        "source_sha256": sha(source),
        "charge": int(meta["charge"]),
        "source_chemistry_qc": source_qc,
        "status": "STARTED",
        "stages": {},
        "final_independent_qc_required": True,
    }

    report_path = folder / "result.json"
    save(report_path, report)

    deadline = time.monotonic() + 22.5 * 3600
    charge = int(meta["charge"])
    seq = meta["sequence"]

    def stage(name, xyz, method, **kwargs):
        target = folder / name

        record = run_xtb(
            target, xyz, charge, method,
            deadline=deadline, **kwargs,
        )

        opt = target / "xtbopt.xyz"

        if (
            record["status"] == "CONVERGED"
            and opt.is_file()
        ):
            try:
                record["chemistry_metrics"] = (
                    qc_structure(
                        opt, top, elements, original, seq
                    )
                )
                record["chemistry_qc"] = "PASS"
            except Exception as exc:
                record["chemistry_qc"] = "REVIEW"
                record["chemistry_reason"] = str(exc)
        else:
            record["chemistry_qc"] = "NOT_CHECKED"

        report["stages"][name] = record
        save(report_path, report)

        print(
            f"STAGE={pid} {name} "
            f"status={record['status']} "
            f"QC={record['chemistry_qc']}",
            flush=True,
        )

        return record

    def accept(name, record):
        if (
            record["status"] == "CONVERGED"
            and record["chemistry_qc"] == "PASS"
        ):
            final = folder / name / "xtbopt.xyz"

            report["status"] = "XTB_CONVERGED_QC_PASS"
            report["selected_final"] = str(final)
            report["selected_final_sha256"] = sha(final)
            report["selected_arm"] = name

            save(report_path, report)

            print(
                f"FINAL_RESULT={pid} "
                f"XTB_CONVERGED_QC_PASS ARM={name}",
                flush=True,
            )
            return True

        return False

    # ARM 1: GFN1 preoptimization -> GFN2 at 300 K.
    gfn1 = stage(
        "gfn1_preopt", source, 1,
        cycles=700,
        timeout=2 * 3600,
    )

    if (
        gfn1["status"] == "CONVERGED"
        and gfn1["chemistry_qc"] == "PASS"
    ):
        final = stage(
            "gfn2_from_gfn1",
            folder / "gfn1_preopt" / "xtbopt.xyz",
            2,
            cycles=2400,
            engine="lbfgs",
            timeout=7 * 3600,
        )

        if accept("gfn2_from_gfn1", final):
            return 0

    # ARM 2: GFN2 1000 K SP -> 300 K restart -> 300 K opt.
    warm = stage(
        "gfn2_sp_1000K", source, 2,
        temp=1000,
        timeout=45 * 60,
    )

    warm_restart = (
        folder / "gfn2_sp_1000K" / "xtbrestart"
    )

    if (
        warm["status"] == "SP_PASS"
        and warm_restart.is_file()
    ):
        cool = stage(
            "gfn2_sp_300K_restart",
            source, 2,
            temp=300,
            restart=warm_restart,
            timeout=45 * 60,
        )

        cool_restart = (
            folder / "gfn2_sp_300K_restart"
            / "xtbrestart"
        )

        if (
            cool["status"] == "SP_PASS"
            and cool_restart.is_file()
        ):
            final = stage(
                "gfn2_from_warmstart",
                source, 2,
                cycles=3000,
                engine="lbfgs",
                restart=cool_restart,
                timeout=9 * 3600,
            )

            if accept("gfn2_from_warmstart", final):
                return 0

    report["status"] = "NOT_FINAL_QM_RESULT"
    save(report_path, report)

    print(
        f"FINAL_RESULT={pid} NOT_FINAL_QM_RESULT",
        flush=True,
    )

    return 3


def preflight():
    failed = []

    for i, pid in enumerate(IDS):
        try:
            _, _, _, _, src, _ = context(pid)

            print(
                f"READY {i}: {pid} source={src}",
                flush=True,
            )
        except Exception as exc:
            failed.append(pid)

            print(
                f"REVIEW {i}: {pid}: "
                f"{type(exc).__name__}: {exc}",
                flush=True,
            )

    print(
        f"READY: {len(IDS) - len(failed)}/{len(IDS)}",
        flush=True,
    )

    return 1 if failed else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(
            "Usage: script.py --check-all | ARRAY_INDEX"
        )

    if sys.argv[1] == "--check-all":
        sys.exit(preflight())

    try:
        idx = int(sys.argv[1])

        if not 0 <= idx < len(IDS):
            raise ValueError("Array index must be 0..4")

        sys.exit(run(idx))

    except Exception as exc:
        print(
            f"FATAL: {type(exc).__name__}: {exc}",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(2)
