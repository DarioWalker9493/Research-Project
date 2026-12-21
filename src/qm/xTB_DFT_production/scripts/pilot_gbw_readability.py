#!/usr/bin/env python3

"""Pilot validation of ORCA GBW readability using local scratch."""

import csv
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
import time

from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]
DFT = ROOT / "dataset" / "dft"

FULL = DFT / "qc" / "full"
PILOT = DFT / "qc" / "pilot"

OUT = DFT / "qc" / "gbw" / "pilot"

ORCA = Path(os.environ["ORCA_DIR"]) / "orca_2mkl"
SCRATCH = Path(os.environ["SCRATCH"]).resolve()

EXPECTED = 8982


def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    digest = hashlib.sha256()

    with path.open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024**2), b""):
            digest.update(block)

    return digest.hexdigest()


def read_csv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def verify_qc(directory):
    for line in (directory / "SHA256SUMS").read_text().splitlines():
        digest, filename = line.split(maxsplit=1)

        need(
            sha(directory / filename) == digest,
            f"QC checksum mismatch: {filename}",
        )


def inspect_molden(path):

    need(path.is_file(), "Molden output missing")
    need(path.stat().st_size > 0, "Empty Molden output")

    result = subprocess.run(
        [
            "grep", "-a", "-i", "-E",
            r"^[[:space:]]*(\[(Atoms|GTO|MO)\]|Ene[[:space:]]*=|Occup[[:space:]]*=)",
            str(path),
        ],
        capture_output=True,
        text=True,
        errors="replace",
        env={**os.environ, "LC_ALL": "C"},
        check=True,
    )

    lines = [
        line.strip().lower()
        for line in result.stdout.splitlines()
    ]

    for section in ("[atoms]", "[gto]", "[mo]"):
        need(
            any(line.startswith(section) for line in lines),
            f"Missing section: {section}",
        )

    energies = [
        line for line in lines
        if line.startswith("ene")
    ]

    occupations = [
        line for line in lines
        if line.startswith("occup")
    ]

    need(len(energies) > 0, "No orbital energies")
    need(
        len(energies) == len(occupations),
        "Orbital count mismatch",
    )

    return len(energies)


def audit(row):

    started = time.monotonic()

    pid = row["peptide_id"]

    record = {
        "peptide_id": pid,
        "task_id": row["task_id"],
        "tier": row["tier"],
        "atom_count": row["atom_count"],
        "selected_attempt": row["selected_attempt"],
        "gbw_sha256": row["gbw_sha256"],
        "gbw_bytes": int(row["gbw_bytes"]),
        "molden_bytes": 0,
        "orbital_count": 0,
        "elapsed_seconds": 0,
        "status": "GBW_REVIEW",
        "error": "",
    }

    try:

        source = ROOT / row["selected_attempt"] / "orca.gbw"

        need(source.is_file(), "GBW missing")

        need(
            source.stat().st_size == record["gbw_bytes"],
            "GBW size mismatch",
        )

        required = max(
            10 * 1024**3,
            8 * record["gbw_bytes"],
        )

        need(
            shutil.disk_usage(SCRATCH).free >= required,
            "Insufficient scratch space",
        )

        with tempfile.TemporaryDirectory(
            prefix=f"gbw_{pid}_",
            dir=SCRATCH,
        ) as tmp:

            work = Path(tmp)

            local = work / "wave.gbw"

            shutil.copyfile(source, local)

            need(
                sha(local) == row["gbw_sha256"],
                "GBW checksum mismatch",
            )

            process = subprocess.run(
                [str(ORCA), "wave", "-molden"],
                cwd=work,
                capture_output=True,
                text=True,
                errors="replace",
                timeout=3600,
            )

            log = process.stdout + "\n" + process.stderr

            (OUT / f"{pid}.log").write_text(log)

            need(
                process.returncode == 0,
                f"orca_2mkl exit code {process.returncode}",
            )

            molden = work / "wave.molden.input"

            record["orbital_count"] = inspect_molden(molden)

            record["molden_bytes"] = molden.stat().st_size

            record["status"] = "GBW_READABILITY_PASS"

    except Exception as exc:

        record["error"] = f"{type(exc).__name__}: {exc}"

    record["elapsed_seconds"] = round(
        time.monotonic() - started, 3
    )

    return record


def main():

    started = time.monotonic()

    need(
        SCRATCH.is_dir()
        and Path("/scratch") in SCRATCH.parents,
        "Local scratch unavailable",
    )

    need(
        ORCA.is_file() and os.access(ORCA, os.X_OK),
        "orca_2mkl unavailable",
    )

    verify_qc(FULL)
    verify_qc(PILOT)

    rows = read_csv(FULL / "global_qc.csv")
    pilot = read_csv(PILOT / "global_qc.csv")

    need(len(rows) == EXPECTED, "Population mismatch")

    need(
        len({r["peptide_id"] for r in rows}) == EXPECTED,
        "Duplicate peptide IDs",
    )

    need(
        all(r["status"] == "DFT_QC_PASS" for r in rows),
        "Global QC incomplete",
    )

    selected = {r["peptide_id"] for r in pilot}

    selected.add(
        min(rows, key=lambda r: int(r["gbw_bytes"]))["peptide_id"]
    )

    selected.add(
        max(rows, key=lambda r: int(r["gbw_bytes"]))["peptide_id"]
    )

    cases = sorted(
        [r for r in rows if r["peptide_id"] in selected],
        key=lambda r: int(r["gbw_bytes"]),
    )

    need(len(cases) == len(selected), "Pilot selection mismatch")

    OUT.mkdir(parents=True, exist_ok=False)

    print("GLOBAL_QC_CHECKSUMS: PASS", flush=True)
    print("Population:", len(rows), flush=True)
    print("Selected cases:", len(cases), flush=True)
    print("Scratch:", SCRATCH, flush=True)
    print("ORCA utility:", ORCA, flush=True)

    results = []

    for i, row in enumerate(cases, 1):

        print(
            f"\nSTART {i}/{len(cases)}",
            row["peptide_id"],
            row["tier"],
            f"{int(row['gbw_bytes']) / 1e6:.2f} MB",
            flush=True,
        )

        result = audit(row)

        results.append(result)

        print(json.dumps(result, indent=2), flush=True)

        with (OUT / "gbw_readability.csv").open(
            "w", newline=""
        ) as f:

            writer = csv.DictWriter(
                f,
                fieldnames=list(results[0]),
            )

            writer.writeheader()
            writer.writerows(results)

    passed = sum(
        r["status"] == "GBW_READABILITY_PASS"
        for r in results
    )

    summary = {
        "status": "PASS" if passed == len(cases) else "REVIEW",
        "mode": "pilot",
        "production_population": EXPECTED,
        "audited_peptides": len(results),
        "gbw_pass": passed,
        "gbw_review": len(results) - passed,
        "total_gbw_bytes": sum(r["gbw_bytes"] for r in results),
        "total_molden_bytes": sum(r["molden_bytes"] for r in results),
        "global_qc_sha256": sha(FULL / "global_qc.csv"),
        "script_sha256": sha(Path(__file__)),
        "orca_2mkl_sha256": sha(ORCA),
        "electronic_feature_qc": "PENDING",
        "elapsed_seconds": round(time.monotonic() - started, 3),
    }

    (OUT / "gbw_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    files = sorted(p for p in OUT.iterdir() if p.is_file())

    (OUT / "SHA256SUMS").write_text(
        "".join(f"{sha(p)}  {p.name}\n" for p in files)
    )

    print(json.dumps(summary, indent=2), flush=True)

    print("GBW_READABILITY_PILOT:", summary["status"])

    if summary["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
