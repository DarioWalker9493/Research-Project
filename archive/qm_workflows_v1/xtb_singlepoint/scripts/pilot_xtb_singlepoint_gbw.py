#!/usr/bin/env python3

import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

from pathlib import Path

import validate_xtb_singlepoint_production as qc

sys.path.insert(
    0,
    str(
        qc.ROOT /
        "src/qm/xTB_DFT_production/scripts"
    ),
)

import pilot_electronic_features as dft


ORCA_2MKL = Path(os.environ["ORCA_DIR"]) / "orca_2mkl"

SCRATCH = Path(os.environ["SCRATCH"])


def extract_wavefunction(row, out):

    pid = row["peptide_id"]

    attempt = qc.ROOT / row["selected_attempt"]

    source = attempt / "orca.gbw"

    qc.need(
        qc.sha(attempt / "SHA256SUMS")
        == row["output_checksums_sha256"],
        "Attempt checksum manifest mismatch",
    )

    checksums = {}

    for line in (attempt / "SHA256SUMS").read_text().splitlines():

        digest, name = line.split(maxsplit=1)

        checksums[name] = digest

    expected_hash = checksums["orca.gbw"]

    qc.need(
        shutil.disk_usage(SCRATCH).free >= max(
            10 * 1024**3,
            8 * source.stat().st_size,
        ),
        "Insufficient scratch space",
    )

    text = (attempt / "orca.out").read_text(
        errors="replace"
    )

    printed = dft.parse_output_orbitals(text)

    basis = {
        int(x)
        for x in re.findall(
            r"Number of basis functions\s+\.+\s+(\d+)",
            text,
        )
    }

    qc.need(
        len(basis) == 1,
        "Missing or inconsistent basis count",
    )

    basis_count = basis.pop()

    with tempfile.TemporaryDirectory(
        prefix=f"xtb_gbw_{pid}_",
        dir=SCRATCH,
    ) as tmp:

        work = Path(tmp)

        local = work / "wave.gbw"

        shutil.copyfile(source, local)

        qc.need(
            qc.sha(local) == expected_hash,
            "GBW checksum mismatch",
        )

        process = subprocess.run(
            [str(ORCA_2MKL), "wave", "-molden"],
            cwd=work,
            capture_output=True,
            text=True,
            errors="replace",
            timeout=3600,
        )

        (out / f"{pid}.log").write_text(
            process.stdout + "\n" + process.stderr
        )

        qc.need(
            process.returncode == 0,
            "orca_2mkl conversion failed",
        )

        molden = work / "wave.molden.input"

        qc.need(
            molden.is_file()
            and molden.stat().st_size > 0,
            "Missing Molden output",
        )

        molden_bytes = molden.stat().st_size

        energies, occupations, spins = dft.parse_molden(
            molden
        )

    qc.need(
        len(energies) == basis_count,
        "Orbital/basis count mismatch",
    )

    nel = int(row["valence_electron_count"])

    n_occ = nel // 2

    homo = n_occ - 1
    lumo = n_occ

    qc.need(
        homo >= 10 and lumo + 10 < len(energies),
        "Insufficient frontier orbitals",
    )

    qc.need(
        all(0.0 <= occ <= 2.0 for occ in occupations),
        "Invalid orbital occupations",
    )

    qc.need(
        abs(math.fsum(occupations) - nel) < 1e-4,
        "GBW valence electron count mismatch",
    )

    occupied_deficit = math.fsum(
        2.0 - occ for occ in occupations[:n_occ]
    )

    virtual_population = math.fsum(
        occupations[n_occ:]
    )

    qc.need(
        occupied_deficit <= qc.OCCUPATION_TOL
        and virtual_population <= qc.OCCUPATION_TOL,
        "Substantial fractional occupation",
    )

    energy_differences = []
    occupation_differences = []

    for idx, occ, eh, ev in printed:

        qc.need(
            idx < len(energies),
            "Printed orbital index out of range",
        )

        energy_differences.append(
            abs(energies[idx] - eh)
        )

        occupation_differences.append(
            abs(occupations[idx] - occ)
        )

    max_energy_diff = max(energy_differences)

    max_occ_diff = max(occupation_differences)

    qc.need(
        max_energy_diff <= 2e-6,
        f"Orbital energy discrepancy: {max_energy_diff}",
    )

    qc.need(
        max_occ_diff <= 5.1e-5,
        f"Orbital occupation discrepancy: {max_occ_diff}",
    )

    gap = (energies[lumo] - energies[homo]) * qc.EH_TO_EV

    qc.need(gap >= 0, "Negative nominal frontier gap")

    return {
        "gbw_sha256": expected_hash,
        "gbw_bytes": source.stat().st_size,
        "molden_bytes": molden_bytes,
        "basis_count": basis_count,
        "orbital_count": len(energies),
        "printed_orbitals": len(printed),
        "valence_electron_count": nel,
        "max_orbital_difference_Eh": max_energy_diff,
        "max_occupation_difference": max_occ_diff,
        "fractional_orbital_count": sum(
            x not in (0.0, 2.0) for x in occupations
        ),
        "homo_occupation": occupations[homo],
        "lumo_occupation": occupations[lumo],
        "homo_eV": energies[homo] * qc.EH_TO_EV,
        "lumo_eV": energies[lumo] * qc.EH_TO_EV,
        "homo_lumo_gap_eV": gap,
    }


def main():

    started = time.monotonic()

    qc_dir = Path(sys.argv[1]).resolve()

    qc.need(
        (qc_dir / "_COMPLETE").is_file(),
        "Global QC incomplete",
    )

    for line in (qc_dir / "SHA256SUMS").read_text().splitlines():

        digest, name = line.split(maxsplit=1)

        qc.need(
            qc.sha(qc_dir / name) == digest,
            f"Global QC checksum mismatch: {name}",
        )

    summary_path = qc_dir / "qc_summary.json"

    summary = json.loads(summary_path.read_text())

    qc.need(
        summary["status"] == "PASS"
        and summary["passed"] == qc.EXPECTED
        and summary["review"] == 0,
        "Global QC not approved",
    )

    manifest = qc.read_csv(qc.MANIFEST)

    pilot_ids = {
        r["peptide_id"]
        for r in manifest
        if r["pilot_id"] != ""
    }

    qc.need(len(pilot_ids) == 12, "Pilot population mismatch")

    rows = qc.read_csv(qc_dir / "global_qc.csv")

    fractional_ids = {
        r["peptide_id"]
        for r in rows
        if int(r["fractional_orbital_count"]) > 0
    }

    selected_ids = pilot_ids | fractional_ids

    selected = sorted(
        [
            row for row in rows
            if row["peptide_id"] in selected_ids
        ],
        key=lambda r: int(r["atom_count"]),
    )

    qc.need(
        len(selected) == len(selected_ids),
        "Missing pilot peptides",
    )

    out = (
        qc.BASE / "qc/gbw/pilot" /
        f"attempt_{os.environ['SLURM_JOB_ID']}"
    )

    out.mkdir(parents=True, exist_ok=False)

    results = []

    print("===== GFN2-XTB GBW PILOT =====", flush=True)
    print("Pilot population:", len(selected), flush=True)

    for row in selected:

        result = {
            "peptide_id": row["peptide_id"],
            "tier": row["tier"],
            "atom_count": row["atom_count"],
            "selected_attempt": row["selected_attempt"],
            "status": "REVIEW",
            "error": "",
        }

        try:

            result.update(extract_wavefunction(row, out))

            result["status"] = "PASS"

        except Exception as exc:

            result["error"] = f"{type(exc).__name__}: {exc}"

        results.append(result)

        print(json.dumps(result), flush=True)

    passed = sum(r["status"] == "PASS" for r in results)

    qc.write_csv(out / "gbw_readability.csv", results)

    final = {
        "status": "PASS" if passed == len(selected) else "REVIEW",
        "pilot_population": len(selected),
        "passed": passed,
        "review": len(selected) - passed,
        "fractional_cases": sorted(fractional_ids),
        "global_qc_sha256": qc.sha(summary_path),
        "script_sha256": qc.sha(Path(__file__)),
        "molden_helper_sha256": qc.sha(Path(dft.__file__)),
        "orca_2mkl_sha256": qc.sha(ORCA_2MKL),
        "elapsed_seconds": round(time.monotonic() - started, 3),
    }

    (out / "summary.json").write_text(
        json.dumps(final, indent=2) + "\n"
    )

    (out / "SHA256SUMS").write_text(
        "".join(
            f"{qc.sha(p)}  {p.name}\n"
            for p in sorted(out.iterdir())
            if p.is_file()
        )
    )

    print(json.dumps(final, indent=2), flush=True)

    if passed != len(selected):
        raise SystemExit(1)

    (out / "_COMPLETE").touch()

    print("XTB_GBW_PILOT: PASS", flush=True)


if __name__ == "__main__":
    main()
