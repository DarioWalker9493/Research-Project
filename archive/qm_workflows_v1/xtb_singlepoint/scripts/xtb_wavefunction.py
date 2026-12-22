#!/usr/bin/env python3

"""Read all orbitals from validated GFN2-xTB wavefunctions."""

import math
import re
import shutil
import subprocess
import tempfile

from pathlib import Path

from pilot_xtb_singlepoint_gbw import (
    qc,
    dft,
    ORCA_2MKL,
    SCRATCH,
)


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

    metrics = {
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

    return metrics, energies, occupations, spins
