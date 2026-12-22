#!/usr/bin/env python3

"""Pilot extraction and numerical QC of ORCA electronic properties."""

import csv
import gzip
import json
import math
import os
import re
import shutil
import statistics
import subprocess
import tempfile
import time

from pathlib import Path

import pilot_gbw_readability as gbw


ROOT = gbw.ROOT
DFT = gbw.DFT
FULL = gbw.FULL
GBW_PILOT = gbw.OUT

OUT = DFT / "qc" / "electronic_features" / "pilot"

ORCA = gbw.ORCA
SCRATCH = gbw.SCRATCH

need = gbw.need
sha = gbw.sha

EH_TO_EV = 27.211386245988

NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?"


def numeric(value):

    value = float(value.replace("D", "E").replace("d", "e"))

    need(math.isfinite(value), "Non-finite numeric value")

    return value


def match_one(pattern, text, label):

    matches = re.findall(pattern, text, re.MULTILINE)

    need(
        len(matches) == 1,
        f"{label}: expected one match, found {len(matches)}",
    )

    return matches[0]


def write_csv(path, rows):

    need(bool(rows), f"No records: {path.name}")

    opener = gzip.open if path.suffix == ".gz" else open

    with opener(path, "wt", newline="", encoding="utf-8") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(rows[0]),
        )

        writer.writeheader()
        writer.writerows(rows)


def read_xyz(path, expected):

    lines = path.read_text().splitlines()

    need(int(lines[0]) == expected, "XYZ atom count mismatch")

    atoms = [
        line.split()[0].upper()
        for line in lines[2:]
        if line.strip()
    ]

    need(len(atoms) == expected, "XYZ length mismatch")

    return atoms


def parse_charges(text, title, elements, charge):

    need(text.count(title) == 1, f"Unexpected section: {title}")

    block = text.split(title, 1)[1]

    pattern = re.compile(
        rf"^\s*(\d+)\s+([A-Za-z]+)\s*:\s*({NUMBER})\s*$"
    )

    values = []

    for line in block.splitlines():

        match = pattern.match(line)

        if match:

            index, element, value = match.groups()

            need(int(index) == len(values), f"{title}: atom index")

            need(
                len(values) < len(elements)
                and element.upper() == elements[len(values)],
                f"{title}: element mismatch",
            )

            values.append(numeric(value))

        elif values:
            break

    need(
        len(values) == len(elements),
        f"{title}: incomplete atom table",
    )

    tolerance = len(values) * 0.0000005 + 0.00001

    need(
        abs(math.fsum(values) - charge) <= tolerance,
        f"{title}: charge sum {math.fsum(values)} != {charge}",
    )

    return values


def parse_mayer(text, elements):

    header = re.search(
        r"ATOM\s+NA\s+ZA\s+QA\s+VA\s+BVA\s+FA",
        text,
    )

    need(header is not None, "Mayer population header missing")

    records = []

    for line in text[header.end():].splitlines():

        parts = line.split()

        if len(parts) == 8 and parts[0].isdigit():

            idx = int(parts[0])

            need(idx == len(records), "Mayer index mismatch")

            need(
                idx < len(elements)
                and parts[1].upper() == elements[idx],
                "Mayer element mismatch",
            )

            records.append(
                [numeric(x) for x in parts[2:]]
            )

        elif records:
            break

    need(
        len(records) == len(elements),
        "Incomplete Mayer population table",
    )

    return records


def parse_bonds(text, elements, pid):

    threshold = numeric(
        match_one(
            rf"Mayer bond orders larger than\s+({NUMBER})",
            text,
            "Mayer threshold",
        )
    )

    pattern = re.compile(
        rf"B\(\s*(\d+)-([A-Za-z]+)\s*,"
        rf"\s*(\d+)-([A-Za-z]+)\s*\)\s*:\s*({NUMBER})"
    )

    records = []
    seen = set()

    for match in pattern.finditer(text):

        i, ei, j, ej, value = match.groups()

        i, j = int(i), int(j)
        value = numeric(value)

        need(
            0 <= i < len(elements)
            and 0 <= j < len(elements)
            and i != j,
            "Invalid Mayer atom indices",
        )

        need(
            elements[i] == ei.upper()
            and elements[j] == ej.upper(),
            "Mayer bond element mismatch",
        )

        pair = tuple(sorted((i, j)))

        need(pair not in seen, "Duplicate Mayer bond")

        seen.add(pair)

        # ORCA prints signed Mayer bond orders.
        # Validate the magnitude against the print threshold
        # while retaining the original signed value.
        need(
            abs(value) >= threshold - 0.000051,
            "Absolute Mayer bond order below print threshold",
        )

        records.append({
            "peptide_id": pid,
            "atom_i": i,
            "atom_j": j,
            "element_i": elements[i],
            "element_j": elements[j],
            "mayer_bond_order": value,
            "print_threshold": threshold,
        })

    need(bool(records), "No Mayer bonds parsed")

    return records


def parse_output_orbitals(text):

    need(
        text.count("ORBITAL ENERGIES") == 1,
        "Unexpected orbital energy section count",
    )

    block = text.split("ORBITAL ENERGIES", 1)[1]

    pattern = re.compile(
        rf"^\s*(\d+)\s+({NUMBER})\s+({NUMBER})\s+({NUMBER})\s*$"
    )

    records = []

    for line in block.splitlines():

        match = pattern.match(line)

        if match:

            idx, occ, eh, ev = match.groups()

            need(
                int(idx) == len(records),
                "Non-contiguous printed orbital indices",
            )

            records.append(
                (int(idx), numeric(occ), numeric(eh), numeric(ev))
            )

        elif records:
            break

    need(bool(records), "Missing printed orbitals")

    return records


def parse_dipole(text):

    match = match_one(
        rf"Total Dipole Moment\s*:\s*"
        rf"({NUMBER})\s+({NUMBER})\s+({NUMBER})",
        text,
        "Dipole components",
    )

    xyz = [numeric(x) for x in match]

    magnitude_au = numeric(
        match_one(
            rf"Magnitude \(a\.u\.\)\s*:\s*({NUMBER})",
            text,
            "Dipole magnitude au",
        )
    )

    magnitude_debye = numeric(
        match_one(
            rf"Magnitude \(Debye\)\s*:\s*({NUMBER})",
            text,
            "Dipole magnitude Debye",
        )
    )

    need(
        abs(math.hypot(*xyz) - magnitude_au) < 1e-6,
        "Dipole vector magnitude mismatch",
    )

    need(
        math.isclose(
            magnitude_debye,
            magnitude_au * 2.541798,
            rel_tol=5e-5,
            abs_tol=1e-5,
        ),
        "Dipole unit inconsistency",
    )

    origins = re.findall(
        r"Choice of electric origin\s+\.+[ \t]+([^\n]+)",
        text,
    )

    need(
        bool(origins)
        and all(x.strip().lower() == "center of mass" for x in origins),
        "Unexpected electric origin",
    )

    return {
        "dipole_x_au": xyz[0],
        "dipole_y_au": xyz[1],
        "dipole_z_au": xyz[2],
        "dipole_magnitude_au": magnitude_au,
        "dipole_magnitude_D": magnitude_debye,
        "dipole_origin": "CENTER_OF_MASS",
    }


def convert_gbw(source, row, work):

    local = work / "wave.gbw"

    need(
        source.stat().st_size == int(row["gbw_bytes"]),
        "GBW size mismatch",
    )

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

    (OUT / f"{row['peptide_id']}.log").write_text(
        process.stdout + "\n" + process.stderr
    )

    need(process.returncode == 0, "orca_2mkl failed")

    molden = work / "wave.molden.input"

    need(
        molden.is_file() and molden.stat().st_size > 0,
        "Missing Molden output",
    )

    return molden


def parse_molden(path):

    result = subprocess.run(
        [
            "grep", "-a", "-i", "-E",
            r"^[[:space:]]*(\[(Atoms|GTO|MO)\]|"
            r"(Ene|Spin|Occup)[[:space:]]*=)",
            str(path),
        ],
        capture_output=True,
        text=True,
        errors="replace",
        env={**os.environ, "LC_ALL": "C"},
        check=True,
    )

    lines = [x.strip() for x in result.stdout.splitlines()]

    for section in ("[atoms]", "[gto]", "[mo]"):

        need(
            any(x.lower().startswith(section) for x in lines),
            f"Missing Molden section {section}",
        )

    energies = []
    occupations = []
    spins = []

    for line in lines:

        if "=" not in line:
            continue

        key, value = line.split("=", 1)

        key = key.strip().lower()
        value = value.strip()

        if key == "ene":
            energies.append(numeric(value))

        elif key == "occup":
            occupations.append(numeric(value))

        elif key == "spin":
            spins.append(value.lower())

    need(
        len(energies) == len(occupations) == len(spins)
        and len(energies) > 0,
        "Inconsistent Molden orbital counts",
    )

    need(
        set(spins) == {"alpha"},
        f"Unexpected spin representation: {set(spins)}",
    )

    return energies, occupations, spins


def charge_statistics(values, prefix):

    return {
        f"{prefix}_min": min(values),
        f"{prefix}_max": max(values),
        f"{prefix}_mean": statistics.fmean(values),
        f"{prefix}_std": statistics.pstdev(values),
        f"{prefix}_abs_mean": statistics.fmean(map(abs, values)),
        f"{prefix}_sum": math.fsum(values),
        f"{prefix}_positive_sum": math.fsum(
            x for x in values if x > 0
        ),
        f"{prefix}_negative_sum": math.fsum(
            x for x in values if x < 0
        ),
    }


def extract(row, pilot_row):

    pid = row["peptide_id"]
    attempt = ROOT / row["selected_attempt"]

    n = int(row["atom_count"])
    charge = int(row["charge"])

    need(int(row["multiplicity"]) == 1, "Unexpected multiplicity")

    text = (attempt / "orca.out").read_text(errors="replace")

    elements = read_xyz(attempt / "input.xyz", n)

    electrons = int(
        match_one(
            r"Number of Electrons\s+NEL\s+\.+\s+(\d+)",
            text,
            "Electron count",
        )
    )

    basis = {
        int(x) for x in re.findall(
            r"Number of basis functions\s+\.+\s+(\d+)",
            text,
        )
    }

    need(len(basis) == 1, "Basis count missing or inconsistent")

    basis_count = basis.pop()

    energy = numeric(
        match_one(
            rf"FINAL SINGLE POINT ENERGY\s+({NUMBER})",
            text,
            "Final energy",
        )
    )

    need(
        abs(energy - float(row["final_energy_Eh"])) < 1e-8,
        "Final energy mismatch",
    )

    mulliken = parse_charges(
        text, "MULLIKEN ATOMIC CHARGES", elements, charge
    )

    loewdin = parse_charges(
        text, "LOEWDIN ATOMIC CHARGES", elements, charge
    )

    mayer = parse_mayer(text, elements)

    bonds = parse_bonds(text, elements, pid)

    dipole = parse_dipole(text)

    printed = parse_output_orbitals(text)

    atoms = []

    for i, element in enumerate(elements):

        na, za, qa, va, bva, fa = mayer[i]

        need(
            abs(qa - mulliken[i]) < 0.00006,
            f"Mayer/Mulliken charge mismatch at atom {i}",
        )

        atoms.append({
            "peptide_id": pid,
            "atom_index": i,
            "element": element,
            "mulliken_charge": mulliken[i],
            "loewdin_charge": loewdin[i],
            "mulliken_population": na,
            "nuclear_charge": za,
            "mayer_total_valence": va,
            "mayer_bonded_valence": bva,
            "mayer_free_valence": fa,
        })

    need(
        abs(sum(x[1] for x in mayer) - charge - electrons) < 1e-4,
        "Nuclear charge/electron mismatch",
    )

    required = max(
        10 * 1024**3,
        8 * int(row["gbw_bytes"]),
    )

    need(
        shutil.disk_usage(SCRATCH).free >= required,
        "Insufficient scratch space",
    )

    with tempfile.TemporaryDirectory(
        prefix=f"features_{pid}_",
        dir=SCRATCH,
    ) as tmp:

        molden = convert_gbw(
            attempt / "orca.gbw",
            row,
            Path(tmp),
        )

        energies, occupations, spins = parse_molden(molden)

    need(
        pilot_row is None or len(energies) == int(pilot_row["orbital_count"]),
        "Orbital count differs from GBW pilot",
    )

    need(
        len(energies) == basis_count,
        "Orbital/basis count mismatch",
    )

    need(electrons % 2 == 0, "Odd electron count")

    occupied_count = electrons // 2

    need(
        all(
            abs(occ - (2.0 if i < occupied_count else 0.0)) < 1e-5
            for i, occ in enumerate(occupations)
        ),
        "Unexpected orbital occupations",
    )

    need(
        abs(math.fsum(occupations) - electrons) < 1e-5,
        "Orbital electron count mismatch",
    )

    homo = occupied_count - 1
    lumo = occupied_count

    need(
        homo >= 10 and lumo + 10 < len(energies),
        "Insufficient frontier orbitals",
    )

    need(
        len(printed) > lumo,
        "Printed HOMO/LUMO unavailable",
    )

    differences = []

    for idx, occ, eh, ev in printed:

        need(idx < len(energies), "Printed orbital out of range")

        need(
            abs(occupations[idx] - occ) < 1e-5,
            f"Occupation mismatch at orbital {idx}",
        )

        differences.append(abs(energies[idx] - eh))

    max_difference = max(differences)

    need(
        max_difference <= 2e-6,
        f"Orbital energy mismatch: {max_difference:.8g} Eh",
    )

    gap = (energies[lumo] - energies[homo]) * EH_TO_EV

    need(gap >= 0, "Negative HOMO-LUMO gap")

    molecular = {
        "peptide_id": pid,
        "atom_count": n,
        "charge": charge,
        "multiplicity": int(row["multiplicity"]),
        "electron_count": electrons,
        "basis_count": basis_count,
        "orbital_count": len(energies),
        "final_energy_Eh": energy,
        "homo_index": homo,
        "lumo_index": lumo,
        "homo_lumo_gap_eV": gap,
    }

    for offset in range(11):

        molecular[f"homo_minus_{offset}_eV"] = (
            energies[homo-offset] * EH_TO_EV
        )

        molecular[f"lumo_plus_{offset}_eV"] = (
            energies[lumo+offset] * EH_TO_EV
        )

    molecular.update(dipole)
    molecular.update(charge_statistics(mulliken, "mulliken"))
    molecular.update(charge_statistics(loewdin, "loewdin"))

    orbitals = [
        {
            "peptide_id": pid,
            "orbital_index": i,
            "relative_to_homo": i - homo,
            "energy_Eh": energy_i,
            "energy_eV": energy_i * EH_TO_EV,
            "occupation": occupations[i],
            "spin": spins[i],
        }
        for i, energy_i in enumerate(energies)
    ]

    metrics = {
        "orbital_count": len(orbitals),
        "printed_orbitals": len(printed),
        "max_orbital_difference_Eh": max_difference,
        "atom_count": len(atoms),
        "bond_count": len(bonds),
    }

    return molecular, orbitals, atoms, bonds, metrics


def main():

    started = time.monotonic()

    need(
        SCRATCH.is_dir() and Path("/scratch") in SCRATCH.parents,
        "Local scratch unavailable",
    )

    need(
        ORCA.is_file() and os.access(ORCA, os.X_OK),
        "ORCA utility unavailable",
    )

    gbw.verify_qc(FULL)
    gbw.verify_qc(GBW_PILOT)

    previous = json.loads(
        (GBW_PILOT / "gbw_summary.json").read_text()
    )

    need(previous["status"] == "PASS", "GBW pilot not approved")

    need(
        previous["global_qc_sha256"] == sha(FULL / "global_qc.csv"),
        "Global QC changed since GBW pilot",
    )

    need(
        previous["orca_2mkl_sha256"] == sha(ORCA),
        "ORCA utility changed since GBW pilot",
    )

    population = gbw.read_csv(FULL / "global_qc.csv")

    cases = gbw.read_csv(
        GBW_PILOT / "gbw_readability.csv"
    )

    lookup = {r["peptide_id"]: r for r in population}

    need(
        len(lookup) == len(population) == 8982,
        "Population mismatch",
    )

    need(
        len(cases) == len({r["peptide_id"] for r in cases}) == 12,
        "Pilot population mismatch",
    )

    OUT.mkdir(parents=True, exist_ok=False)

    molecular = []
    orbitals = []
    atoms = []
    bonds = []
    qc = []

    print("UPSTREAM_QC: PASS", flush=True)
    print("Selected peptides:", len(cases), flush=True)

    for i, case in enumerate(cases, 1):

        pid = case["peptide_id"]
        row = lookup[pid]

        t0 = time.monotonic()

        print(f"\nSTART {i}/{len(cases)} {pid}", flush=True)

        record = {
            "peptide_id": pid,
            "tier": row["tier"],
            "selected_attempt": row["selected_attempt"],
            "gbw_sha256": row["gbw_sha256"],
            "orbital_count": 0,
            "printed_orbitals": 0,
            "max_orbital_difference_Eh": "",
            "atom_count": 0,
            "bond_count": 0,
            "status": "FEATURE_QC_REVIEW",
            "error": "",
            "elapsed_seconds": 0,
        }

        try:

            need(
                row["status"] == "DFT_QC_PASS"
                and case["status"] == "GBW_READABILITY_PASS",
                "Upstream QC failed",
            )

            need(
                case["selected_attempt"] == row["selected_attempt"]
                and case["gbw_sha256"] == row["gbw_sha256"],
                "Pilot provenance mismatch",
            )

            m, o, a, b, metrics = extract(row, case)

            molecular.append(m)
            orbitals.extend(o)
            atoms.extend(a)
            bonds.extend(b)

            record.update(metrics)
            record["status"] = "FEATURE_QC_PASS"

        except Exception as exc:

            record["error"] = f"{type(exc).__name__}: {exc}"

        record["elapsed_seconds"] = round(
            time.monotonic() - t0, 3
        )

        qc.append(record)

        print(json.dumps(record, indent=2), flush=True)

        write_csv(OUT / "extraction_qc.csv", qc)

    if molecular:
        write_csv(OUT / "molecular_features.csv", molecular)
        write_csv(OUT / "orbital_features.csv.gz", orbitals)
        write_csv(OUT / "atomic_features.csv.gz", atoms)
        write_csv(OUT / "mayer_bond_orders.csv.gz", bonds)

    passed = sum(
        r["status"] == "FEATURE_QC_PASS" for r in qc
    )

    summary = {
        "status": "PASS" if passed == len(cases) else "REVIEW",
        "mode": "pilot",
        "production_population": len(population),
        "audited_peptides": len(qc),
        "feature_pass": passed,
        "feature_review": len(qc) - passed,
        "molecular_records": len(molecular),
        "orbital_records": len(orbitals),
        "atomic_records": len(atoms),
        "bond_records": len(bonds),
        "molecular_columns": len(molecular[0]) if molecular else 0,
        "energy_conversion_Eh_to_eV": EH_TO_EV,
        "orbital_tolerance_Eh": 2e-6,
        "global_qc_sha256": sha(FULL / "global_qc.csv"),
        "gbw_pilot_sha256": sha(GBW_PILOT / "gbw_readability.csv"),
        "script_sha256": sha(Path(__file__)),
        "helper_sha256": sha(Path(gbw.__file__)),
        "orca_2mkl_sha256": sha(ORCA),
        "elapsed_seconds": round(time.monotonic() - started, 3),
    }

    (OUT / "extraction_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    files = sorted(p for p in OUT.iterdir() if p.is_file())

    (OUT / "SHA256SUMS").write_text(
        "".join(f"{sha(p)}  {p.name}\n" for p in files)
    )

    print(json.dumps(summary, indent=2), flush=True)

    print("ELECTRONIC_FEATURE_PILOT:", summary["status"])

    if summary["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
