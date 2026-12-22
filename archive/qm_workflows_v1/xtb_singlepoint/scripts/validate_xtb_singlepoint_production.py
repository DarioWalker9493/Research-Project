#!/usr/bin/env python3

import csv
import hashlib
import json
import math
import os
import re
import time

from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor


ROOT = Path(__file__).resolve().parents[4]

BASE = ROOT / "dataset/xtb/singlepoint"

MANIFEST = (
    ROOT / "src/qm/xtb_singlepoint/manifests/"
    "xtb_singlepoint_manifest.csv"
)

DFT_MANIFEST = (
    ROOT / "src/qm/xTB_DFT_production/manifests/"
    "dft_production_manifest.csv"
)

XTB_MANIFEST = ROOT / "dataset/xtb/manifest.csv"

RUNNER = Path(__file__).with_name("run_xtb_singlepoint.py")

EXPECTED = 8982

EH_TO_EV = 27.211386245988

CHARGE_TOL = 1e-4
OCCUPATION_TOL = 0.01

WORKERS = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))

NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?"

ATOMIC_NUMBERS = {
    "H": 1, "C": 6, "N": 7,
    "O": 8, "P": 15, "S": 16,
}

RECOVERY = {
    "DBAASPS_7016": {
        "original_array_task": "22016197_7032",
        "original_attempt": "attempt_22023227",
        "original_state": "TIMEOUT",
    },
    "DBAASPR_9760": {
        "original_array_task": "22016213_7947",
        "original_attempt": "attempt_22024301",
        "original_state": "TIMEOUT",
    },
}


def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def number(value):
    x = float(value.replace("D", "E").replace("d", "e"))
    need(math.isfinite(x), "Non-finite numerical value")
    return x


def read_csv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def match_one(pattern, text, label):
    values = re.findall(pattern, text, re.M)

    need(
        len(values) == 1,
        f"Missing or ambiguous {label}",
    )

    return values[0]


def section(text, name):
    return match_one(
        rf"(?ms)^\${re.escape(name)}[ \t]*\n"
        rf"(.*?)^\$End[ \t]*$",
        text,
        name,
    )


def property_scalar(block, name):
    return number(
        match_one(
            rf"(?m)^[ \t]*&{re.escape(name)}\s+"
            rf"\[[^\n]+\][ \t]+({NUMBER})",
            block,
            name,
        )
    )


def property_array(block, name, n, k=1):

    header = re.search(
        rf"(?m)^[ \t]*&{re.escape(name)}\s+"
        rf"\[.*?&Dim\s*\(\s*(\d+)\s*,"
        rf"\s*(\d+)\s*\).*?\][^\n]*\n",
        block,
    )

    need(header is not None, f"Missing array {name}")

    need(
        tuple(map(int, header.groups())) == (n, k),
        f"Dimension mismatch: {name}",
    )

    rows = []

    for line in block[header.end():].splitlines():

        if line.lstrip().startswith("&"):
            break

        parts = line.split()

        if not parts:
            continue

        if not rows and parts == [str(i) for i in range(k)]:
            continue

        need(
            len(parts) == k + 1
            and parts[0] == str(len(rows)),
            f"Invalid array row: {name}",
        )

        rows.append([number(v) for v in parts[1:]])

    need(len(rows) == n, f"Incomplete array: {name}")

    return rows


def vector(block, name, n):
    return [
        row[0]
        for row in property_array(block, name, n)
    ]


def verify_checksums(attempt):

    manifest = attempt / "SHA256SUMS"

    listed = {}

    for line in manifest.read_text().splitlines():

        digest, name = line.split(maxsplit=1)

        need(
            re.fullmatch(r"[0-9a-f]{64}", digest)
            and Path(name).name == name
            and name not in listed,
            "Invalid checksum entry",
        )

        listed[name] = digest

    actual = {
        p.name for p in attempt.iterdir()
        if p.is_file()
        and p.name not in ("SHA256SUMS", "_XTB_SP_COMPLETE")
    }

    need(
        set(listed) == actual,
        "Checksum inventory mismatch",
    )

    total = 0

    for name, digest in listed.items():

        path = attempt / name

        need(sha(path) == digest, f"Checksum mismatch: {name}")

        total += path.stat().st_size

    return len(listed), total


def parse_orbitals(text):

    block = match_one(
        r"(?s)ORBITAL ENERGIES(.*)",
        text,
        "orbital table",
    )

    records = []

    pattern = re.compile(
        rf"^\s*(\d+)\s+({NUMBER})\s+"
        rf"({NUMBER})\s+({NUMBER})\s*$"
    )

    for line in block.splitlines():

        m = pattern.fullmatch(line)

        if m:

            idx, occ, eh, ev = m.groups()

            need(
                int(idx) == len(records),
                "Non-contiguous orbital indices",
            )

            records.append((
                int(idx),
                number(occ),
                number(eh),
                number(ev),
            ))

        elif records:
            break

    need(bool(records), "Orbital table empty")

    need(
        all(
            abs(eh * EH_TO_EV - ev) < 1e-4
            for _, _, eh, ev in records
        ),
        "Orbital energy conversion mismatch",
    )

    need(
        all(0.0 <= r[1] <= 2.0 for r in records),
        "Invalid orbital occupation range",
    )

    nel = int(
        match_one(
            r"Number of Electrons\s+NEL\s+\.+\s*(\d+)",
            text,
            "electron count",
        )
    )

    need(
        nel > 0 and nel % 2 == 0,
        "Unexpected singlet electron count",
    )

    occupation_sum = math.fsum(
        r[1] for r in records
    )

    need(
        abs(occupation_sum - nel) < 1e-4,
        "Electron occupation mismatch",
    )

    n_occ = nel // 2

    need(
        0 < n_occ < len(records),
        "Frontier orbitals missing",
    )

    occupied = records[:n_occ]
    virtual = records[n_occ:]

    homo = occupied[-1]
    lumo = virtual[0]

    occupied_deficit = math.fsum(
        2.0 - r[1] for r in occupied
    )

    virtual_population = math.fsum(
        r[1] for r in virtual
    )

    need(
        occupied_deficit <= OCCUPATION_TOL
        and virtual_population <= OCCUPATION_TOL,
        "Substantial fractional orbital occupation",
    )

    need(
        lumo[2] >= homo[2],
        "Negative nominal HOMO-LUMO gap",
    )

    fractional_count = sum(
        r[1] not in (0.0, 2.0)
        for r in records
    )

    return {
        "printed_orbitals": len(records),
        "valence_electron_count": nel,
        "occupation_sum": occupation_sum,
        "fractional_orbital_count": fractional_count,
        "occupied_deficit_e": occupied_deficit,
        "virtual_population_e": virtual_population,
        "homo_occupation": homo[1],
        "lumo_occupation": lumo[1],

        "homo_index": homo[0],
        "lumo_index": lumo[0],
        "homo_eV": homo[2] * EH_TO_EV,
        "lumo_eV": lumo[2] * EH_TO_EV,
        "homo_lumo_gap_eV": (lumo[2] - homo[2]) * EH_TO_EV,
    }


def audit(row):

    pid = row["peptide_id"]

    result = {
        "peptide_id": pid,
        "task_id": row["task_id"],
        "tier": row["tier"],
        "atom_count": int(row["atom_count"]),
        "charge": int(row["charge"]),
        "status": "REVIEW",
        "error": "",
    }

    try:

        n = int(row["atom_count"])
        q = int(row["charge"])

        parent = BASE / "outputs" / pid

        attempts = sorted(parent.glob("attempt_*"))

        complete = [
            p for p in attempts
            if (p / "_XTB_SP_COMPLETE").is_file()
        ]

        result["attempt_count"] = len(attempts)

        need(len(complete) == 1, "Ambiguous successful attempt")

        attempt = complete[0]

        result["selected_attempt"] = str(
            attempt.relative_to(ROOT)
        )

        result["previous_attempts"] = "|".join(
            p.name for p in attempts if p != attempt
        )

        # Verify all archived output files.

        files, size = verify_checksums(attempt)

        result["verified_files"] = files
        result["verified_bytes"] = size
        result["output_checksums_sha256"] = sha(
            attempt / "SHA256SUMS"
        )

        run = json.loads(
            (attempt / "result.json").read_text()
        )

        need(
            run["status"] == "XTB_SP_RUN_PASS"
            and run["exit_code"] == 0
            and run["mode"] == "production"
            and not run["error"],
            "Invalid calculation status",
        )

        for key in (
            "peptide_id", "task_id", "tier",
            "atom_count", "charge", "multiplicity",
            "method", "solvent", "calculation",
            "input_sha256",
        ):

            need(
                str(run[key]) == str(row[key]),
                f"Metadata mismatch: {key}",
            )

        need(
            run["job_id"] == attempt.name.removeprefix("attempt_")
            and str(run["slurm_array_task_id"]) == row["task_id"],
            "Attempt/job identity mismatch",
        )

        need(
            run["manifest_sha256"] == row["_manifest_sha256"],
            "Production manifest mismatch",
        )

        need(
            run["runner_sha256"] == row["_runner_sha256"],
            "Production runner provenance mismatch",
        )

        result["job_id"] = run["job_id"]
        result["array_job_id"] = run["slurm_array_job_id"]
        result["elapsed_seconds"] = run["elapsed_seconds"]

        if pid in RECOVERY:

            need(
                RECOVERY[pid]["original_attempt"] in
                result["previous_attempts"].split("|")
                and run["slurm_array_job_id"] == "22025545",
                "Recovery provenance mismatch",
            )

        # Validate released geometry.

        geometry = ROOT / row["input_xyz"]

        need(
            geometry == ROOT / "dataset/xtb/structures" / f"{pid}.xyz",
            "Unexpected geometry path",
        )

        need(
            sha(geometry) == row["input_sha256"],
            "Geometry checksum mismatch",
        )

        xyz = geometry.read_text().splitlines()

        need(
            int(xyz[0]) == n and len(xyz[2:]) == n,
            "Geometry atom count mismatch",
        )

        elements = [
            line.split()[0].upper()
            for line in xyz[2:]
        ]

        atomic_numbers = [ATOMIC_NUMBERS[e] for e in elements]

        # Independently verify the actual ORCA input.

        expected_input = (
            "! Native-GFN2-xTB ALPB(Water) SP\n\n"
            "%pal\n"
            f"  nprocs {run['mpi_ranks']}\n"
            "end\n\n"
            f"%maxcore {run['maxcore_mb']}\n\n"
            f"* xyzfile {q} {row['multiplicity']} input.xyz\n"
        )

        need(
            (attempt / "orca.inp").read_text()
            == expected_input,
            "ORCA input mismatch",
        )

        for name in (
            "orca.out",
            "orca.property.txt",
            "orca.gbw",
            "orca.densities",
        ):

            need(
                (attempt / name).is_file()
                and (attempt / name).stat().st_size > 0,
                f"Missing or empty {name}",
            )

        text = (attempt / "orca.out").read_text(errors="replace")

        prop = (attempt / "orca.property.txt").read_text(
            errors="replace"
        )

        need(
            "ORCA TERMINATED NORMALLY" in text
            and re.search(r"Program Version\s+6\.1\.1\b", text),
            "ORCA termination/version mismatch",
        )

        need(
            not re.search(
                r"SCF NOT CONVERGED|SCF DID NOT CONVERGE",
                text,
                re.I,
            ),
            "SCF convergence warning",
        )

        cycles = int(
            match_one(
                r"SCF CONVERGED AFTER\s+(\d+)\s+CYCLES?",
                text,
                "SCF convergence",
            )
        )

        need(
            cycles == run["scf_cycles"]
            and run["scf_convergence"] == "PASS",
            "SCF convergence metadata mismatch",
        )

        result["scf_cycles"] = cycles

        energy = number(
            match_one(
                rf"FINAL SINGLE POINT ENERGY\s+({NUMBER})",
                text,
                "final energy",
            )
        )

        need(
            abs(energy - run["final_energy_Eh"]) < 1e-8,
            "Final energy mismatch",
        )

        result["final_energy_Eh"] = energy

        # Frontier orbital and occupation QC.

        result.update(parse_orbitals(text))

        # Exact Mulliken and Loewdin property arrays.

        m = section(prop, "SCF_Mulliken_Population_Analysis")
        l = section(prop, "SCF_Loewdin_Population_Analysis")
        b = section(prop, "SCF_Mayer_Population_Analysis")

        for block in (m, l, b):
            need(
                property_scalar(block, "NAtoms") == n,
                "Property atom count mismatch",
            )

        mulliken = vector(m, "AtomicCharges", n)
        loewdin = vector(l, "AtomicCharges", n)

        for name, charges in (
            ("mulliken", mulliken),
            ("loewdin", loewdin),
        ):

            total = math.fsum(charges)

            residual = abs(total - q)

            result[f"{name}_sum"] = total
            result[f"{name}_residual"] = residual

            need(
                residual < CHARGE_TOL,
                f"{name} charge conservation failure",
            )

        # Mayer population consistency.

        atno = vector(b, "ATNO", n)
        na = vector(b, "NA", n)
        za = vector(b, "ZA", n)
        qa = vector(b, "QA", n)
        va = vector(b, "VA", n)
        bva = vector(b, "BVA", n)
        fa = vector(b, "FA", n)

        need(
            atno == atomic_numbers,
            "Mayer atomic number mismatch",
        )

        need(
            all(
                abs(z - a - charge) < 1e-6
                for z, a, charge in zip(za, na, qa)
            ),
            "Mayer population inconsistency",
        )

        need(
            all(
                abs(a - c) < 1e-6
                for a, c in zip(qa, mulliken)
            ),
            "Mayer/Mulliken charge mismatch",
        )

        need(
            abs(math.fsum(za) - q -
                result["valence_electron_count"]) < 1e-6,
            "Valence electron count mismatch",
        )

        need(
            all(
                abs(total - bonded - free) < 1e-6
                for total, bonded, free in zip(va, bva, fa)
            ),
            "Mayer valence inconsistency",
        )

        # Mayer bond orders, preserving signed values.

        nb = int(property_scalar(b, "NBondOrdersPrint"))

        threshold = property_scalar(b, "bondThresh")

        need(
            math.isclose(threshold, 0.1, abs_tol=1e-8),
            "Unexpected Mayer print threshold",
        )

        components = property_array(b, "components", nb, 4)

        orders = vector(b, "BondOrders", nb)

        seen = set()

        for component, value in zip(components, orders):

            need(
                all(x == int(x) for x in component),
                "Non-integer Mayer index",
            )

            i, zi, j, zj = map(int, component)

            need(
                0 <= i < n and 0 <= j < n and i != j,
                "Invalid Mayer bond indices",
            )

            need(
                atomic_numbers[i] == zi
                and atomic_numbers[j] == zj,
                "Mayer bond element mismatch",
            )

            pair = tuple(sorted((i, j)))

            need(pair not in seen, "Duplicate Mayer bond")

            seen.add(pair)

            need(
                abs(value) >= threshold - 1e-8,
                "Mayer bond below absolute threshold",
            )

        result["bond_count"] = nb
        result["negative_mayer_entries"] = sum(
            value < 0 for value in orders
        )

        # Compare precise property bond orders with printed values.

        reference_bonds = {
            tuple(sorted((int(c[0]), int(c[2])))): v
            for c, v in zip(components, orders)
        }

        printed_bonds = {}

        for match in re.finditer(
            rf"B\(\s*(\d+)-([A-Za-z]+)\s*,"
            rf"\s*(\d+)-([A-Za-z]+)\s*\)\s*:\s*({NUMBER})",
            text,
        ):

            i, ei, j, ej, value = match.groups()

            i, j = int(i), int(j)

            pair = tuple(sorted((i, j)))

            need(
                0 <= i < n and 0 <= j < n
                and elements[i] == ei.upper()
                and elements[j] == ej.upper(),
                "Printed Mayer element mismatch",
            )

            need(pair not in printed_bonds, "Duplicate printed bond")

            printed_bonds[pair] = number(value)

        need(
            set(reference_bonds) == set(printed_bonds),
            "Printed/property Mayer pair mismatch",
        )

        need(
            all(
                abs(value - printed_bonds[pair]) < 5.1e-5
                for pair, value in reference_bonds.items()
            ),
            "Printed/property Mayer value mismatch",
        )

        # Dipole vector, magnitude and origin.

        need(
            re.search(
                r"Choice of electric origin\s*"
                r"\.\.\.\s*Center of mass",
                text,
                re.I,
            ),
            "Unexpected electric origin",
        )

        d = section(prop, "SCF_Dipole_Moment")

        dipole = vector(d, "dipoleTotal", 3)

        magnitude = property_scalar(d, "dipoleMagnitude")

        need(
            abs(math.hypot(*dipole) - magnitude) < 1e-6,
            "Dipole vector magnitude mismatch",
        )

        debye = number(
            match_one(
                rf"Magnitude \(Debye\)\s*:\s*({NUMBER})",
                text,
                "dipole magnitude Debye",
            )
        )

        need(
            math.isclose(
                magnitude * 2.541798,
                debye,
                rel_tol=5e-5,
                abs_tol=1e-5,
            ),
            "Dipole unit mismatch",
        )

        result["dipole_magnitude_D"] = debye
        result["dipole_origin"] = "CENTER_OF_MASS"

        result["status"] = "PASS"

    except Exception as exc:

        result["error"] = f"{type(exc).__name__}: {exc}"

    return result


def write_csv(path, rows, extra_fields=()):

    fields = list(dict.fromkeys(
        list(extra_fields)
        + [key for row in rows for key in row]
    ))

    with path.open("w", newline="") as f:

        writer = csv.DictWriter(f, fieldnames=fields)

        writer.writeheader()
        writer.writerows(rows)


def main():

    started = time.monotonic()

    manifest_hash = sha(MANIFEST)
    runner_hash = sha(RUNNER)

    need(
        MANIFEST.with_suffix(".sha256").read_text().split()
        == [manifest_hash, MANIFEST.name],
        "Manifest checksum mismatch",
    )

    rows = read_csv(MANIFEST)

    dft = read_csv(DFT_MANIFEST)
    xtb = read_csv(XTB_MANIFEST)

    xtb_hash = sha(XTB_MANIFEST)
    dft_hash = sha(DFT_MANIFEST)

    ids = {r["peptide_id"] for r in rows}

    need(
        len(rows) == len(ids) == len(dft) == len(xtb) == EXPECTED,
        "Population mismatch",
    )

    need(
        ids == {r["peptide_id"] for r in dft}
        == {r["peptide_id"] for r in xtb},
        "Parent population mismatch",
    )

    need(
        {p.name for p in (BASE / "outputs").iterdir() if p.is_dir()}
        == ids,
        "Production output population mismatch",
    )

    dft_lookup = {r["peptide_id"]: r for r in dft}
    xtb_lookup = {r["peptide_id"]: r for r in xtb}

    for i, row in enumerate(rows):

        pid = row["peptide_id"]

        need(int(row["task_id"]) == i, "Task ordering mismatch")

        need(
            row["xtb_manifest_sha256"] == xtb_hash
            and row["dft_manifest_sha256"] == dft_hash,
            f"Parent manifest mismatch: {pid}",
        )

        need(
            row["input_sha256"] == dft_lookup[pid]["input_sha256"]
            == xtb_lookup[pid]["geometry_sha256"],
            f"Cross-method geometry mismatch: {pid}",
        )

        for key in ("charge", "multiplicity", "atom_count"):
            need(
                row[key] == dft_lookup[pid][key] == xtb_lookup[pid][key],
                f"Parent metadata mismatch: {pid}: {key}",
            )

        row["_manifest_sha256"] = manifest_hash
        row["_runner_sha256"] = runner_hash

    job = os.environ["SLURM_JOB_ID"]

    out = BASE / "qc/full" / f"attempt_{job}"

    out.mkdir(parents=True, exist_ok=False)

    print("===== GLOBAL XTB SINGLE POINT QC =====", flush=True)
    print("Peptides:", len(rows), flush=True)
    print("Workers:", WORKERS, flush=True)
    print("Output:", out, flush=True)

    results = []

    with ProcessPoolExecutor(max_workers=WORKERS) as executor:

        for i, result in enumerate(
            executor.map(audit, rows, chunksize=1),
            1,
        ):

            results.append(result)

            if result["status"] != "PASS":

                print(
                    "REVIEW",
                    result["peptide_id"],
                    result["error"],
                    flush=True,
                )

            if i % 100 == 0 or i == EXPECTED:

                print(
                    f"Processed {i}/{EXPECTED}",
                    flush=True,
                )

    counts = Counter(r["status"] for r in results)

    recovery = [
        {**r, **RECOVERY[r["peptide_id"]]}
        for r in results
        if r["peptide_id"] in RECOVERY
    ]

    passed = counts["PASS"] == EXPECTED

    write_csv(out / "global_qc.csv", results)

    write_csv(
        out / "recovery_cases.csv",
        recovery,
    )

    write_csv(
        out / "review_cases.csv",
        [r for r in results if r["status"] != "PASS"],
        extra_fields=("peptide_id", "status", "error"),
    )

    summary = {
        "status": "PASS" if passed else "REVIEW",
        "population": EXPECTED,
        "passed": counts["PASS"],
        "review": counts["REVIEW"],
        "recovery_cases": len(recovery),
        "recovery_passed": sum(
            r["status"] == "PASS" for r in recovery
        ),
        "verified_files": sum(
            r.get("verified_files", 0) for r in results
        ),
        "verified_bytes": sum(
            r.get("verified_bytes", 0) for r in results
        ),
        "manifest_sha256": manifest_hash,
        "xtb_manifest_sha256": xtb_hash,
        "dft_manifest_sha256": dft_hash,
        "runner_sha256": runner_hash,
        "script_sha256": sha(Path(__file__)),
        "charge_tolerance_e": CHARGE_TOL,
        "occupation_tolerance_e": OCCUPATION_TOL,
        "frontier_definition": "NOMINAL_SINGLET_ELECTRON_COUNT",

        "workers": WORKERS,
        "elapsed_seconds": round(time.monotonic() - started, 3),
    }

    (out / "qc_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    (out / "SHA256SUMS").write_text(
        "".join(
            f"{sha(p)}  {p.name}\n"
            for p in sorted(out.iterdir())
            if p.is_file()
        )
    )

    print(json.dumps(summary, indent=2), flush=True)

    if not passed:
        raise SystemExit(1)

    (out / "_COMPLETE").touch()

    print("XTB_SINGLEPOINT_GLOBAL_QC: PASS", flush=True)


if __name__ == "__main__":
    main()
