#!/usr/bin/env python3

import csv
import gzip
import json
import os
import sys
import time

from contextlib import ExitStack
from pathlib import Path

import xtb_wavefunction as wave
import pilot_xtb_singlepoint_gbw as pilot

qc = wave.qc
dft = wave.dft

BASE = qc.BASE / "qc/electronic_features/full"

PLAN = BASE / "extraction_manifest.csv"

N_SHARDS = 32

TABLE_NAMES = (
    "molecular_features.csv",
    "orbital_features.csv.gz",
    "atomic_features.csv.gz",
    "mayer_bond_orders.csv.gz",
)


def verify_directory(directory):

    qc.need(
        (directory / "_COMPLETE").is_file(),
        f"Incomplete upstream QC: {directory}",
    )

    for line in (directory / "SHA256SUMS").read_text().splitlines():

        digest, name = line.split(maxsplit=1)

        qc.need(
            qc.sha(directory / name) == digest,
            f"Upstream checksum mismatch: {name}",
        )


def prepare(qc_dir, pilot_dir):

    verify_directory(qc_dir)
    verify_directory(pilot_dir)

    global_summary = json.loads(
        (qc_dir / "qc_summary.json").read_text()
    )

    pilot_summary = json.loads(
        (pilot_dir / "summary.json").read_text()
    )

    qc.need(
        global_summary["status"] == "PASS"
        and global_summary["passed"] == qc.EXPECTED
        and global_summary["review"] == 0,
        "Global electronic QC incomplete",
    )

    qc.need(
        pilot_summary["status"] == "PASS"
        and pilot_summary["passed"] == 13,
        "GBW pilot incomplete",
    )

    qc.need(
        pilot_summary["global_qc_sha256"]
        == qc.sha(qc_dir / "qc_summary.json"),
        "GBW pilot/global QC mismatch",
    )

    qc.need(
        pilot_summary["script_sha256"]
        == qc.sha(Path(pilot.__file__)),
        "Pilot script changed",
    )

    qc.need(
        pilot_summary["molden_helper_sha256"]
        == qc.sha(Path(dft.__file__)),
        "Molden helper changed",
    )

    rows = qc.read_csv(qc_dir / "global_qc.csv")

    manifest = qc.read_csv(qc.MANIFEST)

    metadata = {
        r["peptide_id"]: r for r in manifest
    }

    qc.need(
        len(rows) == len(metadata) == qc.EXPECTED
        and {r["peptide_id"] for r in rows} == set(metadata),
        "Population mismatch",
    )

    for row in rows:

        qc.need(row["status"] == "PASS", "Unapproved QC case")

        source = metadata[row["peptide_id"]]

        row["input_xyz"] = source["input_xyz"]

        row["input_sha256"] = source["input_sha256"]

        row["multiplicity"] = source["multiplicity"]

        gbw = (
            qc.ROOT / row["selected_attempt"] / "orca.gbw"
        )

        row["gbw_bytes"] = gbw.stat().st_size

    loads = [0] * N_SHARDS

    assignments = []

    for row in sorted(
        rows,
        key=lambda r: (
            -int(r["gbw_bytes"]),
            r["peptide_id"],
        ),
    ):

        shard = min(
            range(N_SHARDS),
            key=loads.__getitem__,
        )

        loads[shard] += int(row["gbw_bytes"])

        assignments.append(dict(shard=shard, **row))

    BASE.mkdir(parents=True, exist_ok=False)

    qc.write_csv(PLAN, assignments)

    info = {
        "population": len(assignments),
        "shards": N_SHARDS,
        "global_qc_directory": str(qc_dir.relative_to(qc.ROOT)),
        "pilot_directory": str(pilot_dir.relative_to(qc.ROOT)),
        "orca_2mkl_sha256": pilot_summary["orca_2mkl_sha256"],
        "gbw_bytes": sum(loads),
    }

    (BASE / "plan_summary.json").write_text(
        json.dumps(info, indent=2) + "\n"
    )

    files = [
        PLAN,
        BASE / "plan_summary.json",
        Path(__file__),
        Path(wave.__file__),
        Path(pilot.__file__),
        Path(dft.__file__),
        Path(dft.gbw.__file__),
        Path(qc.__file__),
        qc.MANIFEST,
        qc_dir / "global_qc.csv",
        qc_dir / "qc_summary.json",
        pilot_dir / "gbw_readability.csv",
        pilot_dir / "summary.json",
    ]

    (BASE / "SHA256SUMS").write_text(
        "".join(
            f"{qc.sha(p)}  {p.resolve().relative_to(qc.ROOT)}\n"
            for p in files
        )
    )

    print("===== EXTRACTION MANIFEST =====")
    print("Peptides:", len(assignments))
    print("Shards:", N_SHARDS)

    for shard, load in enumerate(loads):

        n = sum(
            r["shard"] == shard
            for r in assignments
        )

        print(
            f"Shard {shard:02d} | "
            f"peptides={n:4d} | "
            f"GBW={load/1e9:8.3f} GB"
        )

    print("PRODUCTION_MANIFEST: PASS")


def extract(row, out, reference=None):

    pid = row["peptide_id"]

    n = int(row["atom_count"])
    charge = int(row["charge"])

    attempt = qc.ROOT / row["selected_attempt"]

    geometry = qc.ROOT / row["input_xyz"]

    qc.need(
        qc.sha(geometry) == row["input_sha256"],
        "Geometry checksum mismatch",
    )

    qc.need(
        qc.sha(attempt / "SHA256SUMS")
        == row["output_checksums_sha256"],
        "Attempt checksum manifest changed",
    )

    hashes = dict(
        (name, digest)
        for digest, name in (
            line.split(maxsplit=1)
            for line in
            (attempt / "SHA256SUMS").read_text().splitlines()
        )
    )

    for name in ("orca.out", "orca.property.txt", "result.json"):

        qc.need(
            qc.sha(attempt / name) == hashes[name],
            f"Changed output: {name}",
        )

    elements = dft.read_xyz(geometry, n)

    text = (attempt / "orca.out").read_text(
        errors="replace"
    )

    prop = (attempt / "orca.property.txt").read_text(
        errors="replace"
    )

    m = qc.section(prop, "SCF_Mulliken_Population_Analysis")
    l = qc.section(prop, "SCF_Loewdin_Population_Analysis")
    b = qc.section(prop, "SCF_Mayer_Population_Analysis")

    mulliken = qc.vector(m, "AtomicCharges", n)
    loewdin = qc.vector(l, "AtomicCharges", n)

    na = qc.vector(b, "NA", n)
    za = qc.vector(b, "ZA", n)
    va = qc.vector(b, "VA", n)
    bva = qc.vector(b, "BVA", n)
    fa = qc.vector(b, "FA", n)

    metrics, energies, occupations, spins = (
        wave.extract_wavefunction(row, out)
    )

    qc.need(
        metrics["gbw_bytes"] == int(row["gbw_bytes"]),
        "GBW size mismatch",
    )

    if reference is not None:

        qc.need(
            metrics["gbw_sha256"] == reference["gbw_sha256"]
            and metrics["orbital_count"] == int(reference["orbital_count"]),
            "GBW pilot reference mismatch",
        )

        for key in (
            "homo_eV", "lumo_eV", "homo_lumo_gap_eV",
            "homo_occupation", "lumo_occupation",
        ):

            qc.need(
                abs(metrics[key] - float(reference[key])) < 1e-8,
                f"Pilot numerical mismatch: {key}",
            )

    nel = metrics["valence_electron_count"]

    homo = nel // 2 - 1
    lumo = homo + 1

    molecular = {
        "peptide_id": pid,
        "atom_count": n,
        "charge": charge,
        "multiplicity": int(row["multiplicity"]),
        "electron_count": nel,
        "basis_count": metrics["basis_count"],
        "orbital_count": metrics["orbital_count"],
        "final_energy_Eh": float(row["final_energy_Eh"]),
        "homo_index": homo,
        "lumo_index": lumo,
        "homo_lumo_gap_eV": metrics["homo_lumo_gap_eV"],
    }

    for offset in range(11):

        molecular[f"homo_minus_{offset}_eV"] = (
            energies[homo-offset] * qc.EH_TO_EV
        )

        molecular[f"lumo_plus_{offset}_eV"] = (
            energies[lumo+offset] * qc.EH_TO_EV
        )

    molecular.update(dft.parse_dipole(text))

    molecular.update(
        dft.charge_statistics(mulliken, "mulliken")
    )

    molecular.update(
        dft.charge_statistics(loewdin, "loewdin")
    )

    molecular.update({
        "electron_count_definition": "VALENCE_ELECTRONS",
        "valence_electron_count": nel,
        "homo_occupation": occupations[homo],
        "lumo_occupation": occupations[lumo],
        "fractional_orbital_count":
            metrics["fractional_orbital_count"],
    })

    orbitals = [
        {
            "peptide_id": pid,
            "orbital_index": i,
            "relative_to_homo": i-homo,
            "energy_Eh": energy,
            "energy_eV": energy * qc.EH_TO_EV,
            "occupation": occupations[i],
            "spin": spins[i],
        }
        for i, energy in enumerate(energies)
    ]

    atomic = [
        {
            "peptide_id": pid,
            "atom_index": i,
            "element": elements[i],
            "mulliken_charge": mulliken[i],
            "loewdin_charge": loewdin[i],
            "mulliken_population": na[i],
            "nuclear_charge": za[i],
            "mayer_total_valence": va[i],
            "mayer_bonded_valence": bva[i],
            "mayer_free_valence": fa[i],
            "atomic_number": qc.ATOMIC_NUMBERS[elements[i]],
        }
        for i in range(n)
    ]

    count = int(qc.property_scalar(b, "NBondOrdersPrint"))

    threshold = qc.property_scalar(b, "bondThresh")

    components = qc.property_array(b, "components", count, 4)

    values = qc.vector(b, "BondOrders", count)

    bonds = []

    for component, value in zip(components, values):

        i, zi, j, zj = map(int, component)

        bonds.append({
            "peptide_id": pid,
            "atom_i": i,
            "atom_j": j,
            "element_i": elements[i],
            "element_j": elements[j],
            "mayer_bond_order": value,
            "print_threshold": threshold,
        })

    qc.need(
        len(bonds) == int(row["bond_count"]),
        "Bond count mismatch",
    )

    qc.need(
        sum(r["mayer_bond_order"] < 0 for r in bonds)
        == int(row["negative_mayer_entries"]),
        "Signed Mayer bond count mismatch",
    )

    return [molecular], orbitals, atomic, bonds, metrics


def run_shard():

    started = time.monotonic()

    for line in (BASE / "SHA256SUMS").read_text().splitlines():

        digest, name = line.split(maxsplit=1)

        qc.need(
            qc.sha(qc.ROOT / name) == digest,
            f"Changed production dependency: {name}",
        )

    info = json.loads(
        (BASE / "plan_summary.json").read_text()
    )

    qc.need(
        qc.sha(wave.ORCA_2MKL) == info["orca_2mkl_sha256"],
        "ORCA utility changed",
    )

    references = {
        r["peptide_id"]: r
        for r in qc.read_csv(
            qc.ROOT / info["pilot_directory"]
            / "gbw_readability.csv"
        )
    }

    shard = int(os.environ["SLURM_ARRAY_TASK_ID"])

    batch = [
        row for row in qc.read_csv(PLAN)
        if int(row["shard"]) == shard
    ]

    qc.need(
        0 <= shard < N_SHARDS and bool(batch),
        "Invalid extraction shard",
    )

    out = (
        BASE / f"shard_{shard:02d}" /
        f"attempt_{os.environ['SLURM_JOB_ID']}"
    )

    out.mkdir(parents=True, exist_ok=False)

    records = []

    writers = {}

    with ExitStack() as stack:

        for row in batch:

            pid = row["peptide_id"]

            rec = {
                "peptide_id": pid,
                "task_id": row["task_id"],
                "selected_attempt": row["selected_attempt"],
                "status": "REVIEW",
                "error": "",
            }

            try:

                m, o, a, b, metrics = extract(
                    row,
                    out,
                    references.get(pid),
                )

            except Exception as exc:

                rec["error"] = f"{type(exc).__name__}: {exc}"

                print("REVIEW", pid, rec["error"], flush=True)

            else:

                for name, data in zip(
                    TABLE_NAMES,
                    (m, o, a, b),
                ):

                    if name not in writers:

                        if name.endswith(".gz"):

                            handle = gzip.open(
                                out / name,
                                "wt",
                                newline="",
                                compresslevel=3,
                            )

                        else:

                            handle = (out / name).open(
                                "w", newline=""
                            )

                        writer = csv.DictWriter(
                            stack.enter_context(handle),
                            fieldnames=list(data[0]),
                        )

                        writer.writeheader()

                        writers[name] = writer

                    writers[name].writerows(data)

                rec.update(metrics)

                rec["atom_count"] = len(a)
                rec["bond_count"] = len(b)
                rec["status"] = "PASS"

                print("PASS", pid, flush=True)

            records.append(rec)

    qc.write_csv(out / "extraction_qc.csv", records)

    passed = sum(r["status"] == "PASS" for r in records)

    summary = {
        "shard": shard,
        "total": len(batch),
        "passed": passed,
        "review": len(batch) - passed,
        "status": "PASS" if passed == len(batch) else "REVIEW",
        "manifest_sha256": qc.sha(PLAN),
        "script_sha256": qc.sha(Path(__file__)),
        "helper_sha256": qc.sha(Path(wave.__file__)),
        "elapsed_seconds": round(time.monotonic() - started, 3),
    }

    (out / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    (out / "SHA256SUMS").write_text(
        "".join(
            f"{qc.sha(p)}  {p.name}\n"
            for p in sorted(out.iterdir())
            if p.is_file()
        )
    )

    print(json.dumps(summary, indent=2), flush=True)

    if passed != len(batch):
        raise SystemExit(1)

    (out / "_COMPLETE").touch()

    print("SHARD_EXTRACTION: PASS", flush=True)


if __name__ == "__main__":

    if len(sys.argv) == 4 and sys.argv[1] == "prepare":

        prepare(
            Path(sys.argv[2]).resolve(),
            Path(sys.argv[3]).resolve(),
        )

    elif sys.argv[1:] == ["extract"]:

        run_shard()

    else:

        raise SystemExit("Invalid command")
