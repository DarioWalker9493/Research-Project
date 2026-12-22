#!/usr/bin/env python3

"""Independent global QC of the completed DFT population."""

import argparse
import csv
import hashlib
import json
import math
import re
import time

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]

XTB = ROOT / "dataset/xtb"
DFT = ROOT / "dataset/dft"

MANIFESTS = (
    ROOT / "src/qm/xTB_DFT_production/manifests"
)

PRODUCTION = MANIFESTS / "dft_production_manifest.csv"

HOMOLOGY = (
    ROOT / "dataset/split/homology_split"
)

EXPECTED = 8982

EXPECTED_TIERS = {
    "S": 2675,
    "M": 4871,
    "L": 1072,
    "XL": 334,
    "XXL": 30,
}

RECOVERY_FILES = {
    "S_TIMEOUT_V1":
        "dft_s_recovery_v1.csv",
    "ML_RECOVERY_V1":
        "dft_ml_recovery_v1.csv",
    "XL_XXL_RECOVERY_V1":
        "dft_xl_xxl_recovery_v1.csv",
    "XXL_MAXCORE_RECOVERY_V2":
        "dft_xxl_recovery_v2.csv",
    "XL_TIMEOUT_RECOVERY_V2":
        "dft_xl_recovery_v2.csv",
}

RESOURCES = (
    "mpi_ranks",
    "memory_gib",
    "maxcore_mb",
    "walltime",
)

PROTOCOL = {
    "method": "r2SCAN-3c",
    "solvent": "CPCM(Water)",
    "scf": "TightSCF",
    "calculation": "SINGLE_POINT",
}

REQUIRED_FILES = {
    "input.xyz",
    "orca.inp",
    "orca.out",
    "orca.err",
    "orca.gbw",
}


# ============================================================
# Helpers
# ============================================================

def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):

    digest = hashlib.sha256()

    with Path(path).open("rb") as f:
        for block in iter(
            lambda: f.read(4 * 1024 * 1024), b""
        ):
            digest.update(block)

    return digest.hexdigest()


def table(path):

    with Path(path).open(newline="") as f:
        return list(csv.DictReader(f))


def read_json(path):
    return json.loads(Path(path).read_text())


def verified_manifest(path):

    digest = sha(path)

    need(
        path.with_suffix(".sha256").read_text().split()
        == [digest, path.name],
        f"Manifest checksum mismatch: {path}",
    )

    return table(path), digest


def index(rows, key):

    mapping = {r[key]: r for r in rows}

    need(
        len(mapping) == len(rows),
        f"Duplicate entries: {key}",
    )

    return mapping


def write_csv(path, rows):

    fields = sorted({
        key for row in rows for key in row
    })

    with path.open("x", newline="") as f:

        writer = csv.DictWriter(
            f, fieldnames=fields
        )

        writer.writeheader()
        writer.writerows(rows)


def relative(path):
    return str(path.relative_to(ROOT))


# ============================================================
# Population and manifest integrity
# ============================================================

def load_context():

    rows, production_hash = verified_manifest(
        PRODUCTION
    )

    need(
        len(rows) == EXPECTED,
        "Unexpected production population",
    )

    production = index(rows, "peptide_id")
    index(rows, "task_id")

    need(
        {int(r["task_id"]) for r in rows}
        == set(range(EXPECTED)),
        "Unexpected production task indices",
    )

    need(
        dict(Counter(r["tier"] for r in rows))
        == EXPECTED_TIERS,
        "Unexpected production size distribution",
    )

    xtb_hash = sha(XTB / "manifest.csv")

    xtb_checksums = {}

    for line in (
        XTB / "SHA256SUMS"
    ).read_text().splitlines():

        digest, name = line.split(maxsplit=1)
        xtb_checksums[name.lstrip("*")] = digest

    need(
        xtb_checksums.get("manifest.csv") == xtb_hash,
        "xTB manifest checksum mismatch",
    )

    xtb_rows = table(XTB / "manifest.csv")

    xtb = {
        r["peptide_id"].upper(): r
        for r in xtb_rows
    }

    master_path = HOMOLOGY / "master_population.csv"

    release = read_json(
        HOMOLOGY / "release_manifest.json"
    )

    need(
        sha(master_path)
        == release["files"]["master_population.csv"]["sha256"],
        "Homology master population checksum mismatch",
    )

    master = index(
        table(master_path), "peptide_id"
    )

    need(
        len(xtb_rows) == EXPECTED
        and len(xtb) == EXPECTED
        and set(production) == set(xtb) == set(master),
        "Population mismatch between xTB, DFT and homology",
    )

    for pid, row in production.items():

        source = xtb[pid]

        need(
            source["status"] in {
                "QC_PASS", "QC_PASS_INHERITED"
            }
            and source["provenance_status"] == "PASS"
            and source["dft_release"] == "YES"
            and source["final_geometry_selected"].lower()
                == "true",
            f"Invalid parent xTB release: {pid}",
        )

        need(
            row["xtb_manifest_sha256"] == xtb_hash,
            f"Parent manifest mismatch: {pid}",
        )

        need(
            row["input_sha256"]
            == source["geometry_sha256"]
            == master[pid]["geometry_sha256"],
            f"Parent geometry hash mismatch: {pid}",
        )

        for key in (
            "atom_count", "charge", "multiplicity"
        ):

            need(
                int(row[key]) == int(source[key]),
                f"Parent chemical identity mismatch: {pid} {key}",
            )

        need(
            row["input_xyz"]
            == f"dataset/xtb/structures/{pid}.xyz",
            f"Unexpected xTB geometry path: {pid}",
        )

        for key, expected in PROTOCOL.items():

            need(
                row[key] == expected,
                f"Unexpected protocol: {pid} {key}",
            )

    recoveries = {}

    for mode, filename in RECOVERY_FILES.items():

        records, digest = verified_manifest(
            MANIFESTS / filename
        )

        recoveries[mode] = {
            "records": index(records, "task_id"),
            "sha256": digest,
        }

    output = DFT / "outputs"

    actual = {
        p.name for p in output.iterdir()
        if p.is_dir()
    }

    need(
        actual == set(production),
        f"DFT output population mismatch: "
        f"missing={len(set(production) - actual)}, "
        f"extra={len(actual - set(production))}",
    )

    return {
        "rows": rows,
        "production_sha256": production_hash,
        "xtb_sha256": xtb_hash,
        "recoveries": recoveries,
    }


# ============================================================
# Recovery provenance
# ============================================================

def verify_recovery(row, result, context, depth=0):

    need(depth <= 3, "Unexpected recovery chain depth")

    mode = result.get("recovery_mode", "NONE")

    if mode == "NONE":

        for key in RESOURCES:

            need(
                result[key] == row[key],
                f"Original resource mismatch: {key}",
            )

        need(
            result.get("restart_mode", "NONE") == "NONE",
            "Unexpected original restart mode",
        )

        return

    need(
        mode in context["recoveries"],
        f"Unknown recovery mode: {mode}",
    )

    recovery = context["recoveries"][mode]

    record = recovery["records"][row["task_id"]]

    need(
        result["recovery_manifest_sha256"]
        == recovery["sha256"],
        "Recovery manifest checksum mismatch",
    )

    for key in (
        "peptide_id", "task_id", "input_sha256"
    ):

        need(
            record[key] == row[key] == result[key],
            f"Recovery identity mismatch: {key}",
        )

    need(
        record["production_manifest_sha256"]
        == context["production_sha256"],
        "Recovery parent manifest mismatch",
    )

    for key in RESOURCES + ("restart_mode",):

        need(
            record[key] == result[key],
            f"Recovery parameter mismatch: {key}",
        )

    if mode == "S_TIMEOUT_V1":

        evidence_key = "previous_result"
        checksum_key = "previous_result_sha256"

    else:

        evidence_key = "previous_evidence"
        checksum_key = "previous_evidence_sha256"

    evidence = ROOT / record[evidence_key]

    need(
        result[evidence_key] == record[evidence_key]
        and result[checksum_key] == record[checksum_key]
        and sha(evidence) == record[checksum_key],
        "Previous recovery evidence mismatch",
    )

    if record["restart_mode"] == "GBW_MOREAD":

        need(
            result["previous_attempt"]
            == record["previous_attempt"],
            "Previous restart path mismatch",
        )

        restart = (
            ROOT / record["previous_attempt"] / "orca.gbw"
        )

        need(
            result["restart_gbw_sha256"]
            == record["restart_gbw_sha256"]
            == sha(restart),
            "Restart wavefunction checksum mismatch",
        )

    # Recursively verify V2 -> V1 provenance.

    if "previous_recovery_manifest_sha256" in record:

        previous = read_json(evidence)

        need(
            previous["recovery_manifest_sha256"]
            == record["previous_recovery_manifest_sha256"],
            "Recovery chain mismatch",
        )

        verify_recovery(
            row, previous, context, depth + 1
        )


# ============================================================
# Geometry and input protocol
# ============================================================

def verify_xyz(path, expected_atoms):

    lines = path.read_text().splitlines()

    need(
        int(lines[0].strip()) == expected_atoms,
        "XYZ header atom count mismatch",
    )

    atoms = [
        line.split() for line in lines[2:]
        if line.strip()
    ]

    need(
        len(atoms) == expected_atoms,
        "XYZ coordinate count mismatch",
    )

    elements = Counter()

    for atom in atoms:

        need(
            len(atom) == 4,
            "Malformed XYZ coordinate",
        )

        need(
            all(math.isfinite(float(x)) for x in atom[1:]),
            "Nonfinite XYZ coordinate",
        )

        elements[atom[0]] += 1

    return json.dumps(
        dict(sorted(elements.items()))
    )


def verify_input(path, result, row):

    keywords = "! r2SCAN-3c TightSCF CPCM(Water) SP"

    restart = result.get("restart_mode") == "GBW_MOREAD"

    expected = [
        keywords + (" MORead" if restart else "")
    ]

    if restart:
        expected.append('%moinp "restart.gbw"')

    expected.extend([
        f"%pal nprocs {result['mpi_ranks']} end",
        f"%maxcore {result['maxcore_mb']}",
        f"* xyzfile {row['charge']} "
        f"{row['multiplicity']} input.xyz",
    ])

    actual = [
        line.strip()
        for line in path.read_text().splitlines()
        if line.strip()
    ]

    need(
        actual == expected,
        "ORCA input protocol mismatch",
    )


# ============================================================
# Independent calculation-level QC
# ============================================================

def audit_peptide(row, context):

    pid = row["peptide_id"]
    parent = DFT / "outputs" / pid

    attempts = sorted(
        parent.glob("attempt_*"),
        key=lambda p: int(p.name.split("_")[-1]),
    )

    history = []
    candidates = []

    for attempt in attempts:

        evidence = attempt / "result.json"

        result = {}

        try:
            result = read_json(evidence)
        except (OSError, ValueError):
            pass

        complete = (
            attempt / "_DFT_COMPLETE"
        ).is_file()

        review = (
            attempt / "_DFT_REVIEW"
        ).is_file()

        history.append({
            "peptide_id": pid,
            "task_id": row["task_id"],
            "tier": row["tier"],
            "attempt": relative(attempt),
            "status": result.get(
                "status", "RESULT_UNAVAILABLE"
            ),
            "error": result.get("error", ""),
            "recovery_mode": result.get(
                "recovery_mode", "NONE"
            ),
            "restart_mode": result.get(
                "restart_mode", ""
            ),
            "elapsed_seconds": result.get(
                "elapsed_seconds", ""
            ),
            "complete_marker": complete,
            "review_marker": review,
            "gbw_available": (
                attempt / "orca.gbw"
            ).is_file(),
        })

        if complete or result.get("status") == "DFT_SP_PASS":

            candidates.append((
                attempt, result, complete, review
            ))

    qc = {
        "peptide_id": pid,
        "task_id": row["task_id"],
        "tier": row["tier"],
        "atom_count": row["atom_count"],
        "charge": row["charge"],
        "multiplicity": row["multiplicity"],
        "attempt_count": len(attempts),
        "status": "DFT_QC_REVIEW",
        "error": "",
    }

    try:

        need(
            len(candidates) == 1,
            f"Expected one successful attempt: "
            f"found {len(candidates)}",
        )

        attempt, result, complete, review = candidates[0]

        qc["selected_attempt"] = relative(attempt)

        need(
            complete and not review
            and result["status"] == "DFT_SP_PASS"
            and result["exit_code"] == 0,
            "Inconsistent successful result status",
        )

        need(
            result["job_id"]
            == attempt.name.removeprefix("attempt_"),
            "Job provenance mismatch",
        )

        need(
            result["manifest_sha256"]
            == context["production_sha256"],
            "Production manifest provenance mismatch",
        )

        need(
            re.fullmatch(
                r"[0-9a-f]{64}",
                result["runner_sha256"],
            ) is not None,
            "Missing runner provenance",
        )

        for key in (
            "task_id", "peptide_id", "atom_count",
            "charge", "multiplicity", "tier",
            "input_xyz", "input_sha256",
            "xtb_manifest_sha256", "xtb_source",
            *PROTOCOL.keys(),
        ):

            need(
                result[key] == row[key],
                f"Result metadata mismatch: {key}",
            )

        verify_recovery(row, result, context)

        qc["recovery_mode"] = result.get(
            "recovery_mode", "NONE"
        )

        # Verify every preserved output file.

        hashes = result["output_sha256"]

        need(
            REQUIRED_FILES.issubset(hashes),
            "Required output checksum missing",
        )

        total_bytes = 0

        for name, expected in hashes.items():

            need(
                Path(name).name == name,
                "Invalid output filename",
            )

            path = attempt / name

            need(
                path.is_file(),
                f"Missing output: {name}",
            )

            if name != "orca.err":

                need(
                    path.stat().st_size > 0,
                    f"Empty output: {name}",
                )

            need(
                sha(path) == expected,
                f"Output checksum mismatch: {name}",
            )

            total_bytes += path.stat().st_size

        qc["verified_output_bytes"] = total_bytes

        # Geometry and chemical identity.

        need(
            sha(ROOT / row["input_xyz"])
            == hashes["input.xyz"]
            == row["input_sha256"],
            "Released xTB geometry mismatch",
        )

        qc["element_composition"] = verify_xyz(
            attempt / "input.xyz",
            int(row["atom_count"]),
        )

        verify_input(
            attempt / "orca.inp", result, row
        )

        # Independent ORCA output assessment.

        text = (attempt / "orca.out").read_text(
            errors="replace"
        )

        need(
            result["orca_version"] == "6.1.1"
            and re.search(
                r"Program Version\s+6\.1\.1\b",
                text, re.I,
            ) is not None,
            "ORCA version mismatch",
        )

        convergence = re.findall(
            r"SCF\s+CONVERGED\s+AFTER\s+(\d+)",
            text, re.I,
        )

        need(
            bool(convergence),
            "SCF convergence missing",
        )

        need(
            not re.search(
                r"SCF\s+NOT\s+CONVERGED"
                r"|Wavefunction not fully converged",
                text, re.I,
            ),
            "Conflicting convergence evidence",
        )

        need(
            "ORCA TERMINATED NORMALLY" in text,
            "Abnormal termination",
        )

        energies = re.findall(
            r"FINAL SINGLE POINT ENERGY\s+"
            r"(-?\d+(?:\.\d+)?(?:[Ee][+-]?\d+)?)",
            text,
        )

        need(
            bool(energies),
            "Final electronic energy missing",
        )

        energy = float(energies[-1])

        need(
            math.isfinite(energy)
            and energy == float(result["final_energy_Eh"]),
            "Final energy mismatch",
        )

        qc.update({
            "final_energy_Eh": energy,
            "scf_iterations": int(convergence[-1]),
            "orca_version": result["orca_version"],
            "elapsed_seconds": result["elapsed_seconds"],
            "geometry_sha256": row["input_sha256"],
            "gbw_sha256": hashes["orca.gbw"],
            "gbw_bytes": (
                attempt / "orca.gbw"
            ).stat().st_size,
            "result_sha256": sha(attempt / "result.json"),
            "runner_sha256": result["runner_sha256"],
            "geometry_integrity": "PASS",
            "protocol_integrity": "PASS",
            "scf_convergence": "PASS",
            "output_integrity": "PASS",
            "recovery_provenance": "PASS",
            "status": "DFT_QC_PASS",
        })

    except Exception as exc:

        qc["error"] = f"{type(exc).__name__}: {exc}"

    return qc, history


# ============================================================
# Pilot selection
# ============================================================

def select_pilot(context):

    rows = context["rows"]
    tasks = {r["task_id"]: r for r in rows}

    selected = set()

    # One original case per size tier.

    recovered = {
        task
        for recovery in context["recoveries"].values()
        for task in recovery["records"]
    }

    for tier in EXPECTED_TIERS:

        row = next(
            r for r in rows
            if r["tier"] == tier
            and r["task_id"] not in recovered
        )

        selected.add(row["task_id"])

    # Representative case for every recovery manifest.

    for mode, recovery in context["recoveries"].items():

        selected.add(
            next(iter(recovery["records"]))
        )

    # Additional difficult and special cases.
    # 6817: ML fresh restart after GBW copy mismatch.
    # 8743: final XL timeout recovery.
    # 8952: XXL MaxCore recovery.

    selected.update({"6817", "8743", "8952"})

    return [
        tasks[task]
        for task in sorted(selected, key=int)
    ]


# ============================================================
# Main
# ============================================================

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--mode",
        choices=("pilot", "full"),
        default="pilot",
    )

    parser.add_argument(
        "--workers",
        type=int,
        default=2,
    )

    args = parser.parse_args()

    need(
        args.workers >= 1,
        "Invalid worker count",
    )

    started = time.time()

    context = load_context()

    selected = (
        select_pilot(context)
        if args.mode == "pilot"
        else context["rows"]
    )

    out = DFT / "qc" / args.mode

    need(
        not out.exists(),
        f"QC output already exists: {out}",
    )

    out.mkdir(parents=True, exist_ok=False)

    print("POPULATION_INTEGRITY: PASS", flush=True)
    print("Mode:", args.mode, flush=True)
    print("Selected peptides:", len(selected), flush=True)

    qc_rows = []
    history_rows = []

    with ThreadPoolExecutor(
        max_workers=args.workers
    ) as pool:

        iterator = pool.map(
            lambda row: audit_peptide(row, context),
            selected,
        )

        for i, (qc, history) in enumerate(iterator, 1):

            qc_rows.append(qc)
            history_rows.extend(history)

            if (
                args.mode == "pilot"
                or qc["status"] != "DFT_QC_PASS"
                or i % 100 == 0
            ):

                print(
                    f"{i}/{len(selected)}",
                    qc["peptide_id"],
                    qc["status"],
                    qc["error"],
                    flush=True,
                )

    counts = Counter(
        r["status"] for r in qc_rows
    )

    need(
        len(qc_rows) == len(selected),
        "QC population accounting mismatch",
    )

    passed = (
        counts["DFT_QC_PASS"] == len(selected)
    )

    write_csv(
        out / "global_qc.csv", qc_rows
    )

    write_csv(
        out / "recovery_history.csv", history_rows
    )

    reviews = [
        r for r in qc_rows
        if r["status"] != "DFT_QC_PASS"
    ]

    if reviews:
        write_csv(out / "review_cases.csv", reviews)

    summary = {
        "status": "PASS" if passed else "REVIEW",
        "mode": args.mode,
        "production_population": EXPECTED,
        "audited_peptides": len(qc_rows),
        "qc_pass": counts["DFT_QC_PASS"],
        "qc_review": counts["DFT_QC_REVIEW"],
        "total_attempts": len(history_rows),
        "verified_output_bytes": sum(
            r.get("verified_output_bytes", 0)
            for r in qc_rows
        ),
        "production_manifest_sha256":
            context["production_sha256"],
        "xtb_manifest_sha256":
            context["xtb_sha256"],
        "qc_script_sha256": sha(Path(__file__)),
        "gbw_binary_readability_test": "PENDING",
        "electronic_feature_qc": "PENDING",
        "elapsed_seconds": round(
            time.time() - started, 3
        ),
    }

    (out / "qc_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    files = sorted(
        p for p in out.iterdir()
        if p.is_file()
    )

    (out / "SHA256SUMS").write_text(
        "".join(
            f"{sha(p)}  {p.name}\n"
            for p in files
        )
    )

    print(json.dumps(summary, indent=2))

    print(
        "GLOBAL_DFT_QC:",
        "PASS" if passed else "REVIEW",
    )

    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
