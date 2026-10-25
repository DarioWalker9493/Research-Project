#!/usr/bin/env python3
"""Read-only source audit of the 99 remaining modified MSA-free peptides.

Writes a new immutable audit CSV and summary JSON.
Never changes raw DBAASP, AF3, xTB or existing recovery files.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

REMAINING = ART / "msa_free_remaining_recovery_v1.csv"
RECOVERED = ART / "exact_terminal_overlap_batch_v1_manifest.csv"

RAW = ROOT / "data/raw/dbaasp/peptides"
XTB = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"

SUCCESS = ROOT / (
    "data/qm/msa_free/xtb_recovery/"
    "exact_linear_selected_v1"
)

OUT = ART / "remaining_99_chemistry_error_audit_v1.csv"
SUMMARY = ART / "remaining_99_chemistry_error_audit_v1_summary.json"

EXPECTED = {
    "amd_only": 28,
    "act_amd": 6,
    "n_acyl": 8,
    "exotic": 57,
}


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def sha(path):
    h = hashlib.sha256()

    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)

    return h.hexdigest()


def short(value, limit=36):
    if value is None:
        return "-"

    if isinstance(value, str):
        result = value
    else:
        result = json.dumps(
            value, ensure_ascii=False,
            separators=(",", ":")
        )

    return result if len(result) <= limit else result[:limit] + "..."


def count_entries(value):
    if value is None:
        return 0
    if isinstance(value, (list, tuple, dict)):
        return len(value)
    if isinstance(value, str):
        return int(bool(value.strip()))
    return 1


def classify_failure(folder):
    out = folder / "xtb_opt.out"
    err = folder / "xtb_opt.err"

    chunks = []

    for path in (out, err):
        if path.is_file():
            # Read only the end, where fatal errors are usually reported.
            with path.open("rb") as f:
                f.seek(0, 2)
                size = f.tell()
                f.seek(max(0, size - 65536))
                chunks.append(
                    f.read().decode("utf-8", errors="replace")
                )

    if not chunks:
        return "NO_LOG", ""

    text = "\n".join(chunks)
    lower = text.lower()

    if re.search(
        r"out of memory|cannot allocate memory|std::bad_alloc|oom.kill",
        lower,
    ):
        category = "MEMORY"

    elif re.search(
        r"\|grad\|\s*>\s*500|gradient.{0,40}too large",
        lower,
    ):
        category = "GEOMETRY_GRADIENT"

    elif re.search(
        r"self consistent charge iterator did not converge"
        r"|scf not converged|scf is not converged",
        lower,
    ):
        category = "SCC_FAILURE"

    elif re.search(
        r"geometry optimization did not converge"
        r"|maximum number of optimization cycles"
        r"|optimization failed",
        lower,
    ):
        category = "OPTIMIZATION_FAILURE"

    elif "abnormal termination of xtb" in lower:
        category = "ABNORMAL_TERMINATION"

    elif "normal termination of xtb" in lower:
        category = "TERMINATED_CHECK_NEEDED"

    else:
        category = "OTHER_OR_UNKNOWN"

    error_lines = [
        line.strip()
        for line in text.splitlines()
        if re.search(
            r"\[error\]|fatal error|not converg|"
            r"out of memory|failed|abnormal termination|"
            r"\|grad\|",
            line,
            re.I,
        )
    ]

    return category, " | ".join(error_lines[-5:])[:700]


def main():
    if OUT.exists() or SUMMARY.exists():
        raise FileExistsError(
            "Audit output already exists. Refusing to overwrite."
        )

    remaining = read_csv(REMAINING)
    recovered = read_csv(RECOVERED)

    if len(remaining) != 141 or len(recovered) != 14:
        raise ValueError("Unexpected original recovery inventory")

    recovered_ids = {
        r["peptide_id"] for r in recovered
    }

    if len(recovered_ids) != 14:
        raise ValueError("Duplicate IDs in 14-peptide cohort")

    for pid in recovered_ids:
        folder = SUCCESS / pid

        if not (folder / "SELECTED_XTB_COMPLETE").is_file():
            raise ValueError(f"Missing recovery marker: {pid}")

        report = json.loads(
            (folder / "selection.json").read_text()
        )

        candidate = report["selected_candidate"]

        if not candidate or not (
            folder / candidate / "xtbopt.xyz"
        ).is_file():
            raise ValueError(
                f"Missing validated selected structure: {pid}"
            )

    unmodified = [
        r for r in remaining
        if r["group"] == "unmodified"
    ]

    if len(unmodified) != 42:
        raise ValueError("Unexpected unmodified cohort size")

    if len([
        r for r in unmodified
        if r["peptide_id"] not in recovered_ids
    ]) != 28:
        raise ValueError("Unexpected 28 outstanding unmodified")

    targets = [
        r for r in remaining
        if r["group"] != "unmodified"
    ]

    counts = Counter(r["group"] for r in targets)

    if counts != Counter(EXPECTED):
        raise ValueError(
            f"Unexpected modified group counts: {counts}"
        )

    if (
        len(targets) != 99
        or len({r["peptide_id"] for r in targets}) != 99
        or any(r["peptide_id"] in recovered_ids for r in targets)
    ):
        raise ValueError("Invalid 99-peptide target cohort")

    results = []
    raw_errors = []

    for row in sorted(
        targets,
        key=lambda r: (r["group"], r["peptide_id"])
    ):
        pid = row["peptide_id"]
        group = row["group"]

        raw_path = RAW / f"{pid.upper()}.json"
        xtb_folder = XTB / pid

        raw = {}

        if raw_path.is_file():
            try:
                raw = json.loads(
                    raw_path.read_text(encoding="utf-8")
                )

                if not isinstance(raw, dict):
                    raise TypeError("Raw DBAASP JSON is not an object")

            except Exception as exc:
                raw_errors.append((pid, str(exc)))
                raw = {}
        else:
            raw_errors.append((pid, "Raw JSON missing"))

        nterm = raw.get("nTerminus")
        cterm = raw.get("cTerminus")

        unusual = raw.get("unusualAminoAcids")
        intra = raw.get("intrachainBonds")
        inter = raw.get("interchainBonds")
        coordination = raw.get("coordinationBonds")

        flags = []

        if nterm not in (None, "", [], {}):
            flags.append("N_TERM")

        if cterm not in (None, "", [], {}):
            flags.append("C_TERM")

        if count_entries(unusual):
            flags.append("UNUSUAL_AA")

        if count_entries(intra):
            flags.append("INTRACHAIN_BONDS")

        if count_entries(inter):
            flags.append("INTERCHAIN_BONDS")

        if count_entries(coordination):
            flags.append("COORDINATION")

        if not flags:
            flags.append("NO_FLAGS_IN_INSPECTED_FIELDS")

        error_class, error_detail = classify_failure(
            xtb_folder
        )

        cif_value = row.get("af3_model_cif", "")
        cif = Path(cif_value) if cif_value else None

        if cif is not None and not cif.is_absolute():
            cif = ROOT / cif

        results.append({
            "peptide_id": pid,
            "group": group,
            "sequence": row.get("sequence", ""),
            "length": row.get("length", ""),
            "charge": row.get("charge", ""),
            "multiplicity": row.get("multiplicity", ""),
            "n_terminus_json": json.dumps(
                nterm, ensure_ascii=False
            ),
            "c_terminus_json": json.dumps(
                cterm, ensure_ascii=False
            ),
            "unusual_aa_count": count_entries(unusual),
            "unusual_aa_json": json.dumps(
                unusual, ensure_ascii=False
            ),
            "intrachain_bond_count": count_entries(intra),
            "intrachain_bonds_json": json.dumps(
                intra, ensure_ascii=False
            ),
            "interchain_bond_count": count_entries(inter),
            "interchain_bonds_json": json.dumps(
                inter, ensure_ascii=False
            ),
            "coordination_bond_count":
                count_entries(coordination),
            "coordination_bonds_json": json.dumps(
                coordination, ensure_ascii=False
            ),
            "chemistry_flags": "|".join(flags),
            "raw_json_exists": raw_path.is_file(),
            "raw_json_sha256":
                sha(raw_path) if raw_path.is_file() else "",
            "af3_cif_exists":
                bool(cif is not None and cif.is_file()),
            "original_xtb_input_exists":
                (xtb_folder / "input.xyz").is_file(),
            "original_xtb_complete":
                (xtb_folder / "_XTB_COMPLETE").is_file(),
            "xtbopt_log_exists":
                (xtb_folder / "xtbopt.log").is_file(),
            "xtblast_exists":
                (xtb_folder / "xtblast.xyz").is_file(),
            "original_xtb_error_class": error_class,
            "original_xtb_error_detail": error_detail,
        })

    summary = {
        "original_remaining": 141,
        "confirmed_exact_linear_recovered": 14,
        "unmodified_still_under_recovery": 28,
        "other_modified_targets": 99,
        "groups": dict(counts),
        "failure_classes": dict(Counter(
            r["original_xtb_error_class"]
            for r in results
        )),
        "failure_by_group": {
            group: dict(Counter(
                r["original_xtb_error_class"]
                for r in results
                if r["group"] == group
            ))
            for group in EXPECTED
        },
        "chemistry_flags_by_group": {
            group: dict(Counter(
                flag
                for r in results
                if r["group"] == group
                for flag in r["chemistry_flags"].split("|")
            ))
            for group in EXPECTED
        },
        "raw_json_problems": raw_errors,
        "missing_af3": [
            r["peptide_id"] for r in results
            if not r["af3_cif_exists"]
        ],
        "missing_original_xtb_input": [
            r["peptide_id"] for r in results
            if not r["original_xtb_input_exists"]
        ],
        "unexpected_original_successes": [
            r["peptide_id"] for r in results
            if r["original_xtb_complete"]
        ],
        "source_remaining_sha256": sha(REMAINING),
    }

    # Write only new audit artifacts.
    with OUT.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(results[0]),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(results)

    with SUMMARY.open("x", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
        f.write("\n")

    print("===== MODIFIED PEPTIDE INVENTORY =====")

    for group in ("amd_only", "act_amd", "n_acyl", "exotic"):
        subset = [
            r for r in results
            if r["group"] == group
        ]

        print(f"\n===== {group.upper()}: {len(subset)} =====")

        for r in subset:
            print(
                f"{r['peptide_id']:21s} "
                f"AA={str(r['length']):>3s} "
                f"Q={str(r['charge']):>3s} "
                f"{r['original_xtb_error_class']:23s} "
                f"{r['chemistry_flags']}"
            )

        print("Failure categories:")
        for name, count in sorted(
            summary["failure_by_group"][group].items()
        ):
            print(f"  {name}: {count}")

        print("Chemistry flags:")
        for name, count in sorted(
            summary["chemistry_flags_by_group"][group].items()
        ):
            print(f"  {name}: {count}")

        print("Terminal chemistry examples:")
        for r in subset[:5]:
            print(
                f"  {r['peptide_id']}: "
                f"N={short(json.loads(r['n_terminus_json']))} "
                f"C={short(json.loads(r['c_terminus_json']))}"
            )

    print("\n===== FINAL AUDIT =====")
    print("All modified peptides:", len(results))
    print("Groups:", dict(counts))
    print("Raw JSON problems:", raw_errors)
    print("Missing AF3 files:", len(summary["missing_af3"]))
    print(
        "Missing original xTB inputs:",
        len(summary["missing_original_xtb_input"])
    )
    print(
        "Unexpected original xTB successes:",
        summary["unexpected_original_successes"]
    )
    print("CSV:", OUT)
    print("CSV SHA256:", sha(OUT))
    print("Summary:", SUMMARY)
    print("Summary SHA256:", sha(SUMMARY))
    print("MODIFIED 99 AUDIT PASS")


if __name__ == "__main__":
    main()
