#!/usr/bin/env python3
"""Read-only Full-MSA chemistry and disulfide preflight."""

import csv
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]

MANIFEST = ROOT / (
    "artifacts/alphafold3/"
    "af3_final_qc_manifest.csv"
)

RAW = ROOT / "data/raw/dbaasp/peptides"

CANONICAL = set("ACDEFGHIKLMNPQRSTVWY")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_csv(path):
    require(path.is_file(), f"Missing {path}")
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def name(value):
    if isinstance(value, dict):
        return str(value.get("name") or "").strip()
    return str(value or "").strip()


def modified(value):
    return name(value).upper() not in {
        "", "NONE", "UNMODIFIED"
    }


def main():
    rows = read_csv(MANIFEST)

    require(
        len(rows) == 10354,
        f"Unexpected AF3 manifest size: {len(rows)}"
    )

    full = [
        row for row in rows
        if row["af3_mode"] == "full_msa"
    ]

    require(
        len(full) == 1482,
        f"Expected 1482, found {len(full)}"
    )

    require(
        len({
            row["dbaasp_id"].upper()
            for row in full
        }) == 1482,
        "Duplicate Full-MSA peptide IDs"
    )

    groups = Counter()
    geometry = Counter()
    topology = Counter()
    confidence = Counter()
    terminal_details = Counter()
    problems = []

    for row in sorted(
        full, key=lambda r: r["dbaasp_id"]
    ):
        pid = row["dbaasp_id"].upper()
        sequence = row["sequence"].strip().upper()

        require(
            row["af3_group"] == "disulfide",
            f"{pid}: unexpected AF3 group"
        )

        require(
            bool(sequence)
            and set(sequence) <= CANONICAL,
            f"{pid}: invalid sequence"
        )

        raw_path = RAW / f"{pid}.json"

        if not raw_path.is_file():
            problems.append((pid, "RAW_JSON_MISSING"))
            continue

        data = json.loads(raw_path.read_text())

        if str(data.get("sequence", "")).strip().upper() != sequence:
            problems.append((pid, "SEQUENCE_MISMATCH"))
            continue

        intra = data.get("intrachainBonds") or []

        disulfides = [
            bond for bond in intra
            if name(bond.get("type")).upper() == "DSB"
        ]

        other = [
            bond for bond in intra
            if name(bond.get("type")).upper() != "DSB"
        ]

        extra_chemistry = bool(
            other
            or data.get("interchainBonds")
            or data.get("coordinationBonds")
            or data.get("unusualAminoAcids")
        )

        nmod = modified(data.get("nTerminus"))
        cmod = modified(data.get("cTerminus"))

        if extra_chemistry:
            group = "COMPLEX_CHEMISTRY"
        elif nmod or cmod:
            group = "TERMINAL_MODIFIED"
        else:
            group = "UNMODIFIED_DSB_ONLY"

        groups[group] += 1

        if group == "TERMINAL_MODIFIED":
            if nmod and cmod:
                terminal_details["BOTH"] += 1
            elif nmod:
                terminal_details["N_ONLY"] += 1
            else:
                terminal_details["C_ONLY"] += 1

        pairs = []
        used = set()

        for bond in disulfides:
            try:
                a = int(bond["position1"])
                b = int(bond["position2"])
            except (KeyError, TypeError, ValueError):
                problems.append(
                    (pid, "UNDEFINED_DISULFIDE")
                )
                continue

            if (
                a == b
                or min(a, b) < 1
                or max(a, b) > len(sequence)
                or sequence[a-1] != "C"
                or sequence[b-1] != "C"
            ):
                problems.append(
                    (pid, f"INVALID_DSB_PAIR:{a}-{b}")
                )
                continue

            if a in used or b in used:
                problems.append(
                    (pid, f"SHARED_CYS:{a}-{b}")
                )

            used.update((a, b))
            pairs.append(tuple(sorted((a, b))))

        if len(disulfides) != int(row["disulfide_bond_count"]):
            problems.append(
                (pid, "DSB_COUNT_MISMATCH")
            )

        if len(set(pairs)) != len(pairs):
            problems.append(
                (pid, "DUPLICATE_DSB_PAIR")
            )

        cif = Path(row["af3_model_cif"])

        if not cif.is_file() or cif.stat().st_size == 0:
            problems.append(
                (pid, "AF3_CIF_MISSING")
            )

        geom = row.get(
            "af3_geometry_status", "UNKNOWN"
        )
        topo = row.get(
            "af3_disulfide_topology_status",
            "UNKNOWN"
        )
        conf = row.get(
            "af3_confidence_status", "UNKNOWN"
        )

        geometry[(group, geom)] += 1
        topology[(group, topo)] += 1
        confidence[(group, conf)] += 1

    print("=== FULL-MSA xTB CHEMISTRY PREFLIGHT ===")
    print("AF3 Full-MSA total:", len(full))
    print()

    print("CHEMISTRY GROUPS")
    for group, count in sorted(groups.items()):
        print(f"  {group}: {count}")

    print()
    print("TERMINAL MODIFICATIONS")
    for group, count in sorted(terminal_details.items()):
        print(f"  {group}: {count}")

    print()
    print("GEOMETRY QC BY GROUP")
    for key, count in sorted(geometry.items()):
        print(f"  {key}: {count}")

    print()
    print("DISULFIDE TOPOLOGY QC BY GROUP")
    for key, count in sorted(topology.items()):
        print(f"  {key}: {count}")

    print()
    print("AF3 CONFIDENCE QC BY GROUP")
    for key, count in sorted(confidence.items()):
        print(f"  {key}: {count}")

    print()
    print("PREFLIGHT ISSUES:", len(problems))
    for pid, issue in problems[:30]:
        print(" ", pid, issue)

    print()
    print("EXPECTED:")
    print("  UNMODIFIED_DSB_ONLY: 1225")
    print("  TERMINAL_MODIFIED: 181")
    print("  COMPLEX_CHEMISTRY: 76")

    expected = {
        "UNMODIFIED_DSB_ONLY": 1225,
        "TERMINAL_MODIFIED": 181,
        "COMPLEX_CHEMISTRY": 76,
    }

    if dict(groups) == expected and not problems:
        print("FULL_MSA_INVENTORY_PASS")
    else:
        print("FULL_MSA_INVENTORY_REVIEW")

    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
