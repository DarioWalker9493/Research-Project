#!/usr/bin/env python3
"""Read-only chemistry inventory for 150 Full-MSA terminal peptides."""

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]

MANIFEST = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "full_msa_qm_prescreen_v1.csv"
)

RAW = ROOT / "data/raw/dbaasp/peptides"


def name(value):
    if isinstance(value, dict):
        return str(value.get("name") or "").strip().upper()
    return str(value or "").strip().upper()


def main():
    with MANIFEST.open(newline="", encoding="utf-8") as f:
        all_rows = list(csv.DictReader(f))

    assert len(all_rows) == 1482

    rows = [
        row for row in all_rows
        if row["prescreen_status"] == "PREP_TERMINAL_MODIFIED"
    ]

    assert len(rows) == 150
    assert len({r["peptide_id"] for r in rows}) == 150

    patterns = Counter()
    examples = defaultdict(list)
    disulfide_counts = Counter()
    lengths = []
    errors = []

    for row in rows:
        pid = row["peptide_id"].upper()
        sequence = row["sequence"].upper()

        raw = json.loads(
            (RAW / f"{pid}.json").read_text()
        )

        assert raw["sequence"].upper() == sequence

        n = name(raw.get("nTerminus")) or "NONE"
        c = name(raw.get("cTerminus")) or "NONE"

        pattern = (n, c)
        patterns[pattern] += 1

        if len(examples[pattern]) < 4:
            examples[pattern].append(pid)

        bonds = raw.get("intrachainBonds") or []

        dsb = [
            b for b in bonds
            if name(b.get("type")) == "DSB"
        ]

        if len(dsb) != len(bonds):
            errors.append((pid, "NON_DSB_INTRACHAIN_BOND"))

        if len(dsb) != int(row["disulfide_bond_count"]):
            errors.append((pid, "DSB_COUNT_MISMATCH"))

        disulfide_counts[len(dsb)] += 1
        lengths.append(len(sequence))

        cif = Path(row["canonical_ibu_cif"])

        if not cif.is_file() or cif.stat().st_size == 0:
            errors.append((pid, "CIF_MISSING"))

    print("=== FULL-MSA TERMINAL CHEMISTRY INVENTORY ===")
    print("Peptides:", len(rows))
    print("Unique terminal patterns:", len(patterns))
    print("Length range:", min(lengths), "-", max(lengths))

    print("\nTERMINAL MODIFICATION PATTERNS")
    for (n, c), count in patterns.most_common():
        print(f"  N={n:12s} C={c:12s} count={count}")
        print("    Examples:", ", ".join(examples[(n, c)]))

    print("\nDISULFIDE COUNTS")
    for count, n in sorted(disulfide_counts.items()):
        print(f"  {count} S-S bonds: {n} peptides")

    print("\nCLASSIFICATION FOR RECONSTRUCTION")
    categories = Counter()

    for (n, c), count in patterns.items():
        if n == "NONE" and c == "AMD":
            category = "AMD_ONLY"
        elif n == "ACT" and c == "AMD":
            category = "ACT_AMD"
        elif n == "ACT" and c == "NONE":
            category = "ACT_ONLY"
        else:
            category = "OTHER_TERMINAL_CHEMISTRY"

        categories[category] += count

    for category, count in sorted(categories.items()):
        print(f"  {category}: {count}")

    print("\nISSUES:", len(errors))
    for issue in errors[:20]:
        print(" ", issue)

    print("\nNO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")

    if errors:
        raise SystemExit("TERMINAL_INVENTORY_REVIEW")

    print("TERMINAL_INVENTORY_PASS")


if __name__ == "__main__":
    main()
