#!/usr/bin/env python3

import csv
import json
from pathlib import Path
from collections import Counter

PROJECT = Path("/data/users/dwalker/Research-Project")

MANIFEST = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "msa_free_terminal_modified_manifest.csv"
)

PEPTIDE_DIR = (
    PROJECT
    / "data/raw/dbaasp/peptides"
)

OUT = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "terminal_modification_inventory.csv"
)


def get_name(obj):
    if obj is None:
        return ""

    if isinstance(obj, dict):
        value = obj.get("name")
        return "" if value is None else str(value).strip()

    return str(obj).strip()


# ============================================================
# Target IDs
# ============================================================

with MANIFEST.open(newline="") as f:
    manifest_rows = list(csv.DictReader(f))

targets = {
    row["peptide_id"].strip().lower(): row
    for row in manifest_rows
}

if len(targets) != 4931:
    raise RuntimeError(
        f"Expected 4931 terminal-modified peptides, got {len(targets)}"
    )

print(f"Target peptides: {len(targets)}")


# ============================================================
# Scan raw DBAASP peptide records
# ============================================================

found = {}

for path in PEPTIDE_DIR.glob("*.json"):

    try:
        with path.open(encoding="utf-8") as f:
            peptide = json.load(f)
    except Exception as exc:
        print(f"WARNING: could not read {path}: {exc}")
        continue

    raw_id = peptide.get("dbaaspId")

    if raw_id is None:
        continue

    pid = str(raw_id).strip().lower()

    if pid not in targets:
        continue

    if pid in found:
        raise RuntimeError(
            f"Duplicate raw DBAASP record for {pid}"
        )

    n_raw = peptide.get("nTerminus")
    c_raw = peptide.get("cTerminus")

    found[pid] = {
        "n_terminus": get_name(n_raw),
        "c_terminus": get_name(c_raw),
        "n_terminus_raw": json.dumps(
            n_raw,
            separators=(",", ":"),
            ensure_ascii=False,
        ),
        "c_terminus_raw": json.dumps(
            c_raw,
            separators=(",", ":"),
            ensure_ascii=False,
        ),
        "raw_json_path": str(path),
    }


# ============================================================
# Validation
# ============================================================

missing = sorted(set(targets) - set(found))

print(f"Raw DBAASP records found: {len(found)}")
print(f"Missing raw records:      {len(missing)}")

if missing:
    print("\nFirst missing IDs:")
    for pid in missing[:20]:
        print(" ", pid)


# ============================================================
# Build inventory
# ============================================================

rows = []

n_counts = Counter()
c_counts = Counter()
combo_counts = Counter()

neither = 0
n_only = 0
c_only = 0
both = 0

for pid in sorted(targets):

    base = targets[pid]
    info = found.get(pid)

    if info is None:
        n_term = ""
        c_term = ""
        n_raw = ""
        c_raw = ""
        raw_path = ""
        status = "raw_record_missing"

    else:
        n_term = info["n_terminus"]
        c_term = info["c_terminus"]
        n_raw = info["n_terminus_raw"]
        c_raw = info["c_terminus_raw"]
        raw_path = info["raw_json_path"]

        if n_term and c_term:
            status = "both"
            both += 1
        elif n_term:
            status = "n_only"
            n_only += 1
        elif c_term:
            status = "c_only"
            c_only += 1
        else:
            status = "neither"
            neither += 1

        n_counts[n_term or "<NONE>"] += 1
        c_counts[c_term or "<NONE>"] += 1
        combo_counts[
            (
                n_term or "<NONE>",
                c_term or "<NONE>",
            )
        ] += 1

    rows.append(
        {
            "pipeline_task_id": base["pipeline_task_id"],
            "original_task_id": base["task_id"],
            "peptide_id": pid,
            "sequence": base["sequence"],
            "length": base["length"],
            "n_terminus": n_term,
            "c_terminus": c_term,
            "terminal_status": status,
            "n_terminus_raw": n_raw,
            "c_terminus_raw": c_raw,
            "raw_json_path": raw_path,
        }
    )


# ============================================================
# Write CSV
# ============================================================

fields = [
    "pipeline_task_id",
    "original_task_id",
    "peptide_id",
    "sequence",
    "length",
    "n_terminus",
    "c_terminus",
    "terminal_status",
    "n_terminus_raw",
    "c_terminus_raw",
    "raw_json_path",
]

with OUT.open("w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=fields,
    )
    writer.writeheader()
    writer.writerows(rows)


# ============================================================
# Report
# ============================================================

print()
print("============================================================")
print("Terminal modification inventory")
print("============================================================")
print(f"Total terminal group: {len(rows)}")
print(f"N only:               {n_only}")
print(f"C only:               {c_only}")
print(f"Both termini:          {both}")
print(f"Neither annotated:     {neither}")
print()

print("N-terminal types:")
for name, count in n_counts.most_common():
    print(f"  {name}: {count}")

print()
print("C-terminal types:")
for name, count in c_counts.most_common():
    print(f"  {name}: {count}")

print()
print("Most common N/C combinations:")
for (n_term, c_term), count in combo_counts.most_common(30):
    print(
        f"  N={n_term!r} | C={c_term!r}: {count}"
    )

print()
print(f"Written: {OUT}")
