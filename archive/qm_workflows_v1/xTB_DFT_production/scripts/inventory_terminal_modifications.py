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

PEPTIDE_DIR = PROJECT / "data/raw/dbaasp/peptides"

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


with MANIFEST.open(newline="") as f:
    manifest_rows = list(csv.DictReader(f))

if len(manifest_rows) != 4931:
    raise RuntimeError(
        f"Expected 4931 terminal-modified peptides, "
        f"found {len(manifest_rows)}"
    )

print(f"Target peptides: {len(manifest_rows)}")

rows = []

n_counts = Counter()
c_counts = Counter()
combo_counts = Counter()

missing = []

n_only = 0
c_only = 0
both = 0
neither = 0


for i, base in enumerate(manifest_rows, start=1):

    pid_lower = base["peptide_id"].strip().lower()
    pid_upper = pid_lower.upper()

    raw_path = PEPTIDE_DIR / f"{pid_upper}.json"

    if not raw_path.exists():
        missing.append(pid_lower)

        rows.append({
            "pipeline_task_id": base["pipeline_task_id"],
            "original_task_id": base["task_id"],
            "peptide_id": pid_lower,
            "sequence": base["sequence"],
            "length": base["length"],
            "n_terminus": "",
            "c_terminus": "",
            "terminal_status": "raw_record_missing",
            "n_terminus_raw": "",
            "c_terminus_raw": "",
            "raw_json_path": "",
        })

        continue

    with raw_path.open(
        "r",
        encoding="utf-8",
    ) as f:
        peptide = json.load(f)

    n_raw = peptide.get("nTerminus")
    c_raw = peptide.get("cTerminus")

    n_term = get_name(n_raw)
    c_term = get_name(c_raw)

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

    rows.append({
        "pipeline_task_id": base["pipeline_task_id"],
        "original_task_id": base["task_id"],
        "peptide_id": pid_lower,
        "sequence": base["sequence"],
        "length": base["length"],
        "n_terminus": n_term,
        "c_terminus": c_term,
        "terminal_status": status,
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
        "raw_json_path": str(raw_path),
    })

    if i % 500 == 0:
        print(f"Processed: {i}/{len(manifest_rows)}")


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


print()
print("============================================================")
print("Terminal modification inventory")
print("============================================================")
print(f"Total:             {len(rows)}")
print(f"Missing raw:       {len(missing)}")
print(f"N only:            {n_only}")
print(f"C only:            {c_only}")
print(f"Both termini:      {both}")
print(f"Neither annotated: {neither}")

print("\nN-terminal types:")
for name, count in n_counts.most_common():
    print(f"  {name}: {count}")

print("\nC-terminal types:")
for name, count in c_counts.most_common():
    print(f"  {name}: {count}")

print("\nMost common N/C combinations:")
for (n_term, c_term), count in combo_counts.most_common(30):
    print(
        f"  N={n_term!r} | C={c_term!r}: {count}"
    )

if missing:
    print("\nFirst missing IDs:")
    for pid in missing[:20]:
        print(f"  {pid}")

print()
print(f"Written: {OUT}")
