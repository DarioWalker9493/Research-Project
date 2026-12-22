#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import Counter, defaultdict

PROJECT = Path("/data/users/dwalker/Research-Project")

MANIFEST_DIR = (
    PROJECT / "src/qm/xTB_DFT_production/manifests"
)

PREP_ROOT = (
    PROJECT / "data/qm/msa_free/prepared"
)

OUT_MANIFEST = (
    MANIFEST_DIR / "dft_tier_assignments.csv"
)

ARRAY_DIR = (
    MANIFEST_DIR / "dft_array_specs"
)

GROUPS = {
    "exact": {
        "manifest": MANIFEST_DIR / "msa_free_exact_manifest.csv",
        "task_key": "pipeline_task_id",
    },
    "amd": {
        "manifest": MANIFEST_DIR / "terminal_amd_only_manifest.csv",
        "task_key": "terminal_task_id",
    },
    "actamd": {
        "manifest": MANIFEST_DIR / "terminal_act_amd_manifest.csv",
        "task_key": "terminal_task_id",
    },
    "nacyl": {
        "manifest": MANIFEST_DIR / "terminal_n_acyl_manifest.csv",
        "task_key": "n_acyl_task_id",
    },
}


def tier_for_atoms(n):
    if n <= 250:
        return "2h", "02:00:00"
    if n <= 450:
        return "4h", "04:00:00"
    if n <= 650:
        return "8h", "08:00:00"
    return "12h", "12:00:00"


def compress_ids(ids):
    """
    [0,1,2,5,6,9] -> 0-2,5-6,9
    """
    ids = sorted(ids)

    if not ids:
        return ""

    parts = []
    start = prev = ids[0]

    for x in ids[1:]:
        if x == prev + 1:
            prev = x
            continue

        if start == prev:
            parts.append(str(start))
        else:
            parts.append(f"{start}-{prev}")

        start = prev = x

    if start == prev:
        parts.append(str(start))
    else:
        parts.append(f"{start}-{prev}")

    return ",".join(parts)


rows_out = []
task_lists = defaultdict(list)
seen_peptides = set()

for group, cfg in GROUPS.items():

    with cfg["manifest"].open(newline="") as f:
        rows = list(csv.DictReader(f))

    for row in rows:

        peptide_id = row["peptide_id"].strip().lower()
        task_id = int(row[cfg["task_key"]])

        if peptide_id in seen_peptides:
            raise RuntimeError(
                f"Duplicate peptide across groups: {peptide_id}"
            )

        seen_peptides.add(peptide_id)

        prep_dir = PREP_ROOT / peptide_id

        marker = prep_dir / "_PREP_COMPLETE"
        xyz = prep_dir / f"{peptide_id}_pH7.4.xyz"

        if not marker.exists():
            raise RuntimeError(
                f"Missing prep marker: {peptide_id}"
            )

        if not xyz.exists():
            raise RuntimeError(
                f"Missing XYZ: {xyz}"
            )

        with xyz.open() as xf:
            atoms = int(xf.readline().strip())

        tier, walltime = tier_for_atoms(atoms)

        rows_out.append({
            "group": group,
            "task_key": cfg["task_key"],
            "task_id": task_id,
            "peptide_id": peptide_id,
            "atoms": atoms,
            "tier": tier,
            "walltime": walltime,
        })

        task_lists[(group, tier)].append(task_id)


if len(rows_out) != 8566:
    raise RuntimeError(
        f"Expected 8566 peptides, found {len(rows_out)}"
    )

ARRAY_DIR.mkdir(parents=True, exist_ok=True)

with OUT_MANIFEST.open("w", newline="") as f:

    fields = [
        "group",
        "task_key",
        "task_id",
        "peptide_id",
        "atoms",
        "tier",
        "walltime",
    ]

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
    )

    writer.writeheader()
    writer.writerows(rows_out)


for group in GROUPS:
    for tier in ("2h", "4h", "8h", "12h"):

        ids = task_lists[(group, tier)]

        path = ARRAY_DIR / f"{group}_{tier}.txt"

        path.write_text(
            compress_ids(ids) + "\n"
        )


print("=" * 72)
print("DFT tier assignment")
print("=" * 72)
print(f"Total: {len(rows_out)}")
print()

overall = Counter(
    r["tier"]
    for r in rows_out
)

for tier in ("2h", "4h", "8h", "12h"):
    print(
        f"{tier:>3}: "
        f"{overall[tier]:5d}"
    )

print()
print("By chemistry group:")

for group in GROUPS:

    counts = Counter(
        r["tier"]
        for r in rows_out
        if r["group"] == group
    )

    print(
        f"{group:8s}  "
        f"2h={counts['2h']:4d}  "
        f"4h={counts['4h']:4d}  "
        f"8h={counts['8h']:4d}  "
        f"12h={counts['12h']:4d}  "
        f"total={sum(counts.values()):4d}"
    )

print()

atoms = [r["atoms"] for r in rows_out]

print(f"Smallest: {min(atoms)} atoms")
print(f"Largest:  {max(atoms)} atoms")

print()
print(f"Written: {OUT_MANIFEST}")
print(f"Specs:   {ARRAY_DIR}")
