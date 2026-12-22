#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import Counter

PROJECT = Path("/data/users/dwalker/Research-Project")

RARE = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "terminal_rare_manifest.csv"
)

INVENTORY = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "terminal_modification_inventory.csv"
)

OUT = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "terminal_n_acyl_manifest.csv"
)

REMAINING = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "terminal_remaining_exotic_manifest.csv"
)

# Total number of carbons in the acyl group:
#
# FOR -> H-C(O)-        = 1 C
# ACT -> CH3-C(O)-      = 2 C
# C3  -> C2H5-C(O)-     = 3 C
# ...
ACYL_CARBONS = {
    "FOR": 1,
    "ACT": 2,
    "C3": 3,
    "C4": 4,
    "C5": 5,
    "C6": 6,
    "C7": 7,
    "C8": 8,
    "C10": 10,
    "C12": 12,
    "C14": 14,
    "C16": 16,
    "C18": 18,
}


def sidechain_charge(sequence):
    sequence = sequence.upper()

    return (
        sequence.count("K")
        + sequence.count("R")
        - sequence.count("D")
        - sequence.count("E")
    )


# ------------------------------------------------------------
# Rare master rows
# ------------------------------------------------------------

with RARE.open(newline="") as f:
    rare_rows = list(csv.DictReader(f))

rare = {
    r["peptide_id"].strip().lower(): r
    for r in rare_rows
}


# ------------------------------------------------------------
# Modification inventory
# ------------------------------------------------------------

with INVENTORY.open(newline="") as f:
    inventory = list(csv.DictReader(f))

inv = {
    r["peptide_id"].strip().lower(): r
    for r in inventory
}


n_acyl = []
remaining = []

for pid, row in rare.items():

    info = inv[pid]

    n_term = info["n_terminus"].strip()
    c_term = info["c_terminus"].strip()

    out = dict(row)

    out["n_terminus"] = n_term
    out["c_terminus"] = c_term

    # Only simple linear N-acyl groups.
    # C terminus must be either standard or AMD.
    if (
        n_term in ACYL_CARBONS
        and c_term in ("", "AMD")
    ):

        sequence = row["sequence"].strip().upper()

        charge = sidechain_charge(sequence)

        # N-acyl terminus is neutral.
        #
        # Standard C terminus = -1
        # C-terminal amide    = 0
        if c_term == "":
            charge -= 1

        out["acyl_code"] = n_term
        out["acyl_carbons"] = str(
            ACYL_CARBONS[n_term]
        )

        out["charge"] = str(charge)
        out["multiplicity"] = "1"
        out["qm_eligible"] = "True"
        out["chemistry_status"] = "supported_n_acyl"
        out["exclusion_reason"] = ""

        n_acyl.append(out)

    else:

        out["acyl_code"] = ""
        out["acyl_carbons"] = ""

        remaining.append(out)


if len(n_acyl) != 157:
    raise RuntimeError(
        f"Expected 157 N-acyl peptides, found {len(n_acyl)}"
    )

if len(remaining) != 57:
    raise RuntimeError(
        f"Expected 57 remaining exotic peptides, "
        f"found {len(remaining)}"
    )


base_fields = list(rare_rows[0].keys())

extra_fields = [
    "n_terminus",
    "c_terminus",
    "acyl_code",
    "acyl_carbons",
]

fields = base_fields + [
    x for x in extra_fields
    if x not in base_fields
]


def write(path, rows, task_col):

    with path.open("w", newline="") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=[task_col] + fields,
        )

        writer.writeheader()

        for i, row in enumerate(rows):

            out = dict(row)
            out[task_col] = i

            writer.writerow(out)


write(
    OUT,
    n_acyl,
    "n_acyl_task_id",
)

write(
    REMAINING,
    remaining,
    "exotic_task_id",
)


print("=" * 72)
print("N-acyl classification")
print("=" * 72)

print(f"N-acyl supported: {len(n_acyl)}")
print(f"Still exotic:     {len(remaining)}")
print()

counts = Counter(
    (
        r["acyl_code"],
        r["c_terminus"] or "<STANDARD>",
    )
    for r in n_acyl
)

for (n, c), count in counts.most_common():
    print(
        f"{count:4d}  N={n:<4}  C={c}"
    )

print()
print("Representative tasks:")

wanted = [
    ("FOR", ""),
    ("ACT", ""),
    ("C18", ""),
    ("C16", "AMD"),
    ("C3", "AMD"),
]

for n_want, c_want in wanted:

    match = next(
        (
            (i, r)
            for i, r in enumerate(n_acyl)
            if r["acyl_code"] == n_want
            and r["c_terminus"] == c_want
        ),
        None,
    )

    if match:

        i, r = match

        print(
            f"  task {i:3d}: "
            f"{r['peptide_id']} "
            f"N={n_want} "
            f"C={c_want or 'STANDARD'} "
            f"seq={r['sequence']}"
        )

print()
print(f"Written: {OUT}")
print(f"Written: {REMAINING}")
