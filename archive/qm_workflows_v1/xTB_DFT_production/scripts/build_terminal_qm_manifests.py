#!/usr/bin/env python3

import csv
from pathlib import Path

PROJECT = Path("/data/users/dwalker/Research-Project")

TERMINAL_MASTER = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "msa_free_terminal_modified_manifest.csv"
)

INVENTORY = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "terminal_modification_inventory.csv"
)

OUT_DIR = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
)

AMD_OUT = OUT_DIR / "terminal_amd_only_manifest.csv"
ACT_AMD_OUT = OUT_DIR / "terminal_act_amd_manifest.csv"
RARE_OUT = OUT_DIR / "terminal_rare_manifest.csv"


def sidechain_charge(sequence):
    sequence = sequence.upper()

    # Histidine treated as neutral, consistent with current
    # production charge convention.
    return (
        sequence.count("K")
        + sequence.count("R")
        - sequence.count("D")
        - sequence.count("E")
    )


# ------------------------------------------------------------
# Master information
# ------------------------------------------------------------

with TERMINAL_MASTER.open(newline="") as f:
    master_rows = list(csv.DictReader(f))

master = {
    row["peptide_id"].strip().lower(): row
    for row in master_rows
}

if len(master) != 4931:
    raise RuntimeError(
        f"Expected 4931 master peptides, found {len(master)}"
    )


# ------------------------------------------------------------
# Modification inventory
# ------------------------------------------------------------

with INVENTORY.open(newline="") as f:
    inventory_rows = list(csv.DictReader(f))

if len(inventory_rows) != 4931:
    raise RuntimeError(
        f"Expected 4931 inventory rows, found {len(inventory_rows)}"
    )


amd_rows = []
act_amd_rows = []
rare_rows = []


for inv in inventory_rows:

    pid = inv["peptide_id"].strip().lower()

    if pid not in master:
        raise RuntimeError(f"{pid}: missing from terminal master")

    row = dict(master[pid])

    n_term = inv["n_terminus"].strip()
    c_term = inv["c_terminus"].strip()

    seq = row["sequence"].strip().upper()
    base_charge = sidechain_charge(seq)

    row["n_terminus"] = n_term
    row["c_terminus"] = c_term

    # --------------------------------------------------------
    # C-terminal amidation only
    #
    # Standard N-terminus: +1
    # Amidated C-terminus: 0
    # --------------------------------------------------------

    if n_term == "" and c_term == "AMD":

        row["charge"] = str(base_charge + 1)
        row["multiplicity"] = "1"
        row["qm_eligible"] = "True"
        row["chemistry_status"] = "supported_amd"
        row["exclusion_reason"] = ""

        amd_rows.append(row)

    # --------------------------------------------------------
    # N-acetyl + C-amidated
    #
    # N-acetyl terminus: 0
    # C-amidated terminus: 0
    # --------------------------------------------------------

    elif n_term == "ACT" and c_term == "AMD":

        row["charge"] = str(base_charge)
        row["multiplicity"] = "1"
        row["qm_eligible"] = "True"
        row["chemistry_status"] = "supported_act_amd"
        row["exclusion_reason"] = ""

        act_amd_rows.append(row)

    # --------------------------------------------------------
    # Everything else
    # --------------------------------------------------------

    else:

        row["charge"] = ""
        row["multiplicity"] = ""
        row["qm_eligible"] = "False"
        row["chemistry_status"] = "pending_rare_terminal_modification"
        row["exclusion_reason"] = (
            f"unsupported_terminal_pattern:"
            f"N={n_term or 'NONE'};"
            f"C={c_term or 'NONE'}"
        )

        rare_rows.append(row)


fields = list(master_rows[0].keys())

for extra in [
    "n_terminus",
    "c_terminus",
]:
    if extra not in fields:
        fields.append(extra)


def write_manifest(path, rows):

    output_fields = ["terminal_task_id"] + fields

    with path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=output_fields,
        )

        writer.writeheader()

        for i, row in enumerate(rows):
            out = dict(row)
            out["terminal_task_id"] = i
            writer.writerow(out)


write_manifest(AMD_OUT, amd_rows)
write_manifest(ACT_AMD_OUT, act_amd_rows)
write_manifest(RARE_OUT, rare_rows)


print("============================================================")
print("Terminal QM manifests")
print("============================================================")
print(f"AMD only:        {len(amd_rows)}")
print(f"ACT + AMD:       {len(act_amd_rows)}")
print(f"Rare/unsupported:{len(rare_rows)}")
print(f"Total:           {len(amd_rows)+len(act_amd_rows)+len(rare_rows)}")
print()
print(f"AMD task IDs:     0-{len(amd_rows)-1}")
print(f"ACT+AMD task IDs: 0-{len(act_amd_rows)-1}")
print()
print("Written:")
print(f"  {AMD_OUT}")
print(f"  {ACT_AMD_OUT}")
print(f"  {RARE_OUT}")
