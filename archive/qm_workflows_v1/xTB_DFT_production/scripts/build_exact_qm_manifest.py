#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import Counter

PROJECT = Path("/data/users/dwalker/Research-Project")

MASTER = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests/msa_free_manifest.csv"
)

AF3_MANIFEST = (
    PROJECT
    / "artifacts/alphafold3/msa_free_batch_manifest.csv"
)

ENRICHED = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests/msa_free_manifest_enriched.csv"
)

EXACT = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests/msa_free_exact_manifest.csv"
)

TERMINAL = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests/msa_free_terminal_modified_manifest.csv"
)

CANONICAL = set("ACDEFGHIKLMNPQRSTVWY")


def nominal_charge(sequence):
    """
    Dominant integer formal charge for a standard,
    unmodified peptide around physiological pH.

    Standard N-terminus: +1
    Standard C-terminus: -1
    These cancel.

    Lys/Arg: +1
    Asp/Glu: -1
    Histidine treated as neutral.
    """
    return (
        sequence.count("K")
        + sequence.count("R")
        - sequence.count("D")
        - sequence.count("E")
    )


# ============================================================
# Read master manifest
# ============================================================

with MASTER.open(newline="") as f:
    master_rows = list(csv.DictReader(f))

if len(master_rows) != 8623:
    raise RuntimeError(
        f"Expected 8623 master rows, found {len(master_rows)}"
    )


# ============================================================
# Read AF3 chemistry classification
# ============================================================

with AF3_MANIFEST.open(newline="") as f:
    af3_rows = list(csv.DictReader(f))

if len(af3_rows) != 8623:
    raise RuntimeError(
        f"Expected 8623 AF3 manifest rows, found {len(af3_rows)}"
    )

classification = {}

for row in af3_rows:
    pid = row["dbaasp_id"].strip().lower()

    if pid in classification:
        raise RuntimeError(f"Duplicate AF3 ID: {pid}")

    classification[pid] = row


# ============================================================
# Join + chemistry annotation
# ============================================================

enriched_rows = []
exact_rows = []
terminal_rows = []

for row in master_rows:

    pid = row["peptide_id"].strip().lower()
    sequence = row["sequence"].strip().upper()

    if pid not in classification:
        raise RuntimeError(
            f"{pid}: missing from AF3 chemistry manifest"
        )

    invalid = sorted(set(sequence) - CANONICAL)

    if invalid:
        raise RuntimeError(
            f"{pid}: unexpected residues {invalid}"
        )

    af3 = classification[pid]

    group = af3["af3_group"].strip()
    chemistry_exact = (
        af3["chemistry_exact"].strip().lower() == "true"
    )

    new = dict(row)

    new["af3_group"] = group
    new["chemistry_exact"] = str(chemistry_exact)

    if chemistry_exact:

        charge = nominal_charge(sequence)

        new["chemistry_status"] = "ready_standard"
        new["charge"] = str(charge)
        new["multiplicity"] = "1"
        new["qm_eligible"] = "True"
        new["exclusion_reason"] = ""

        exact_rows.append(new)

    else:

        new["chemistry_status"] = "pending_terminal_reconstruction"
        new["charge"] = ""
        new["multiplicity"] = ""
        new["qm_eligible"] = "False"
        new["exclusion_reason"] = "terminal_chemistry_not_reconstructed"

        terminal_rows.append(new)

    enriched_rows.append(new)


# ============================================================
# Validation
# ============================================================

if len(exact_rows) != 3692:
    raise RuntimeError(
        f"Expected 3692 exact peptides, found {len(exact_rows)}"
    )

if len(terminal_rows) != 4931:
    raise RuntimeError(
        f"Expected 4931 terminal-modified peptides, "
        f"found {len(terminal_rows)}"
    )


# ============================================================
# Output columns
# ============================================================

base_fields = list(master_rows[0].keys())

extra_fields = [
    "af3_group",
    "chemistry_exact",
]

fields = base_fields + [
    x for x in extra_fields
    if x not in base_fields
]


def write_csv(path, rows, add_pipeline_task=False):

    path.parent.mkdir(parents=True, exist_ok=True)

    if add_pipeline_task:

        output_fields = [
            "pipeline_task_id"
        ] + fields

    else:
        output_fields = fields

    with path.open("w", newline="") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=output_fields,
        )

        writer.writeheader()

        for i, row in enumerate(rows):

            out = dict(row)

            if add_pipeline_task:
                out["pipeline_task_id"] = i

            writer.writerow(out)


write_csv(
    ENRICHED,
    enriched_rows,
)

write_csv(
    EXACT,
    exact_rows,
    add_pipeline_task=True,
)

write_csv(
    TERMINAL,
    terminal_rows,
    add_pipeline_task=True,
)


# ============================================================
# Summary
# ============================================================

charges = Counter(
    int(row["charge"])
    for row in exact_rows
)

print("============================================================")
print("MSA-free QM production classification")
print("============================================================")
print(f"Total:                 {len(enriched_rows)}")
print(f"Chemistry exact:       {len(exact_rows)}")
print(f"Terminal reconstruction:{len(terminal_rows)}")
print()
print(f"Exact task IDs:        0-{len(exact_rows)-1}")
print(f"Terminal task IDs:     0-{len(terminal_rows)-1}")
print()
print(f"Exact charge range:    {min(charges)} to {max(charges)}")
print()
print("Most common charges:")

for charge, n in charges.most_common(15):
    print(f"  {charge:+d}: {n}")

print()
print("Written:")
print(f"  {ENRICHED}")
print(f"  {EXACT}")
print(f"  {TERMINAL}")
