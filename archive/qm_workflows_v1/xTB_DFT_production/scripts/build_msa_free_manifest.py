#!/usr/bin/env python3

import csv
from pathlib import Path

PROJECT = Path("/data/users/dwalker/Research-Project")
AF3_ROOT = Path("/data/users/dwalker/alphafold3")

META = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "msa_free_input_metadata.csv"
)

OUTPUT_ROOT = AF3_ROOT / "output/msa_free_batches"

OUT = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "msa_free_manifest.csv"
)


def id_from_suffix(path: Path, suffix: str) -> str:
    name = path.name
    if not name.endswith(suffix):
        raise RuntimeError(f"Unexpected filename: {path}")
    return name[:-len(suffix)].lower()


# ============================================================
# Read metadata exported from UBELIX
# ============================================================

metadata = {}

with META.open(newline="") as handle:
    reader = csv.DictReader(handle)

    for row in reader:
        pid = row["peptide_id"].lower()

        if pid in metadata:
            raise RuntimeError(f"Duplicate metadata ID: {pid}")

        metadata[pid] = row


# ============================================================
# Index IBU AF3 outputs
# ============================================================

cifs = {}

for path in OUTPUT_ROOT.rglob("*_model.cif"):
    pid = id_from_suffix(path, "_model.cif")

    if pid in cifs:
        raise RuntimeError(f"Duplicate CIF ID: {pid}")

    cifs[pid] = path


summaries = {}

for path in OUTPUT_ROOT.rglob("*_summary_confidences.json"):
    pid = id_from_suffix(
        path,
        "_summary_confidences.json",
    )

    if pid in summaries:
        raise RuntimeError(f"Duplicate summary ID: {pid}")

    summaries[pid] = path


# ============================================================
# Inventory QC
# ============================================================

meta_ids = set(metadata)
cif_ids = set(cifs)
summary_ids = set(summaries)

complete_ids = sorted(
    meta_ids & cif_ids & summary_ids
)

print(f"Metadata rows: {len(metadata)}")
print(f"Model CIFs:    {len(cifs)}")
print(f"Summaries:     {len(summaries)}")
print(f"Complete IDs:  {len(complete_ids)}")

missing_cif = sorted(meta_ids - cif_ids)
missing_summary = sorted(meta_ids - summary_ids)
missing_metadata = sorted(cif_ids - meta_ids)

print(f"Missing CIF:       {len(missing_cif)}")
print(f"Missing summary:   {len(missing_summary)}")
print(f"Missing metadata:  {len(missing_metadata)}")

if len(metadata) != 8623:
    raise RuntimeError(
        f"Expected 8623 metadata rows, found {len(metadata)}"
    )

if len(complete_ids) != 8623:
    raise RuntimeError(
        f"Expected 8623 complete MSA-free peptides, "
        f"found {len(complete_ids)}"
    )


# ============================================================
# Stable production manifest
# ============================================================

fields = [
    "task_id",
    "peptide_id",
    "sequence",
    "length",
    "af3_route",
    "af3_model_cif",
    "af3_summary_json",
    "af3_input_modifications",
    "chemistry_status",
    "charge",
    "multiplicity",
    "qm_eligible",
    "exclusion_reason",
]

with OUT.open("w", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=fields,
    )

    writer.writeheader()

    for task_id, pid in enumerate(complete_ids):
        meta = metadata[pid]

        writer.writerow(
            {
                "task_id": task_id,
                "peptide_id": pid,
                "sequence": meta["sequence"],
                "length": meta["length"],
                "af3_route": "msa_free",
                "af3_model_cif": str(cifs[pid]),
                "af3_summary_json": str(summaries[pid]),
                "af3_input_modifications": meta["modifications"],
                "chemistry_status": "pending",
                "charge": "",
                "multiplicity": "",
                "qm_eligible": "",
                "exclusion_reason": "",
            }
        )


print()
print("Production manifest written:")
print(f"  {OUT}")
print(f"Rows: {len(complete_ids)}")
print(f"Task IDs: 0-{len(complete_ids)-1}")
