
#!/usr/bin/env python3
"""Compare completed AF3 Full-MSA peptides on UBELIX and IBU."""

import csv
from pathlib import Path

BASE = Path("artifacts/alphafold3")
EXPECTED = 1482

inventory = BASE / "af3_output_inventory.csv"
ibu_file = BASE / "ibu_full_msa_complete_ids.txt"

# Read UBELIX inventory
with inventory.open() as f:
    rows = list(csv.DictReader(f))

ubelix = {
    row["peptide_id"].strip().upper()
    for row in rows
    if row["status"] == "complete"
    and (
        row["group"].startswith("full_msa")
        or row["group"].startswith("no_template")
    )
}

# Read IBU completed peptide IDs
ibu = {
    line.strip().upper()
    for line in ibu_file.read_text().splitlines()
    if line.strip()
}

# Compare clusters
overlap = ubelix & ibu
only_ubelix = ubelix - ibu
only_ibu = ibu - ubelix
combined = ubelix | ibu

print("=" * 55)
print("ALPHAFOLD 3 - FULL MSA CLUSTER COMPARISON")
print("=" * 55)

print(f"UBELIX complete:       {len(ubelix):,}")
print(f"IBU complete:          {len(ibu):,}")
print(f"Overlap:               {len(overlap):,}")
print(f"Only UBELIX:           {len(only_ubelix):,}")
print(f"Only IBU:              {len(only_ibu):,}")
print("-" * 55)
print(f"TOTAL UNIQUE:          {len(combined):,}")
print(f"EXPECTED:              {EXPECTED:,}")
print(f"Difference:            {EXPECTED - len(combined):,}")
print("=" * 55)

# Save detailed ID lists
outputs = {
    "full_msa_combined_ids.txt": combined,
    "full_msa_overlap_ids.txt": overlap,
    "full_msa_only_ibu_ids.txt": only_ibu,
    "full_msa_only_ubelix_ids.txt": only_ubelix,
}

for filename, ids in outputs.items():
    path = BASE / filename
    path.write_text(
        "\n".join(sorted(ids)) + ("\n" if ids else "")
    )
    print(f"Saved: {path}")

if len(combined) == EXPECTED:
    print("\nNumerical coverage complete.")
    print("Next: validate IDs against the original manifest.")
else:
    print("\nCoverage requires further investigation.")
