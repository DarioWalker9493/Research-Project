import json
from pathlib import Path

import pandas as pd


SPECIES_FILE = Path(
    "data/interim/species_summary.csv"
)

NCBI_FILE = Path(
    "data/interim/ncbi_taxonomy_summary.jsonl"
)

OUTPUT_FILE = Path(
    "data/interim/species_taxonomy_mapping.csv"
)

UNRESOLVED_FILE = Path(
    "data/interim/species_taxonomy_unresolved.csv"
)


def detect_encoding(file_path):
    """
    Detect UTF-16 files created by Windows PowerShell redirection.

    Otherwise default to UTF-8 with optional BOM support.
    """

    with file_path.open("rb") as file:
        first_bytes = file.read(4)

    if first_bytes.startswith(b"\xff\xfe"):
        return "utf-16"

    if first_bytes.startswith(b"\xfe\xff"):
        return "utf-16"

    return "utf-8-sig"


def get_name(value):
    """
    Extract a taxonomy name from an NCBI dictionary.

    Example:
        {"id": 2, "name": "Bacteria"}
        -> "Bacteria"
    """

    if isinstance(value, dict):
        return value.get("name")

    return None


def get_id(value):
    """
    Extract a taxonomy ID from an NCBI dictionary.

    Example:
        {"id": 2, "name": "Bacteria"}
        -> 2
    """

    if isinstance(value, dict):
        return value.get("id")

    return None


def extract_reports(record):
    """
    Support both possible NCBI JSON structures.

    Direct report:
        {
            "query": [...],
            "taxonomy": {...}
        }

    Wrapped report:
        {
            "reports": [...]
        }
    """

    if "reports" in record:
        return record["reports"]

    return [record]


def parse_ncbi_report(report):
    """
    Convert one NCBI taxonomy report into a flat dictionary.
    """

    query = report.get("query")

    if isinstance(query, list):
        query_name = query[0] if query else None
    else:
        query_name = query

    taxonomy = report.get("taxonomy") or {}

    classification = (
        taxonomy.get("classification") or {}
    )

    current_scientific_name = (
        taxonomy.get("current_scientific_name")
        or taxonomy.get("currentScientificName")
        or {}
    )

    return {
        "species_name": query_name,

        "ncbi_taxid": taxonomy.get(
            "tax_id",
            taxonomy.get("taxId"),
        ),

        "ncbi_rank": taxonomy.get("rank"),

        "ncbi_current_name": (
            current_scientific_name.get("name")
            if isinstance(
                current_scientific_name,
                dict,
            )
            else None
        ),

        "domain": get_name(
            classification.get("domain")
        ),

        "domain_taxid": get_id(
            classification.get("domain")
        ),

        "kingdom": get_name(
            classification.get("kingdom")
        ),

        "kingdom_taxid": get_id(
            classification.get("kingdom")
        ),

        "phylum": get_name(
            classification.get("phylum")
        ),

        "phylum_taxid": get_id(
            classification.get("phylum")
        ),

        "class": get_name(
            classification.get("class")
        ),

        "class_taxid": get_id(
            classification.get("class")
        ),

        "order": get_name(
            classification.get("order")
        ),

        "order_taxid": get_id(
            classification.get("order")
        ),

        "family": get_name(
            classification.get("family")
        ),

        "family_taxid": get_id(
            classification.get("family")
        ),

        "genus": get_name(
            classification.get("genus")
        ),

        "genus_taxid": get_id(
            classification.get("genus")
        ),

        "ncbi_species": get_name(
            classification.get("species")
        ),

        "ncbi_species_taxid": get_id(
            classification.get("species")
        ),
    }


def main():
    # --------------------------------------------------
    # Load our normalized species list
    # --------------------------------------------------

    species_summary = pd.read_csv(
        SPECIES_FILE,
        low_memory=False,
    )

    print(
        f"Input species: "
        f"{len(species_summary)}"
    )

    # --------------------------------------------------
    # Detect NCBI file encoding
    # --------------------------------------------------

    encoding = detect_encoding(
        NCBI_FILE
    )

    print(
        f"Detected NCBI file encoding: "
        f"{encoding}"
    )

    # --------------------------------------------------
    # Parse NCBI JSONL
    # --------------------------------------------------

    taxonomy_rows = []

    with NCBI_FILE.open(
        "r",
        encoding=encoding,
    ) as file:

        for line in file:
            line = line.strip()

            if not line:
                continue

            record = json.loads(line)

            reports = extract_reports(
                record
            )

            for report in reports:
                taxonomy_rows.append(
                    parse_ncbi_report(
                        report
                    )
                )

    taxonomy_df = pd.DataFrame(
        taxonomy_rows
    )

    print(
        f"NCBI resolved records: "
        f"{len(taxonomy_df)}"
    )

    print(
        f"Unique NCBI query names: "
        f"{taxonomy_df['species_name'].nunique()}"
    )

    # --------------------------------------------------
    # Check duplicate query mappings
    # --------------------------------------------------

    duplicate_queries = (
        taxonomy_df["species_name"]
        .value_counts()
    )

    duplicate_queries = (
        duplicate_queries[
            duplicate_queries > 1
        ]
    )

    print(
        f"NCBI query names with multiple mappings: "
        f"{len(duplicate_queries)}"
    )

    # --------------------------------------------------
    # Merge with all original species
    # --------------------------------------------------

    mapping = species_summary.merge(
        taxonomy_df,
        on="species_name",
        how="left",
        validate="one_to_one",
    )

    # --------------------------------------------------
    # Resolution flag
    # --------------------------------------------------

    mapping["taxonomy_resolved"] = (
        mapping["ncbi_taxid"]
        .notna()
    )

    resolved = mapping[
        mapping["taxonomy_resolved"]
    ].copy()

    unresolved = mapping[
        ~mapping["taxonomy_resolved"]
    ].copy()

    # --------------------------------------------------
    # Save
    # --------------------------------------------------

    mapping.to_csv(
        OUTPUT_FILE,
        index=False,
    )

    unresolved.to_csv(
        UNRESOLVED_FILE,
        index=False,
    )

    # --------------------------------------------------
    # Summary
    # --------------------------------------------------

    print(
        f"\nResolved species: "
        f"{len(resolved)}"
    )

    print(
        f"Unresolved species: "
        f"{len(unresolved)}"
    )

    print(
        f"Taxonomy coverage: "
        f"{len(resolved) / len(mapping) * 100:.2f}%"
    )

    print(
        "\nResolved species by domain:"
    )

    print(
        resolved["domain"]
        .value_counts(
            dropna=False
        )
        .to_string()
    )

    print(
        "\nMIC rows represented by each domain:"
    )

    print(
        resolved.groupby(
            "domain",
            dropna=False,
        )["mic_rows"]
        .sum()
        .sort_values(
            ascending=False
        )
        .to_string()
    )

    print(
        "\nTop 20 unresolved species:"
    )

    if len(unresolved) == 0:
        print("  None")

    else:
        print(
            unresolved[
                [
                    "species_name",
                    "mic_rows",
                    "unique_peptides",
                ]
            ]
            .head(20)
            .to_string(
                index=False
            )
        )

    print(
        f"\nSaved taxonomy mapping to:"
        f"\n  {OUTPUT_FILE}"
    )

    print(
        f"\nSaved unresolved species to:"
        f"\n  {UNRESOLVED_FILE}"
    )


if __name__ == "__main__":
    main()