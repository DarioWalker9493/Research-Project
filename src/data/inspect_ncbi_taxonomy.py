import json
from collections import Counter
from pathlib import Path

import pandas as pd


TSV_FILE = Path(
    "data/interim/ncbi_taxonomy/"
    "ncbi_dataset/data/taxonomy_summary.tsv"
)

JSONL_FILE = Path(
    "data/interim/ncbi_taxonomy/"
    "ncbi_dataset/data/taxonomy_report.jsonl"
)


def main():
    # --------------------------------------------------
    # Read taxonomy summary
    # --------------------------------------------------

    taxonomy = pd.read_csv(
        TSV_FILE,
        sep="\t",
        low_memory=False,
    )

    print(f"Taxonomy rows: {len(taxonomy)}")

    # --------------------------------------------------
    # Domain distribution
    # --------------------------------------------------

    print("\nDomains in NCBI taxonomy:")

    print(
        taxonomy["Domain/Realm name"]
        .value_counts(dropna=False)
        .to_string()
    )

    # --------------------------------------------------
    # Inspect query information from JSONL
    # --------------------------------------------------

    records = []

    with JSONL_FILE.open(
        "r",
        encoding="utf-8",
    ) as file:

        for line in file:
            line = line.strip()

            if not line:
                continue

            record = json.loads(line)

            taxonomy_record = record.get(
                "taxonomy",
                {},
            )

            current_name = (
                taxonomy_record
                .get(
                    "currentScientificName",
                    {},
                )
                .get("name")
            )

            classification = (
                taxonomy_record.get(
                    "classification",
                    {},
                )
            )

            domain = (
                classification
                .get("domain", {})
                .get("name")
            )

            records.append(
                {
                    "query": record.get("query"),
                    "taxid": taxonomy_record.get(
                        "taxId"
                    ),
                    "rank": taxonomy_record.get(
                        "rank"
                    ),
                    "current_name": current_name,
                    "domain": domain,
                }
            )

    print(
        f"\nJSONL taxonomy records: "
        f"{len(records)}"
    )

    # --------------------------------------------------
    # Inspect query structure
    # --------------------------------------------------

    print("\nFirst 20 NCBI query mappings:")

    for record in records[:20]:

        print(
            f"  query={record['query']} "
            f"-> taxid={record['taxid']} "
            f"| {record['current_name']} "
            f"| {record['domain']}"
        )

    # --------------------------------------------------
    # Count query values
    # --------------------------------------------------

    query_values = []

    for record in records:

        query = record["query"]

        if isinstance(query, list):
            query_values.extend(
                str(value)
                for value in query
            )

        elif query is not None:
            query_values.append(
                str(query)
            )

    numeric_queries = sum(
        value.isdigit()
        for value in query_values
    )

    non_numeric_queries = (
        len(query_values)
        - numeric_queries
    )

    print("\nQuery information:")

    print(
        f"  Total query values: "
        f"{len(query_values)}"
    )

    print(
        f"  Numeric queries: "
        f"{numeric_queries}"
    )

    print(
        f"  Non-numeric queries: "
        f"{non_numeric_queries}"
    )

    # --------------------------------------------------
    # Ranks
    # --------------------------------------------------

    rank_counts = Counter(
        record["rank"]
        for record in records
    )

    print("\nNCBI ranks:")

    for rank, count in rank_counts.most_common():
        print(
            f"  {rank}: {count}"
        )


if __name__ == "__main__":
    main()