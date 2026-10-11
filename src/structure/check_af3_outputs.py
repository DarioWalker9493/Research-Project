
#!/usr/bin/env python3
"""
Inventory and validate AlphaFold 3 outputs.

- Scan all AF3 output directories on UBELIX
- Count model CIF and confidence JSON files
- Detect incomplete outputs
- Identify duplicate peptide IDs
- Compare Full-MSA and MSA-free coverage
- Export results to CSV

Optional --deep: validate confidence JSON contents.
"""

import argparse
import csv
import json
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path


MODEL_SUFFIX = "_model.cif"
CONF_SUFFIX = "_summary_confidences.json"


def main():

    parser = argparse.ArgumentParser(
        description="Check AlphaFold 3 output completeness"
    )

    parser.add_argument(
        "--root",
        type=Path,
        default=Path.home() / "alphafold3/output",
    )

    parser.add_argument(
        "--report",
        type=Path,
        default=Path(
            "artifacts/alphafold3/af3_output_inventory.csv"
        ),
    )

    parser.add_argument(
        "--expected-full-msa",
        type=int,
        default=1482,
    )

    parser.add_argument(
        "--deep",
        action="store_true",
        help="Validate confidence JSON files",
    )

    args = parser.parse_args()

    root = args.root.expanduser().resolve()

    if not root.is_dir():
        sys.exit(f"ERROR: Output directory not found: {root}")

    print("=" * 60)
    print("AlphaFold 3 Output Inventory")
    print("=" * 60)
    print(f"Root: {root}")
    print("Scanning all output directories...")
    print()

    start = time.monotonic()

    # Single filesystem traversal using GNU find
    # More efficient than repeated pathlib.rglob calls

    cmd = [
        "find",
        str(root),
        "(",
        "-name", f"*{MODEL_SUFFIX}",
        "-o",
        "-name", f"*{CONF_SUFFIX}",
        ")",
        "-type", "f",
        "-printf", "%p\t%s\n",
    ]

    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        text=True,
        bufsize=1,
    )

    records = {}
    file_count = 0

    assert proc.stdout is not None

    for line in proc.stdout:

        try:
            raw_path, raw_size = line.rstrip("\n").rsplit(
                "\t", 1
            )

            path = Path(raw_path)
            relative = path.relative_to(root)

            group = (
                relative.parts[0]
                if len(relative.parts) > 1
                else "(root)"
            )

            name = path.name

            if name.endswith(MODEL_SUFFIX):

                peptide_id = name[
                    :-len(MODEL_SUFFIX)
                ].upper()

                kind = "model"

            elif name.endswith(CONF_SUFFIX):

                peptide_id = name[
                    :-len(CONF_SUFFIX)
                ].upper()

                kind = "confidence"

            else:
                continue

            key = (str(path.parent), peptide_id)

            record = records.setdefault(
                key,
                {
                    "group": group,
                    "peptide_id": peptide_id,
                    "model": "",
                    "confidence": "",
                    "model_bytes": 0,
                    "confidence_bytes": 0,
                },
            )

            record[kind] = str(path)
            record[f"{kind}_bytes"] = int(raw_size)

            file_count += 1

            if file_count % 2500 == 0:

                elapsed = time.monotonic() - start

                print(
                    f"Found {file_count:,} files "
                    f"({elapsed:.0f} seconds)",
                    flush=True,
                )

        except (ValueError, OSError) as exc:

            print(
                f"WARNING: {exc}",
                file=sys.stderr,
            )

    if proc.wait() != 0:
        sys.exit("ERROR: Filesystem scan failed")

    # --------------------------------------------------
    # Validate file pairs
    # --------------------------------------------------

    rows = []
    groups = defaultdict(Counter)
    unique_complete = defaultdict(set)

    for record in records.values():

        if not record["model"]:

            status = "missing_model"

        elif not record["confidence"]:

            status = "missing_confidence"

        elif record["model_bytes"] == 0:

            status = "empty_model"

        elif record["confidence_bytes"] == 0:

            status = "empty_confidence"

        else:

            status = "complete"

            if args.deep:

                try:

                    with open(
                        record["confidence"],
                        encoding="utf-8",
                    ) as handle:

                        payload = json.load(handle)

                    if (
                        not isinstance(payload, dict)
                        or not payload
                    ):

                        status = "invalid_confidence_json"

                except (
                    OSError,
                    ValueError,
                    UnicodeError,
                ):

                    status = "invalid_confidence_json"

        record["status"] = status

        group = record["group"]

        groups[group][status] += 1

        if status == "complete":

            unique_complete[group].add(
                record["peptide_id"]
            )

        rows.append(record)

    # --------------------------------------------------
    # Export CSV
    # --------------------------------------------------

    report = args.report.expanduser()

    report.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    columns = [
        "group",
        "peptide_id",
        "status",
        "model",
        "model_bytes",
        "confidence",
        "confidence_bytes",
    ]

    with report.open(
        "w",
        newline="",
        encoding="utf-8",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
        )

        writer.writeheader()

        writer.writerows(
            sorted(
                rows,
                key=lambda r: (
                    r["group"],
                    r["peptide_id"],
                    r["model"],
                ),
            )
        )

    # --------------------------------------------------
    # Summary by output directory
    # --------------------------------------------------

    elapsed = time.monotonic() - start

    print()
    print("=" * 60)
    print("AF3 OUTPUT SUMMARY")
    print("=" * 60)

    print(f"Files found: {file_count:,}")
    print(f"Structure entries: {len(rows):,}")
    print(f"Elapsed: {elapsed:.1f} seconds")

    top_dirs = {
        p.name
        for p in root.iterdir()
        if p.is_dir()
    }

    for group in sorted(top_dirs | set(groups)):

        counts = groups[group]

        incomplete = sum(
            count
            for status, count in counts.items()
            if status != "complete"
        )

        print()
        print(f"[{group}]")
        print(
            f"  Complete: "
            f"{counts['complete']:,}"
        )
        print(
            f"  Unique peptides: "
            f"{len(unique_complete[group]):,}"
        )
        print(
            f"  Incomplete: {incomplete:,}"
        )

        for status, count in sorted(counts.items()):

            if status != "complete":

                print(
                    f"    {status}: {count}"
                )

    # --------------------------------------------------
    # Compare Full-MSA and MSA-free
    # --------------------------------------------------

    def is_full_msa(group):

        return (
            group.startswith("full_msa")
            or group.startswith("no_template")
        )

    def is_msa_free(group):

        return group.startswith("msa_free")

    full_rows = [
        r
        for r in rows
        if is_full_msa(r["group"])
        and r["status"] == "complete"
    ]

    free_rows = [
        r
        for r in rows
        if is_msa_free(r["group"])
        and r["status"] == "complete"
    ]

    full_ids = {
        r["peptide_id"]
        for r in full_rows
    }

    free_ids = {
        r["peptide_id"]
        for r in free_rows
    }

    print()
    print("=" * 60)
    print("UNIQUE PEPTIDE COVERAGE")
    print("=" * 60)

    print(
        f"Full-MSA unique peptides: "
        f"{len(full_ids):,}"
    )

    print(
        f"Full-MSA duplicates: "
        f"{len(full_rows) - len(full_ids):,}"
    )

    print(
        f"MSA-free unique peptides: "
        f"{len(free_ids):,}"
    )

    print(
        f"MSA-free duplicates: "
        f"{len(free_rows) - len(free_ids):,}"
    )

    print(
        f"Overlap between methods: "
        f"{len(full_ids & free_ids):,}"
    )

    print()
    print(
        f"Full-MSA coverage on this cluster: "
        f"{len(full_ids):,}/"
        f"{args.expected_full_msa:,}"
    )

    # --------------------------------------------------
    # Duplicate examples
    # --------------------------------------------------

    duplicates = Counter(
        r["peptide_id"]
        for r in full_rows
    )

    duplicate_examples = [
        (pid, count)
        for pid, count in duplicates.most_common()
        if count > 1
    ]

    if duplicate_examples:

        print()
        print("Full-MSA duplicate examples:")

        for pid, count in duplicate_examples[:10]:

            print(
                f"  {pid}: {count} copies"
            )

    # --------------------------------------------------
    # Incomplete outputs
    # --------------------------------------------------

    incomplete_rows = [
        r
        for r in rows
        if r["status"] != "complete"
    ]

    if incomplete_rows:

        print()
        print("Incomplete output examples:")

        for record in incomplete_rows[:10]:

            print(
                f"  {record['group']}/"
                f"{record['peptide_id']}: "
                f"{record['status']}"
            )

    print()
    print("=" * 60)
    print(f"CSV report: {report.resolve()}")
    print("=" * 60)

    print(
        "Note: Structural confidence and "
        "biological validity are not assessed."
    )


if __name__ == "__main__":
    main()
