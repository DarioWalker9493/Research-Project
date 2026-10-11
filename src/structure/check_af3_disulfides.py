
#!/usr/bin/env python3
"""
AlphaFold 3 disulfide topology quality control.

Compares original DBAASP disulfide bond annotations
against the predicted AlphaFold 3 sulfur coordinates.

Reports:
- Annotated Cys-Cys bond positions
- SG-SG distances
- Missing or additional geometric disulfide candidates
- Undefined DBAASP bond positions
- Additional intrachain chemistry / cyclizations

Distance consistency is not experimental validation.
"""

import argparse
import csv
import json
import math

from collections import Counter
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict


PROJECT = Path(__file__).resolve().parents[2]

MANIFEST = PROJECT / "data/processed/af3_structure_manifest.csv"

CONFIDENCE = (
    PROJECT / "artifacts/alphafold3/af3_quality_report.csv"
)

RAW_DIR = PROJECT / "data/raw/dbaasp/peptides"

REPORT = (
    PROJECT / "artifacts/alphafold3/"
    "af3_disulfide_topology_report.csv"
)

BOND_REPORT = (
    PROJECT / "artifacts/alphafold3/"
    "af3_disulfide_bonds.csv"
)


SUMMARY_FIELDS = [
    "dbaasp_id",
    "sequence_length",
    "source_group",
    "other_bond_count",
    "other_bond_types",
    "chemistry_mixed",
    "expected_ss_bonds",
    "valid_annotated_pairs",
    "undefined_or_invalid_pairs",
    "annotated_close_pairs",
    "annotated_distant_pairs",
    "cysteine_count",
    "sg_atom_count",
    "geometric_candidate_count",
    "annotated_pairs",
    "geometric_candidate_pairs",
    "missing_annotated_pairs",
    "extra_geometric_pairs",
    "topology_status",
    "issues",
    "model_cif",
]

BOND_FIELDS = [
    "dbaasp_id",
    "bond_id",
    "position1",
    "position2",
    "note",
    "distance_angstrom",
    "distance_status",
    "reason",
]


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def get_name(value):
    if isinstance(value, dict):
        return value.get("name", "")
    return str(value or "")


def cif_column(data, field, n, default=None):
    values = data.get("_atom_site." + field)

    if values is None:
        if default is None:
            raise ValueError(f"Missing CIF field: {field}")
        return [default] * n

    if not isinstance(values, list):
        values = [values]

    if len(values) != n:
        raise ValueError(f"Invalid CIF column length: {field}")

    return values


def extract_sg_coordinates(path):
    """Extract CYS sulfur coordinates from the first CIF model."""

    data = MMCIF2Dict(str(path))

    names = data.get("_atom_site.label_atom_id")

    if names is None:
        raise ValueError("Missing atom names")

    if not isinstance(names, list):
        names = [names]

    n = len(names)

    positions = cif_column(data, "label_seq_id", n)
    residues = cif_column(data, "label_comp_id", n)
    chains = cif_column(data, "label_asym_id", n)

    groups = cif_column(data, "group_PDB", n, "ATOM")
    models = cif_column(
        data, "pdbx_PDB_model_num", n, "1"
    )
    alt_ids = cif_column(data, "label_alt_id", n, ".")

    x = cif_column(data, "Cartn_x", n)
    y = cif_column(data, "Cartn_y", n)
    z = cif_column(data, "Cartn_z", n)

    sg = {}
    chain_ids = set()

    for i, atom in enumerate(names):

        if groups[i] != "ATOM":
            continue

        if models[i] != "1":
            continue

        if alt_ids[i] not in (".", "?", "A"):
            continue

        chain_ids.add(chains[i])

        if atom != "SG" or residues[i] != "CYS":
            continue

        if positions[i] in (".", "?"):
            continue

        position = int(positions[i])

        xyz = (
            float(x[i]),
            float(y[i]),
            float(z[i]),
        )

        if not all(math.isfinite(v) for v in xyz):
            raise ValueError("Invalid sulfur coordinates")

        key = (chains[i], position)

        if key in sg:
            raise ValueError(f"Duplicate SG atom: {key}")

        sg[key] = xyz

    if len(chain_ids) != 1:
        raise ValueError(
            f"Expected one chain, found {len(chain_ids)}"
        )

    chain = next(iter(chain_ids))

    return {
        position: xyz
        for (ch, position), xyz in sg.items()
        if ch == chain
    }


def format_pairs(pairs):
    return ";".join(
        f"{a}-{b}" for a, b in sorted(pairs)
    )


def assess_peptide(manifest, prediction, ss_min, ss_max):

    pid = manifest["dbaasp_id"].upper()
    sequence = manifest["sequence"].strip().upper()

    result = dict.fromkeys(SUMMARY_FIELDS, "")

    result.update({
        "dbaasp_id": pid,
        "sequence_length": len(sequence),
        "source_group": prediction["source_group"],
        "expected_ss_bonds": int(
            manifest["disulfide_bond_count"]
        ),
        "cysteine_count": sequence.count("C"),
        "model_cif": prediction["model_cif"],
    })

    issues = []
    bond_details = []

    try:

        # ============================================
        # Original DBAASP annotations
        # ============================================

        raw_path = RAW_DIR / f"{pid}.json"

        with raw_path.open(encoding="utf-8") as f:
            peptide = json.load(f)

        raw_sequence = (
            peptide.get("sequence") or ""
        ).strip().upper()

        if raw_sequence != sequence:
            raise ValueError(
                "Raw DBAASP sequence does not match manifest"
            )

        intrachain = peptide.get("intrachainBonds") or []

        dsb = [
            b for b in intrachain
            if get_name(b.get("type")) == "DSB"
        ]

        other = [
            b for b in intrachain
            if get_name(b.get("type")) != "DSB"
        ]

        result["other_bond_count"] = len(other)
        result["chemistry_mixed"] = bool(other)

        other_types = {
            f"{get_name(b.get('type'))}/"
            f"{get_name(b.get('cycleType'))}"
            for b in other
        }

        result["other_bond_types"] = ";".join(
            sorted(other_types)
        )

        if other:
            issues.append("additional_intrachain_chemistry")

        if len(dsb) != int(
            manifest["disulfide_bond_count"]
        ):
            issues.append("manifest_bond_count_mismatch")

        # ============================================
        # AF3 sulfur coordinates
        # ============================================

        sg = extract_sg_coordinates(
            Path(prediction["model_cif"])
        )

        result["sg_atom_count"] = len(sg)

        if len(sg) != sequence.count("C"):
            issues.append("missing_cysteine_sg")

        # ============================================
        # Geometrically close S-S candidates
        # ============================================

        close_pairs = []
        positions = sorted(sg)

        for i, a in enumerate(positions):
            for b in positions[i + 1:]:

                d = math.dist(sg[a], sg[b])

                if ss_min <= d <= ss_max:
                    close_pairs.append((d, a, b))

        # Greedy non-overlapping candidate matching.
        # This is a screening heuristic, not a
        # definitive bond assignment.

        used = set()
        candidates = set()

        for d, a, b in sorted(close_pairs):

            if a in used or b in used:
                continue

            candidates.add((a, b))
            used.update((a, b))

        # ============================================
        # Compare each annotated DSB
        # ============================================

        annotated = set()
        undefined = 0
        close = 0
        distant = 0

        for bond in dsb:

            p1 = bond.get("position1")
            p2 = bond.get("position2")

            detail = {
                "dbaasp_id": pid,
                "bond_id": bond.get("id", ""),
                "position1": p1,
                "position2": p2,
                "note": bond.get("note") or "",
                "distance_angstrom": "",
                "distance_status": "",
                "reason": "",
            }

            try:
                a = int(p1)
                b = int(p2)
            except (TypeError, ValueError):
                a, b = -1, -1

            # Unknown or invalid positions
            if (
                a == b
                or min(a, b) < 1
                or max(a, b) > len(sequence)
            ):

                detail["distance_status"] = "UNDEFINED"
                detail["reason"] = (
                    "invalid_or_undefined_positions"
                )
                undefined += 1

            elif (
                sequence[a - 1] != "C"
                or sequence[b - 1] != "C"
            ):

                detail["distance_status"] = "INVALID"
                detail["reason"] = "endpoint_not_cysteine"
                undefined += 1

            else:

                a, b = sorted((a, b))
                annotated.add((a, b))

                if a not in sg or b not in sg:

                    detail["distance_status"] = "MISSING_SG"
                    detail["reason"] = (
                        "sulfur_missing_from_model"
                    )
                    distant += 1

                else:

                    d = math.dist(sg[a], sg[b])

                    detail["distance_angstrom"] = round(
                        d, 3
                    )

                    if ss_min <= d <= ss_max:

                        detail["distance_status"] = "CLOSE"
                        close += 1

                    else:

                        detail["distance_status"] = "DISTANT"
                        distant += 1

            bond_details.append(detail)

        # ============================================
        # Final topology comparison
        # ============================================

        missing = annotated - candidates
        extra = candidates - annotated

        result.update({
            "valid_annotated_pairs": len(annotated),
            "undefined_or_invalid_pairs": undefined,
            "annotated_close_pairs": close,
            "annotated_distant_pairs": distant,
            "geometric_candidate_count": len(candidates),
            "annotated_pairs": format_pairs(annotated),
            "geometric_candidate_pairs": format_pairs(
                candidates
            ),
            "missing_annotated_pairs": format_pairs(
                missing
            ),
            "extra_geometric_pairs": format_pairs(
                extra
            ),
        })

        if undefined:
            issues.append(
                "undefined_or_invalid_dsb_position"
            )

        if distant:
            issues.append("annotated_ss_distance_outlier")

        if missing:
            issues.append("missing_annotated_pair")

        if extra:
            issues.append("extra_geometric_pair")

        if undefined:

            result["topology_status"] = (
                "UNRESOLVED_ANNOTATION"
            )

        elif (
            missing
            or extra
            or distant
            or len(dsb) != len(annotated)
        ):

            result["topology_status"] = "REVIEW"

        else:

            result["topology_status"] = "DISTANCE_MATCH"

    except (OSError, ValueError, TypeError, KeyError) as exc:

        result["topology_status"] = "ERROR"
        issues.append(f"processing_error:{exc}")

    result["issues"] = ";".join(
        sorted(set(issues))
    )

    return result, bond_details


def write_csv(path, fields, rows):

    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with path.open(
        "w",
        newline="",
        encoding="utf-8"
    ) as f:

        writer = csv.DictWriter(
            f, fieldnames=fields
        )

        writer.writeheader()
        writer.writerows(rows)


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--limit", type=int, default=0
    )

    parser.add_argument(
        "--output", type=Path, default=REPORT
    )

    parser.add_argument(
        "--bond-output", type=Path, default=BOND_REPORT
    )

    parser.add_argument(
        "--ss-min", type=float, default=1.7
    )

    parser.add_argument(
        "--ss-max", type=float, default=2.5
    )

    args = parser.parse_args()

    if args.ss_min >= args.ss_max:
        parser.error("Invalid S-S distance range")

    manifest = [
        r for r in read_csv(MANIFEST)
        if r["af3_group"] == "disulfide"
    ]

    assert len(manifest) == 1482

    confidence = {
        r["dbaasp_id"].upper(): r
        for r in read_csv(CONFIDENCE)
    }

    assert all(
        r["dbaasp_id"].upper() in confidence
        for r in manifest
    )

    manifest.sort(
        key=lambda r: r["dbaasp_id"]
    )

    if args.limit:
        manifest = manifest[:args.limit]

    results = []
    bonds = []

    for i, peptide in enumerate(manifest, 1):

        pid = peptide["dbaasp_id"].upper()

        result, details = assess_peptide(
            peptide,
            confidence[pid],
            args.ss_min,
            args.ss_max
        )

        results.append(result)
        bonds.extend(details)

        if i % 250 == 0 or i == len(manifest):

            print(
                f"Processed {i:,}/{len(manifest):,}",
                flush=True
            )

    write_csv(
        args.output,
        SUMMARY_FIELDS,
        results
    )

    write_csv(
        args.bond_output,
        BOND_FIELDS,
        bonds
    )

    print("\n===== AF3 DISULFIDE TOPOLOGY QC =====")

    statuses = Counter(
        r["topology_status"]
        for r in results
    )

    print("Peptides:", len(results))
    print("Topology status:", dict(statuses))

    print(
        "Mixed chemistry:",
        sum(
            r["chemistry_mixed"] is True
            for r in results
        )
    )

    print(
        "Undefined/invalid bond endpoints:",
        sum(
            b["distance_status"] in (
                "UNDEFINED", "INVALID"
            )
            for b in bonds
        )
    )

    print(
        "Bond distance status:",
        dict(Counter(
            b["distance_status"]
            for b in bonds
        ))
    )

    print("Summary:", args.output)
    print("Per-bond report:", args.bond_output)

    print(
        "NOTE: Geometry screening does not establish "
        "experimental bond topology."
    )


if __name__ == "__main__":
    main()
