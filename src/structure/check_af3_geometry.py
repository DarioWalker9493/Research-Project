
#!/usr/bin/env python3
"""
AlphaFold 3 structural geometry QC for antimicrobial peptides.

Checks:
- Sequence integrity against DBAASP manifest
- Polymer chain and backbone atom completeness
- CA-CA distances between consecutive residues
- C-N peptide bond distances
- Cysteine SG-SG distances
- Expected versus geometrically plausible disulfide bonds

Uses the existing AF3 confidence QC report.
No GPU or filesystem-wide scan required.

Important:
S-S candidate detection is geometry-based and does not establish
the experimentally annotated disulfide connectivity.
"""

import argparse
import csv
import math

from collections import Counter, defaultdict
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict


# ============================================================
# Project paths
# ============================================================

PROJECT = Path(__file__).resolve().parents[2]

MANIFEST = (
    PROJECT / "data/processed/af3_structure_manifest.csv"
)

CONFIDENCE_QC = (
    PROJECT / "artifacts/alphafold3/af3_quality_report.csv"
)

OUTPUT = (
    PROJECT / "artifacts/alphafold3/af3_geometry_report.csv"
)


# ============================================================
# Amino acid mapping
# ============================================================

AA3 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}


# ============================================================
# Output columns
# ============================================================

FIELDS = [
    "dbaasp_id",
    "af3_group",
    "source_group",
    "status",
    "issues",

    "expected_length",
    "observed_length",
    "sequence_match",
    "observed_sequence",

    "chain_count",
    "missing_backbone_residues",

    "ca_link_outliers",
    "min_ca_link_angstrom",
    "max_ca_link_angstrom",

    "cn_link_outliers",
    "min_cn_link_angstrom",
    "max_cn_link_angstrom",

    "expected_ss_bonds",
    "cysteine_count",
    "sg_count",
    "ss_distance_pairs",
    "ss_candidate_count",
    "ss_candidate_pairs",
    "min_sg_distance_angstrom",

    "chemistry_exact",
    "model_cif",
]


# ============================================================
# Helper functions
# ============================================================

def read_csv(path):

    with path.open(
        newline="",
        encoding="utf-8"
    ) as f:

        return list(csv.DictReader(f))


def cif_column(data, field, n, fallback=None):

    values = data.get("_atom_site." + field)

    if values is None:

        if fallback is None:
            raise ValueError(
                f"CIF missing _atom_site.{field}"
            )

        return [fallback] * n

    if not isinstance(values, list):
        values = [values]

    if len(values) != n:
        raise ValueError(
            f"CIF column length differs: {field}"
        )

    return values


def distance(a, b):

    return math.dist(a, b)


# ============================================================
# Assess a single peptide
# ============================================================

def assess(manifest, prediction, ss_min, ss_max):

    pid = manifest["dbaasp_id"].upper()

    row = dict.fromkeys(FIELDS, "")

    row.update({
        "dbaasp_id": pid,
        "af3_group": manifest["af3_group"],
        "source_group": prediction["source_group"],
        "status": "PASS",
        "expected_length": manifest["sequence_length"],
        "expected_ss_bonds": manifest["disulfide_bond_count"],
        "chemistry_exact": manifest["chemistry_exact"],
        "model_cif": prediction["model_cif"],
    })

    issues = []

    try:

        # ----------------------------------------------------
        # Load CIF
        # ----------------------------------------------------

        path = Path(prediction["model_cif"])

        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError("CIF missing or empty")

        data = MMCIF2Dict(str(path))

        atom_names = data.get(
            "_atom_site.label_atom_id"
        )

        if atom_names is None:
            raise ValueError(
                "CIF has no _atom_site.label_atom_id"
            )

        if not isinstance(atom_names, list):
            atom_names = [atom_names]

        n = len(atom_names)

        comp = cif_column(
            data, "label_comp_id", n
        )

        chain = cif_column(
            data, "label_asym_id", n
        )

        seq_id = cif_column(
            data, "label_seq_id", n
        )

        xyz = [
            cif_column(data, field, n)
            for field in (
                "Cartn_x",
                "Cartn_y",
                "Cartn_z"
            )
        ]

        model_numbers = cif_column(
            data,
            "pdbx_PDB_model_num",
            n,
            fallback="1"
        )

        alt_ids = cif_column(
            data,
            "label_alt_id",
            n,
            fallback="."
        )

        group = cif_column(
            data,
            "group_PDB",
            n,
            fallback="ATOM"
        )

        # ----------------------------------------------------
        # Extract polymer residues
        # ----------------------------------------------------

        residue_atoms = defaultdict(dict)
        residue_names = {}

        for i, atom in enumerate(atom_names):

            if (
                model_numbers[i] != "1"
                or group[i] != "ATOM"
            ):
                continue

            if alt_ids[i] not in (".", "?", "A"):
                continue

            try:
                residue_number = int(seq_id[i])

            except (ValueError, TypeError):
                continue

            point = tuple(
                float(axis[i])
                for axis in xyz
            )

            if not all(math.isfinite(v) for v in point):
                raise ValueError(
                    "Non-finite atom coordinates"
                )

            ident = (
                chain[i],
                residue_number
            )

            if (
                ident in residue_names
                and residue_names[ident] != comp[i]
            ):
                issues.append(
                    "inconsistent_residue_identity"
                )

            residue_names[ident] = comp[i]

            residue_atoms[ident].setdefault(
                atom, point
            )

        if not residue_atoms:
            raise ValueError(
                "No polymer atoms in first CIF model"
            )

        # ----------------------------------------------------
        # Sequence integrity
        # ----------------------------------------------------

        chains = sorted({
            ch for ch, _ in residue_atoms
        })

        row["chain_count"] = len(chains)

        if len(chains) != 1:
            issues.append(
                "unexpected_chain_count"
            )

        ordered = sorted(
            residue_atoms,
            key=lambda key: (
                key[0],
                key[1]
            )
        )

        observed = "".join(
            AA3.get(residue_names[k], "X")
            for k in ordered
        )

        row["observed_sequence"] = observed
        row["observed_length"] = len(ordered)

        expected = (
            manifest["sequence"]
            .strip()
            .upper()
        )

        row["sequence_match"] = (
            observed == expected
        )

        if observed != expected:
            issues.append(
                "sequence_mismatch"
            )

        # ----------------------------------------------------
        # Backbone completeness
        # ----------------------------------------------------

        missing_backbone = sum(
            any(
                atom not in residue_atoms[k]
                for atom in ("N", "CA", "C")
            )
            for k in ordered
        )

        row[
            "missing_backbone_residues"
        ] = missing_backbone

        if missing_backbone:
            issues.append(
                "missing_backbone_atoms"
            )

        # ----------------------------------------------------
        # CA-CA distances
        # ----------------------------------------------------

        ca_dist = []

        for a, b in zip(
            ordered,
            ordered[1:]
        ):

            if (
                a[0] != b[0]
                or b[1] != a[1] + 1
            ):
                continue

            if (
                "CA" in residue_atoms[a]
                and "CA" in residue_atoms[b]
            ):

                ca_dist.append(
                    distance(
                        residue_atoms[a]["CA"],
                        residue_atoms[b]["CA"]
                    )
                )

        ca_outliers = sum(
            d < 2.6 or d > 4.5
            for d in ca_dist
        )

        row["ca_link_outliers"] = ca_outliers

        if ca_dist:

            row["min_ca_link_angstrom"] = round(
                min(ca_dist), 3
            )

            row["max_ca_link_angstrom"] = round(
                max(ca_dist), 3
            )

        if ca_outliers:
            issues.append(
                "ca_link_outlier"
            )

        # ----------------------------------------------------
        # C-N peptide bond distances
        # ----------------------------------------------------

        cn_dist = []

        for a, b in zip(
            ordered,
            ordered[1:]
        ):

            if (
                a[0] != b[0]
                or b[1] != a[1] + 1
            ):
                continue

            if (
                "C" in residue_atoms[a]
                and "N" in residue_atoms[b]
            ):

                cn_dist.append(
                    distance(
                        residue_atoms[a]["C"],
                        residue_atoms[b]["N"]
                    )
                )

        cn_outliers = sum(
            d < 1.1 or d > 1.6
            for d in cn_dist
        )

        row["cn_link_outliers"] = cn_outliers

        if cn_dist:

            row["min_cn_link_angstrom"] = round(
                min(cn_dist), 3
            )

            row["max_cn_link_angstrom"] = round(
                max(cn_dist), 3
            )

        if cn_outliers:
            issues.append(
                "cn_link_outlier"
            )

        # ----------------------------------------------------
        # Cysteine SG coordinates
        # ----------------------------------------------------

        cysteines = [
            k for k in ordered
            if residue_names[k] == "CYS"
        ]

        sg = [
            (
                k,
                residue_atoms[k]["SG"]
            )
            for k in cysteines
            if "SG" in residue_atoms[k]
        ]

        row["cysteine_count"] = len(cysteines)
        row["sg_count"] = len(sg)

        if len(sg) != len(cysteines):
            issues.append(
                "missing_cysteine_sg"
            )

        # ----------------------------------------------------
        # All SG-SG distances
        # ----------------------------------------------------

        pairs = []

        for i in range(len(sg)):

            for j in range(i + 1, len(sg)):

                if sg[i][0][0] != sg[j][0][0]:
                    continue

                d = distance(
                    sg[i][1],
                    sg[j][1]
                )

                residue_a = sg[i][0][1]
                residue_b = sg[j][0][1]

                pairs.append(
                    (d, residue_a, residue_b)
                )

        pairs.sort()

        row["ss_distance_pairs"] = len(pairs)

        if pairs:

            row["min_sg_distance_angstrom"] = round(
                pairs[0][0], 3
            )

        # ----------------------------------------------------
        # Candidate S-S bonds
        # ----------------------------------------------------

        # Greedy selection of non-overlapping close SG pairs.
        # This is a distance-based screening heuristic,
        # NOT definitive disulfide topology validation.

        used = set()
        candidates = []

        for d, a, b in pairs:

            if not ss_min <= d <= ss_max:
                continue

            if a in used or b in used:
                continue

            used.update((a, b))

            candidates.append(
                f"{a}-{b}:{d:.2f}"
            )

        row["ss_candidate_count"] = len(candidates)

        row["ss_candidate_pairs"] = ";".join(
            candidates
        )

        # ----------------------------------------------------
        # Compare against DBAASP annotation
        # ----------------------------------------------------

        expected_n = int(
            manifest["disulfide_bond_count"]
        )

        if (
            manifest["af3_group"] == "disulfide"
            and len(candidates) != expected_n
        ):
            issues.append(
                "ss_candidate_count_mismatch"
            )

        if (
            manifest["af3_group"] != "disulfide"
            and candidates
        ):
            issues.append(
                "unexpected_close_sg_pair"
            )

        if issues:
            row["status"] = "REVIEW"

    except (
        OSError,
        ValueError,
        TypeError,
        KeyError,
        IndexError
    ) as exc:

        row["status"] = "ERROR"

        issues.append(
            f"parsing_error:{exc}"
        )

    row["issues"] = ";".join(
        sorted(set(issues))
    )

    return row


# ============================================================
# Main
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--manifest",
        type=Path,
        default=MANIFEST
    )

    parser.add_argument(
        "--confidence-report",
        type=Path,
        default=CONFIDENCE_QC
    )

    parser.add_argument(
        "--output",
        type=Path,
        default=OUTPUT
    )

    parser.add_argument(
        "--limit",
        type=int,
        default=0,
        help="Smoke test first N predictions"
    )

    parser.add_argument(
        "--ss-min",
        type=float,
        default=1.7
    )

    parser.add_argument(
        "--ss-max",
        type=float,
        default=2.5
    )

    args = parser.parse_args()

    # ----------------------------------------------------
    # Load manifests
    # ----------------------------------------------------

    manifests = {
        r["dbaasp_id"].upper(): r
        for r in read_csv(args.manifest)
        if r["af3_mode"] != "special_review"
    }

    predictions = read_csv(
        args.confidence_report
    )

    if (
        len(manifests) != 10105
        or len(predictions) != 10105
    ):
        raise SystemExit(
            "Expected 10,105 main-cohort peptides "
            "and confidence-QC rows"
        )

    if {
        r["dbaasp_id"].upper()
        for r in predictions
    } != set(manifests):

        raise SystemExit(
            "Confidence report IDs do not match "
            "the main manifest cohort"
        )

    if any(
        r["qc_status"] != "PASS"
        for r in predictions
    ):

        raise SystemExit(
            "Confidence QC must PASS for all peptides"
        )

    predictions.sort(
        key=lambda r: r["dbaasp_id"]
    )

    if args.limit:
        predictions = predictions[:args.limit]

    print(
        f"AF3 geometry QC: "
        f"{len(predictions):,} peptide(s)",
        flush=True
    )

    # ----------------------------------------------------
    # Run geometry QC
    # ----------------------------------------------------

    records = []

    for i, pred in enumerate(
        predictions, 1
    ):

        pid = pred["dbaasp_id"].upper()

        records.append(
            assess(
                manifests[pid],
                pred,
                args.ss_min,
                args.ss_max
            )
        )

        if (
            i % 500 == 0
            or i == len(predictions)
        ):

            print(
                f"Processed {i:,}/"
                f"{len(predictions):,}",
                flush=True
            )

    # ----------------------------------------------------
    # Save results
    # ----------------------------------------------------

    args.output.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with args.output.open(
        "w",
        newline="",
        encoding="utf-8"
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=FIELDS
        )

        writer.writeheader()
        writer.writerows(records)

    # ----------------------------------------------------
    # Summary
    # ----------------------------------------------------

    print("\n===== AF3 GEOMETRY SCREEN =====")

    for grp in (
        "simple_backbone_unmodified",
        "simple_backbone_terminal_modified",
        "disulfide"
    ):

        counts = Counter(
            r["status"]
            for r in records
            if r["af3_group"] == grp
        )

        print(
            f"{grp}: {dict(counts)}"
        )

    overall = Counter(
        r["status"]
        for r in records
    )

    issues = Counter(
        issue
        for r in records
        for issue in r["issues"].split(";")
        if issue
    )

    print(
        f"Total statuses: {dict(overall)}"
    )

    print(
        f"Flag categories: "
        f"{dict(issues.most_common())}"
    )

    flagged = [
        r for r in records
        if r["status"] != "PASS"
    ]

    for row in flagged[:10]:

        print(
            f"  Example: {row['dbaasp_id']}: "
            f"{row['issues']}"
        )

    print(
        f"Saved CSV: {args.output}"
    )

    print(
        "PASS means basic coordinate and sequence "
        "screening only; no experimental or "
        "disulfide topology validation."
    )


if __name__ == "__main__":
    main()
