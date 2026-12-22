#!/usr/bin/env python3
"""Full-MSA unmodified clash provenance and review manifest.

Compares prepared structures with original AF3 structures.
Read-only for structures; optional immutable CSV report.
"""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from openmm import unit
from openmm.app import PDBxFile

from audit_full_msa_unmodified_clashes_v1 import inspect

ROOT = Path(__file__).resolve().parents[4]

MANIFEST = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "full_msa_qm_prescreen_v1.csv"
)

RAW = ROOT / "data/raw/dbaasp/peptides"

REPORT = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_unmodified_clash_provenance_v1.csv"
)


def measure_source(path, disulfides):
    model = PDBxFile(str(path))
    atoms = list(model.topology.atoms())

    coords = np.asarray(
        model.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    adjacency = {a.index: set() for a in atoms}

    for a, b in model.topology.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    heavy = [
        a for a in atoms
        if a.element is not None
        and a.element.symbol != "H"
    ]

    tree = cKDTree(
        np.asarray([coords[a.index] for a in heavy])
    )

    contacts = []

    for i, j in tree.query_pairs(r=2.0):
        a, b = heavy[i], heavy[j]

        if b.index in adjacency[a.index]:
            continue

        if any(
            b.index in adjacency[k]
            for k in adjacency[a.index]
        ):
            continue

        pair = tuple(sorted((
            a.residue.index + 1,
            b.residue.index + 1,
        )))

        if (
            a.name == "SG"
            and b.name == "SG"
            and pair in disulfides
        ):
            continue

        d = float(np.linalg.norm(
            coords[a.index] - coords[b.index]
        ))

        contacts.append((
            d,
            a.residue.index + 1,
            a.name,
            b.residue.index + 1,
            b.name,
        ))

    contacts.sort()

    return {
        "source_severe": sum(
            x[0] < 1.6 for x in contacts
        ),
        "source_below_2": len(contacts),
        "source_min": (
            contacts[0][0] if contacts else None
        ),
        "source_worst": (
            contacts[0] if contacts else None
        ),
    }


def source_disulfides(pid):
    raw = json.loads(
        (RAW / f"{pid}.json").read_text()
    )

    pairs = set()

    for bond in raw.get("intrachainBonds") or []:
        kind = bond.get("type", "")

        if isinstance(kind, dict):
            kind = kind.get("name", "")

        if str(kind).upper() != "DSB":
            raise ValueError(
                f"{pid}: unexpected intrachain chemistry"
            )

        a = int(bond["position1"])
        b = int(bond["position2"])

        pairs.add(tuple(sorted((a, b))))

    return pairs


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--write",
        action="store_true",
    )
    args = parser.parse_args()

    with MANIFEST.open(newline="", encoding="utf-8") as f:
        rows = [
            r for r in csv.DictReader(f)
            if r["prescreen_status"]
            == "PREP_UNMODIFIED"
        ]

    assert len(rows) == 1022

    counts = Counter()
    provenance = Counter()
    report = []

    for task_id, row in enumerate(rows):
        pid = row["peptide_id"].upper()

        result = inspect(task_id, row)

        severe = result["severe_below_1_6A"]
        below2 = result["nonbonded_below_2A"]

        if severe:
            status = "STRUCTURE_REVIEW"
        elif below2:
            status = "CONTACT_REVIEW"
        elif result["origin"] == "AF3_SOURCE":
            status = "TERMINAL_OXT_REVIEW"
        else:
            status = "PENDING_FULL_CHEMISTRY_QC"

        counts[status] += 1

        source = {
            "source_severe": 0,
            "source_below_2": 0,
            "source_min": None,
            "source_worst": None,
        }

        cause = "NOT_ASSESSED"

        if status != "PENDING_FULL_CHEMISTRY_QC":
            source = measure_source(
                Path(row["canonical_ibu_cif"]),
                source_disulfides(pid),
            )

            if source["source_severe"] > 0:
                cause = "SEVERE_CLASH_IN_ORIGINAL_AF3"
            elif severe:
                cause = "SEVERE_CLASH_IN_PREPARED_ONLY"
            elif source["source_below_2"] > 0:
                cause = "CONTACT_IN_ORIGINAL_AF3"
            elif below2:
                cause = "CONTACT_IN_PREPARED_ONLY"
            else:
                cause = "TERMINAL_GEOMETRY_ONLY"

            provenance[cause] += 1

        record = {
            "task_id": task_id,
            "peptide_id": pid,
            "review_status": status,
            "input_origin": result["origin"],
            "prepared_severe_pairs": severe,
            "prepared_contacts_below_2A": below2,
            "prepared_min_nonbonded_A": (
                result["min_nonbonded"] or ""
            ),
            "prepared_worst_pair": str(
                result["worst_pair"] or ""
            ),
            "terminal_n_c_A": result["n_c"],
            "terminal_n_oxt_A": result["n_oxt"],
            "terminal_c_oxt_A": result["c_oxt"],
            "af3_severe_pairs": source["source_severe"],
            "af3_contacts_below_2A": source["source_below_2"],
            "af3_min_nonbonded_A": (
                source["source_min"] or ""
            ),
            "af3_worst_pair": str(
                source["source_worst"] or ""
            ),
            "clash_origin_class": cause,
            "xtb_release": "NO",
            "qc_note": (
                "Clash-screen review, not final chemistry QC"
            ),
        }

        report.append(record)

    print("=== FULL-MSA CLASH PROVENANCE AUDIT ===")
    print("Total:", len(report))

    print("\nREVIEW STATUS")
    for key, n in sorted(counts.items()):
        print(f"{key}: {n}")

    print("\nCLASH ORIGIN")
    for key, n in sorted(provenance.items()):
        print(f"{key}: {n}")

    print("\nALL REVIEW PEPTIDES")
    for row in report:
        if row["review_status"] == "PENDING_FULL_CHEMISTRY_QC":
            continue

        print(
            f"{row['task_id']:4d} "
            f"{row['peptide_id']:18s} "
            f"{row['review_status']:22s} "
            f"{row['clash_origin_class']}"
        )

    assert counts["STRUCTURE_REVIEW"] == 38
    assert counts["CONTACT_REVIEW"] == 41
    assert counts["TERMINAL_OXT_REVIEW"] == 1
    assert counts["PENDING_FULL_CHEMISTRY_QC"] == 942

    if args.write:
        REPORT.parent.mkdir(
            parents=True, exist_ok=True
        )

        checksum = REPORT.with_suffix(".sha256")

        if REPORT.exists() or checksum.exists():
            raise FileExistsError(
                "Report already exists; refusing overwrite"
            )

        with REPORT.open(
            "x", newline="", encoding="utf-8"
        ) as f:
            writer = csv.DictWriter(
                f,
                fieldnames=list(report[0]),
            )
            writer.writeheader()
            writer.writerows(report)

        digest = hashlib.sha256(
            REPORT.read_bytes()
        ).hexdigest()

        checksum.write_text(
            f"{digest}  {REPORT.name}\n"
        )

        print("\nREPORT_WRITTEN:", REPORT)
        print("SHA256:", digest)
    else:
        print("\nPREVIEW_ONLY")

    print("ORIGINAL_FILES_UNCHANGED")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
