#!/usr/bin/env python3
"""Export exact reference bonds for exotic xTB graph candidates."""

import csv
import json
import sys
import hashlib

from pathlib import Path
from collections import Counter

import numpy as np
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[3]

DATA = ROOT / "dataset/xtb"

QC_SCRIPTS = (
    ROOT / "src/qm/xTB_DFT_production/scripts"
)

sys.path.insert(0, str(QC_SCRIPTS))

import audit_exotic41_xtb_final_v1 as qc

OUT = (
    ROOT / "artifacts/gnn/xtb_all_atom/"
    "exotic_reference_bonds_v1"
)


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def edge(i, j):
    return tuple(sorted((int(i), int(j))))


def compare(row, tasks, reports):

    pid = row["peptide_id"]
    folder = DATA / "outputs" / pid

    matches = [
        r for r in reports
        if r["peptide_id"].upper() == pid
        and r["optimized_sha256"] == row["geometry_sha256"]
    ]

    need(len(matches) == 1, "Ambiguous QC report")

    report = matches[0]

    need(
        report["status"] == "CHEMISTRY_QC_PASS"
        and int(report["issue_count"]) == 0,
        "Independent chemistry QC missing"
    )

    need(
        report["source"] in ("original", "oxt_recovery"),
        "Unexpected exotic recovery type"
    )

    task = dict(tasks[report["task_id"]])

    need(
        task["peptide_id"].upper() == pid,
        "Original task ID mismatch"
    )

    parent = ROOT / task["input_xyz"]

    need(parent.is_file(), f"Missing original input: {parent}")

    need(
        sha(parent) == task["input_sha256"],
        "Original task checksum mismatch"
    )

    parent_pdb = parent.with_suffix(".pdb")
    metadata_path = parent.parent / "metadata.json"

    need(parent_pdb.is_file(), f"Missing PDB: {parent_pdb}")
    need(metadata_path.is_file(), "Missing reference metadata")

    metadata = json.loads(metadata_path.read_text())

    original_path = (
        DATA / "topology" / pid / "reference.xyz"
    )

    final_path = DATA / row["dataset_geometry"]

    need(
        sha(original_path)
        == report["input_sha256"]
        == row["reference_xyz_sha256"],
        "Selected input provenance mismatch"
    )

    need(
        sha(final_path)
        == report["optimized_sha256"]
        == row["geometry_sha256"],
        "Final geometry provenance mismatch"
    )

    elements, original = qc.read_xyz(original_path)
    final_elements, final = qc.read_xyz(final_path)
    parent_elements, parent_coords = qc.read_xyz(parent)

    need(
        elements == final_elements == parent_elements,
        "Atom order mismatch"
    )

    if report["source"] == "oxt_recovery":

        need(
            pid == "DBAASPS_21386",
            "Unexpected OXT recovery"
        )

        task["reference_input_xyz"] = task["input_xyz"]
        task["input_xyz"] = report["input_xyz"]

    else:

        need(
            sha(parent) == sha(original_path),
            "Original input differs from selected input"
        )

    pdb_index, pdb_elements, pdb_names = qc.read_pdb(
        parent_pdb
    )

    need(pdb_elements == elements, "PDB element mismatch")

    reference, overrides, positional, family = qc.reference(
        task, metadata
    )

    need(
        family == report["reference_family"],
        "Reference family mismatch"
    )

    mapping = qc.mapped_heavy(
        reference,
        overrides,
        positional,
        pdb_index,
        elements,
        original,
        pdb_names,
        family,
        report["variant"],
        task["sequence"]
    )

    # Exact independent heavy-atom reference topology.

    expected = {
        edge(
            mapping[b.GetBeginAtomIdx()],
            mapping[b.GetEndAtomIdx()]
        )
        for b in reference.GetBonds()
    }

    need(
        len(expected) == int(report["expected_heavy_bonds"]),
        "Independent reference bond count mismatch"
    )

    heavy_count = len(expected)

    # Reuse the hydrogen anchoring rule from the
    # original independent chemistry QC.

    heavy = [
        i for i, e in enumerate(elements)
        if e != "H"
    ]

    for i, element in enumerate(elements):

        if element != "H":
            continue

        distances = np.linalg.norm(
            original[heavy] - original[i],
            axis=1
        )

        j = int(np.argmin(distances))

        need(
            0.65 <= distances[j] <= 1.38,
            "Original hydrogen anchor invalid"
        )

        expected.add(edge(i, heavy[j]))

    # Compare with the exact MOL file used on UBELIX.

    mol_files = list(folder.rglob("xtbtopo.mol"))

    need(len(mol_files) == 1, "Ambiguous MOL file")

    mol_path = mol_files[0]

    mol = Chem.MolFromMolFile(
        str(mol_path),
        removeHs=False,
        sanitize=False
    )

    need(mol is not None, "Invalid MOL")

    need(
        [a.GetSymbol() for a in mol.GetAtoms()] == elements,
        "MOL atom order mismatch"
    )

    positions = mol.GetConformer().GetPositions()

    need(
        min(
            np.linalg.norm(
                positions - original, axis=1
            ).max(),
            np.linalg.norm(
                positions - final, axis=1
            ).max()
        ) <= 0.02,
        "MOL coordinate mapping mismatch"
    )

    observed = {
        edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        for b in mol.GetBonds()
    }

    missing = sorted(expected - observed)
    extra = sorted(observed - expected)

    status = (
        "EXACT_MATCH"
        if not missing and not extra
        else "TOPOLOGY_DIFFERENCE"
    )

    return {
        "peptide_id": pid,
        "status": status,
        "reference_family": family,
        "atom_count": len(elements),
        "heavy_bond_count": heavy_count,
        "reference_bond_count": len(expected),
        "mol_bond_count": len(observed),
        "missing_bonds": missing,
        "extra_bonds": extra,
        "bonds": sorted(expected),
        "elements": elements,
        "index_base": 0,
        "geometry_sha256": sha(final_path),
        "reference_xyz_sha256": sha(original_path),
        "original_pdb_sha256": sha(parent_pdb),
        "original_metadata_sha256": sha(metadata_path),
        "mol_sha256": sha(mol_path),
        "source_qc": report["source"],
    }


def main():

    rows = table(DATA / "manifest.csv")

    need(len(rows) == 8982, "Wrong xTB release")

    audit_path = (
        DATA / "qc/production_evidence/"
        "exotic41_xtb_final_qc_v1.csv"
    )

    reports = table(audit_path)

    tasks = {
        r["task_id"]: r
        for r in qc.verified_csv(qc.MANIFEST, 36)
    }

    candidates = []

    for row in rows:

        pid = row["peptide_id"]

        if (
            DATA / "topology" / pid / "reference.pdb"
        ).is_file():
            continue

        if list(
            (DATA / "outputs" / pid).rglob("reference.sdf")
        ):
            continue

        candidates.append(row)

    need(len(candidates) == 32, "Expected 32 MOL candidates")

    print("===== EXACT EXOTIC TOPOLOGY AUDIT =====")
    print("Candidates:", len(candidates))

    OUT.mkdir(parents=True, exist_ok=False)

    results = []
    errors = []

    for row in candidates:

        pid = row["peptide_id"]

        try:

            need(
                sha(audit_path)
                == row["previous_qc_report_sha256"],
                "Frozen independent QC report mismatch"
            )

            result = compare(row, tasks, reports)

            results.append(result)

            print(
                pid,
                result["status"],
                f"atoms={result['atom_count']}",
                f"bonds={result['reference_bond_count']}",
                f"missing={len(result['missing_bonds'])}",
                f"extra={len(result['extra_bonds'])}",
                flush=True
            )

        except Exception as exc:

            reason = f"{type(exc).__name__}: {exc}"

            errors.append({
                "peptide_id": pid,
                "status": "REVIEW",
                "reason": reason
            })

            print(pid, "REVIEW", reason, flush=True)

    counts = Counter(r["status"] for r in results)
    counts["REVIEW"] = len(errors)

    summary = {
        "dataset_version": "v1",
        "manifest_sha256": sha(DATA / "manifest.csv"),
        "independent_qc_sha256": sha(audit_path),
        "candidate_count": len(candidates),
        "reference_topologies_exported": len(results),
        "counts": dict(counts),
        "all_exact_match": counts["EXACT_MATCH"] == 32,
        "dataset_modified": False,
        "xtb_rerun": False,
    }

    for name, data in [
        ("reference_bonds.json", results),
        ("errors.json", errors),
        ("summary.json", summary)
    ]:

        (OUT / name).write_text(
            json.dumps(data, indent=2) + "\n"
        )

    with (OUT / "SHA256SUMS").open("x") as f:

        for name in [
            "reference_bonds.json",
            "errors.json",
            "summary.json"
        ]:

            f.write(f"{sha(OUT / name)}  {name}\n")

    print(json.dumps(summary, indent=2))

    if errors or counts["TOPOLOGY_DIFFERENCE"]:
        raise RuntimeError("Topology audit requires review")

    print("ALL_32_EXOTIC_TOPOLOGIES_EXACT_MATCH")


if __name__ == "__main__":
    main()
