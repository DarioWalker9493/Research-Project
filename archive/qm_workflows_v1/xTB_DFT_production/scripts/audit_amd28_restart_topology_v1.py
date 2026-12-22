#!/usr/bin/env python3
"""Independent topology/geometry audit for 56 AMD SCC restart XYZ files.

Read-only on input structures. Writes only a new audit CSV.
PASS means suitable as an xTB restart, NOT final QM convergence.
"""

import csv
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile

from prepare_amd_linear_recovery_inputs import validate as amd_validate

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

SOURCE = ART / "amd28_xtb_trajectory_candidates_v1.csv"
OUTPUT = ART / "amd28_restart_topology_qc_v1.csv"

EXPECTED_SHA = (
    "48ad539dab050ce4808b21ebb695fc1e5f38a86b899e5cbb70052d7ec022d8f7"
)

PREP = ROOT / "data/qm/msa_free/prepared"
ORIGINAL = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_xyz(path):
    with path.open(encoding="utf-8") as f:
        n = int(f.readline().strip())
        if n <= 0:
            raise ValueError("Invalid XYZ atom count")
        f.readline()

        elements = []
        coordinates = []

        for _ in range(n):
            parts = f.readline().split()
            if len(parts) != 4:
                raise ValueError(f"Malformed XYZ: {path}")
            elements.append(parts[0].capitalize())
            coordinates.append([float(v) for v in parts[1:]])

        if f.read().strip():
            raise ValueError(f"Extra XYZ content: {path}")

    x = np.asarray(coordinates, dtype=float)

    if not np.isfinite(x).all():
        raise ValueError(f"Nonfinite XYZ coordinates: {path}")

    return elements, x


def build_topology(pid, expected_sequence):
    """Recover atom-indexed topology from the saved amidated PDB."""

    pdb_path = PREP / pid / f"{pid}_pH7.4.pdb"
    xyz_path = PREP / pid / f"{pid}_pH7.4.xyz"
    original_path = ORIGINAL / pid / "input.xyz"

    pdb = PDBFile(str(pdb_path))
    top = pdb.topology

    atoms = list(top.atoms())
    residues = list(top.residues())

    aa = {
        "ALA": "A", "ARG": "R", "ASN": "N",
        "ASP": "D", "CYS": "C", "GLN": "Q",
        "GLU": "E", "GLY": "G", "HIS": "H",
        "ILE": "I", "LEU": "L", "LYS": "K",
        "MET": "M", "PHE": "F", "PRO": "P",
        "SER": "S", "THR": "T", "TRP": "W",
        "TYR": "Y", "VAL": "V",
    }

    sequence = "".join(
        aa.get(r.name, "?") for r in residues
    )

    if sequence != expected_sequence:
        raise ValueError(
            f"Sequence mismatch: {sequence}"
        )

    if len(list(top.chains())) != 1:
        raise ValueError("Expected one peptide chain")

    names = {}

    for name in ("C", "O", "NT", "HT1", "HT2"):
        matches = [
            a for a in residues[-1].atoms()
            if a.name == name
        ]
        if len(matches) != 1:
            raise ValueError(
                f"Missing/duplicate terminal atom {name}"
            )
        names[name] = matches[0]

    if any(a.name == "OXT" for a in residues[-1].atoms()):
        raise ValueError("AMD peptide unexpectedly has OXT")

    elements, x0 = read_xyz(original_path)
    prep_elements, xprep = read_xyz(xyz_path)

    expected_elements = [
        a.element.symbol for a in atoms
    ]

    if (
        elements != expected_elements
        or prep_elements != expected_elements
    ):
        raise ValueError(
            "PDB/prepared/original XYZ atom order mismatch"
        )

    pdb_x = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    if (
        np.linalg.norm(x0 - xprep, axis=1).max() > 0.025
        or np.linalg.norm(pdb_x - xprep, axis=1).max() > 0.025
    ):
        raise ValueError(
            "Saved prepared PDB/XYZ differs from "
            "original xTB atom-indexed geometry"
        )

    # PDB readers can omit bonds for custom terminal atom names.
    # Explicitly restore precisely the expected AMD bonds.
    bonds = {
        tuple(sorted((a.index, b.index)))
        for a, b in top.bonds()
    }

    for a, b in (
        (names["C"], names["NT"]),
        (names["NT"], names["HT1"]),
        (names["NT"], names["HT2"]),
    ):
        key = tuple(sorted((a.index, b.index)))

        if key not in bonds:
            top.addBond(a, b)
            bonds.add(key)

    adjacency = {
        a.index: set() for a in atoms
    }

    for a, b in top.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    if any(len(neighbours) == 0 for neighbours in adjacency.values()):
        raise ValueError(
            "Isolated atom in reconstructed topology"
        )

    if adjacency[names["NT"].index] != {
        names["C"].index,
        names["HT1"].index,
        names["HT2"].index,
    }:
        raise ValueError("Incorrect terminal amide bonding")

    # Every adjacent amino-acid pair must have a peptide C-N bond.
    for left, right in zip(residues[:-1], residues[1:]):
        cs = [a for a in left.atoms() if a.name == "C"]
        ns = [a for a in right.atoms() if a.name == "N"]

        if (
            len(cs) != 1
            or len(ns) != 1
            or ns[0].index not in adjacency[cs[0].index]
        ):
            raise ValueError(
                "Missing standard inter-residue peptide bond"
            )

    return top, elements, x0


def check_candidate(top, elements, x0, coords, length):
    # Reuse the already tested AMD-specific terminal geometry checks.
    metrics = amd_validate(
        top,
        unit.Quantity(coords, unit.angstrom),
        elements,
        length,
    )

    max_bond_change = 0.0
    max_bond_length = 0.0

    for a, b in top.bonds():
        i, j = a.index, b.index

        d0 = float(np.linalg.norm(x0[i] - x0[j]))
        d1 = float(np.linalg.norm(coords[i] - coords[j]))

        max_bond_change = max(
            max_bond_change, abs(d1 - d0)
        )
        max_bond_length = max(max_bond_length, d1)

        if "H" in (a.element.symbol, b.element.symbol):
            lower, upper = 0.68, 1.35
        else:
            lower, upper = 0.92, 1.95

        if not lower <= d1 <= upper:
            raise ValueError(
                f"Broken bond {i+1}-{j+1}: {d1:.3f} Å"
            )

    if max_bond_change > 0.45:
        raise ValueError(
            "Excessive maximum bonded-distance change: "
            f"{max_bond_change:.3f} Å"
        )

    metrics.update({
        "max_bond_change_angstrom":
            f"{max_bond_change:.5f}",
        "max_bond_length_angstrom":
            f"{max_bond_length:.5f}",
    })

    return metrics


def main():
    if OUTPUT.exists():
        raise FileExistsError(
            f"Refusing to overwrite: {OUTPUT}"
        )

    if sha(SOURCE) != EXPECTED_SHA:
        raise ValueError("Candidate manifest checksum mismatch")

    with SOURCE.open(newline="", encoding="utf-8") as f:
        candidates = list(csv.DictReader(f))

    groups = defaultdict(list)

    for row in candidates:
        groups[row["peptide_id"]].append(row)

    if (
        len(groups) != 28
        or len(candidates) != 56
        or any(len(rows) != 2 for rows in groups.values())
    ):
        raise ValueError("Unexpected AMD28 candidate cohort")

    results = []

    print("===== AMD28 FULL TOPOLOGY QC =====", flush=True)

    for pid, rows in sorted(groups.items()):
        # Original AMD cohort metadata was already validated
        # in the trajectory extraction step.
        expected_length = len(
            next(
                r["sequence"]
                for r in __import__("csv").DictReader(
                    (
                        ROOT
                        / "artifacts/qm_xtb_recovery_20261009"
                        / "msa_free_remaining_recovery_v1.csv"
                    ).open()
                )
                if r["peptide_id"] == pid
            )
        )

        try:
            top, elements, x0 = build_topology(
                pid,
                next(
                    r["sequence"]
                    for r in csv.DictReader(
                        (
                            ROOT
                            / "artifacts/qm_xtb_recovery_20261009"
                            / "msa_free_remaining_recovery_v1.csv"
                        ).open()
                    )
                    if r["peptide_id"] == pid
                ),
            )
            topology_error = ""
        except Exception as exc:
            top = elements = x0 = None
            topology_error = str(exc)

        for row in rows:
            candidate = row["candidate"]

            result = {
                "peptide_id": pid,
                "candidate": candidate,
                "source_sha256": row["source_sha256"],
                "candidate_sha256": row["candidate_sha256"],
                "status": "REVIEW",
                "reason": "",
                "max_bond_change_angstrom": "",
                "amide_c_n_angstrom": "",
                "amide_n_h1_angstrom": "",
                "amide_n_h2_angstrom": "",
                "terminal_nc_angstrom": "",
            }

            try:
                if topology_error:
                    raise ValueError(topology_error)

                candidate_path = Path(row["candidate_xyz"])
                original_path = ORIGINAL / pid / "input.xyz"

                if (
                    sha(candidate_path) != row["candidate_sha256"]
                    or sha(original_path) != row["source_sha256"]
                    or int(row["natoms"]) != len(elements)
                ):
                    raise ValueError(
                        "Restart provenance or atom-count mismatch"
                    )

                candidate_elements, coords = read_xyz(
                    candidate_path
                )

                if candidate_elements != elements:
                    raise ValueError(
                        "Candidate atom ordering differs"
                    )

                metrics = check_candidate(
                    top,
                    elements,
                    x0,
                    coords,
                    expected_length,
                )

                result.update({
                    "status": "PASS",
                    "max_bond_change_angstrom":
                        metrics["max_bond_change_angstrom"],
                    "amide_c_n_angstrom":
                        metrics["amide_c_n_angstrom"],
                    "amide_n_h1_angstrom":
                        metrics["amide_n_h1_angstrom"],
                    "amide_n_h2_angstrom":
                        metrics["amide_n_h2_angstrom"],
                    "terminal_nc_angstrom":
                        metrics["terminal_nc_angstrom"],
                })

            except Exception as exc:
                result["reason"] = str(exc)

            results.append(result)

            print(
                f"{pid:21s} {candidate:12s} "
                f"{result['status']:6s} "
                f"{result['reason'][:90]}",
                flush=True,
            )

    with OUTPUT.open(
        "x", newline="", encoding="utf-8"
    ) as f:
        writer = csv.DictWriter(
            f, fieldnames=list(results[0]),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(results)

    counts = Counter(r["status"] for r in results)

    passed_peptides = {
        r["peptide_id"]
        for r in results
        if r["status"] == "PASS"
    }

    print("\n===== SUMMARY =====")
    print("Peptides:", len(groups))
    print("Candidates PASS:", counts["PASS"])
    print("Candidates REVIEW:", counts["REVIEW"])
    print("Peptides with >=1 PASS:", len(passed_peptides))
    print("CSV:", OUTPUT)
    print("SHA256:", sha(OUTPUT))

    if len(passed_peptides) == 28:
        print("AMD28 RESTART TOPOLOGY AUDIT PASS")
    else:
        print("AMD28 RESTART TOPOLOGY AUDIT REQUIRES REVIEW")


if __name__ == "__main__":
    main()
