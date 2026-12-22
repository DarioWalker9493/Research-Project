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
from openmm.app import PDBFile, Topology

from prepare_amd_linear_recovery_inputs import validate as amd_validate

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

SOURCE = ART / "amd28_xtb_trajectory_candidates_v1.csv"
OUTPUT = ART / "amd28_restart_topology_qc_v2.csv"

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
    """Reconstruct chemically correct AMD topology from raw PDB atom names.

    OpenMM's PDB reader can reinterpret custom HT1/HT2 hydrogens
    as backbone H/H2 and assign incorrect covalent bonds.
    """

    pdb_path = PREP / pid / f"{pid}_pH7.4.pdb"
    xyz_path = PREP / pid / f"{pid}_pH7.4.xyz"
    original_path = ORIGINAL / pid / "input.xyz"

    raw_lines = [
        line for line in pdb_path.read_text().splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]

    pdb = PDBFile(str(pdb_path))
    old_top = pdb.topology
    old_atoms = list(old_top.atoms())
    old_residues = list(old_top.residues())

    if len(raw_lines) != len(old_atoms):
        raise ValueError(
            "Raw PDB / OpenMM atom count mismatch"
        )

    raw_names = [
        line[12:16].strip()
        for line in raw_lines
    ]

    raw_elements = [
        line[76:78].strip().capitalize()
        for line in raw_lines
    ]

    if any(
        not element or element != atom.element.symbol
        for element, atom in zip(raw_elements, old_atoms)
    ):
        raise ValueError(
            "Raw PDB / OpenMM element order mismatch"
        )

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
        aa.get(r.name, "?")
        for r in old_residues
    )

    if sequence != expected_sequence:
        raise ValueError(
            f"Sequence mismatch: {sequence}"
        )

    if len(list(old_top.chains())) != 1:
        raise ValueError("Expected exactly one chain")

    terminal = old_residues[-1]

    def terminal_index(name):
        hits = [
            atom.index
            for atom in terminal.atoms()
            if raw_names[atom.index] == name
        ]

        if len(hits) != 1:
            raise ValueError(
                f"Missing/duplicate raw PDB terminal atom {name}"
            )

        return hits[0]

    c = terminal_index("C")
    o = terminal_index("O")
    n = terminal_index("N")
    nt = terminal_index("NT")
    ht1 = terminal_index("HT1")
    ht2 = terminal_index("HT2")

    if any(
        raw_names[a.index] == "OXT"
        for a in terminal.atoms()
    ):
        raise ValueError(
            "AMD peptide unexpectedly has OXT"
        )

    special_h = {ht1, ht2}

    # Require exact atom identity except for the two known
    # OpenMM terminal-amide hydrogen renamings.
    for atom in old_atoms:
        raw_name = raw_names[atom.index]

        if atom.index in special_h:
            if atom.name not in (
                "H", "H2", "H3", "HT1", "HT2"
            ):
                raise ValueError(
                    f"Unexpected PDB renaming "
                    f"{raw_name}->{atom.name}"
                )

        elif atom.name != raw_name:
            raise ValueError(
                f"Unexpected PDB renaming at "
                f"{atom.index + 1}: "
                f"{raw_name}->{atom.name}"
            )

    previous_edges = {
        tuple(sorted((a.index, b.index)))
        for a, b in old_top.bonds()
    }

    def neighbours(edges, index):
        return {
            j if index == i else i
            for i, j in edges
            if index in (i, j)
        }

    # Only the known misassigned terminal hydrogen bonds
    # may be removed. Other unexpected bonds are rejected.
    for h in special_h:
        attached = neighbours(previous_edges, h)

        if not attached.issubset({n, nt}):
            raise ValueError(
                f"Unexpected terminal H connectivity: "
                f"atom {h + 1} -> {attached}"
            )

    edges = {
        edge for edge in previous_edges
        if not (set(edge) & special_h)
    }

    # Restore correct C-terminal -C(=O)-NH2 connectivity.
    edges.update({
        tuple(sorted((c, nt))),
        tuple(sorted((nt, ht1))),
        tuple(sorted((nt, ht2))),
    })

    if neighbours(edges, nt) != {c, ht1, ht2}:
        raise ValueError(
            "C-terminal NT valence incorrect"
        )

    if any(
        neighbours(edges, h) != {nt}
        for h in special_h
    ):
        raise ValueError(
            "Amide hydrogen connectivity incorrect"
        )

    if nt in neighbours(edges, n):
        raise ValueError(
            "Unexpected backbone N-to-NT bond"
        )

    if o not in neighbours(edges, c):
        raise ValueError(
            "Missing terminal carbonyl bond"
        )

    # Build a NEW, correctly bonded topology without
    # changing atom order, atom identities or coordinates.
    new_top = Topology()
    translated = {}

    for chain in old_top.chains():
        new_chain = new_top.addChain(chain.id)

        for residue in chain.residues():
            new_res = new_top.addResidue(
                residue.name,
                new_chain,
                id=residue.id,
                insertionCode=residue.insertionCode,
            )

            for atom in residue.atoms():
                new_atom = new_top.addAtom(
                    raw_names[atom.index],
                    atom.element,
                    new_res,
                    id=atom.id,
                )

                if new_atom.index != atom.index:
                    raise ValueError(
                        "Atom order changed"
                    )

                translated[atom.index] = new_atom

    for i, j in sorted(edges):
        new_top.addBond(
            translated[i],
            translated[j],
        )

    # Verify saved atom-indexed geometries still correspond
    # to the exact original xTB input.
    elements, x0 = read_xyz(original_path)
    prep_elements, xprep = read_xyz(xyz_path)

    expected_elements = [
        atom.element.symbol
        for atom in new_top.atoms()
    ]

    if (
        elements != expected_elements
        or prep_elements != expected_elements
    ):
        raise ValueError(
            "Original/prepared/topology atom order mismatch"
        )

    pdb_x = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    if (
        np.linalg.norm(
            x0 - xprep, axis=1
        ).max() > 0.025
        or np.linalg.norm(
            pdb_x - xprep, axis=1
        ).max() > 0.025
    ):
        raise ValueError(
            "Prepared PDB/XYZ differs from original "
            "xTB geometry"
        )

    # Independently check all inter-residue peptide bonds.
    for left, right in zip(
        old_residues[:-1],
        old_residues[1:],
    ):
        cs = [
            a.index for a in left.atoms()
            if raw_names[a.index] == "C"
        ]

        ns = [
            a.index for a in right.atoms()
            if raw_names[a.index] == "N"
        ]

        if len(cs) != 1 or len(ns) != 1:
            raise ValueError(
                "Unexpected peptide backbone atom names"
            )

        if ns[0] not in neighbours(edges, cs[0]):
            raise ValueError(
                "Missing inter-residue C-N bond"
            )

    return new_top, elements, x0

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
