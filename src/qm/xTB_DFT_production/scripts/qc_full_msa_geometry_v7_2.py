#!/usr/bin/env python3
"""Full-MSA v7.2 geometry QC using explicit saved topology."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_full_msa_xtb_gfn2_v1 as base

FIRE = {
    "fullmsa_0133": "21902071_1",
    "fullmsa_0142": "21902071_4",
    "fullmsa_0460": "21902071_7",
}


def need(ok, message):
    if not ok:
        raise ValueError(message)


def xyz(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0])
    need(n > 0 and len(lines) == n + 2, f"XYZ length: {path}")

    entries = [line.split() for line in lines[2:]]
    need(all(len(e) == 4 for e in entries), f"XYZ fields: {path}")

    elements = [e[0] for e in entries]
    coords = np.asarray(
        [[float(v) for v in e[1:]] for e in entries]
    )
    need(np.isfinite(coords).all(), f"Nonfinite XYZ: {path}")
    return elements, coords


def signed_volume(coords, residue):
    atoms = {
        a.name: coords[a.index]
        for a in residue.atoms()
    }
    if not all(k in atoms for k in ("CA", "N", "C", "CB")):
        return None

    ca = atoms["CA"]
    return float(np.linalg.det(np.stack([
        atoms["N"] - ca,
        atoms["C"] - ca,
        atoms["CB"] - ca,
    ])))



def reference_bonds(row, original, pdbpath, pdb, atoms, elements):
    folder = original.parent
    topology_path = folder / "topology.json"
    metadata_path = folder / "metadata.json"

    modified = (
        row["n_terminus"] != "NONE"
        or row["c_terminus"] != "NONE"
    )

    if not topology_path.is_file():
        need(
            not modified,
            "Modified peptide requires explicit topology.json",
        )
        print("TOPOLOGY_SOURCE: PDB_UNMODIFIED", flush=True)
        return list(pdb.topology.bonds())

    need(metadata_path.is_file(), "Missing topology metadata")
    meta = json.loads(metadata_path.read_text())

    for path, key in [
        (original, "input_xyz_sha256"),
        (pdbpath, "input_pdb_sha256"),
        (topology_path, "topology_sha256"),
    ]:
        need(
            base.sha(path) == meta.get(key),
            f"Topology provenance mismatch: {path}",
        )

    saved = json.loads(topology_path.read_text())
    ref_atoms = saved["atoms"]
    n = len(atoms)

    need(len(ref_atoms) == n, "Topology atom count mismatch")
    need(
        [a["index"] for a in ref_atoms] == list(range(n)),
        "Invalid topology atom indices",
    )
    need(
        [a["element"] for a in ref_atoms] == elements,
        "Explicit topology element order mismatch",
    )
    need(
        [a["residue_index"] for a in ref_atoms]
        == [a.residue.index for a in atoms],
        "Residue order mismatch",
    )

    # Compare raw PDB names, not names normalized by OpenMM.
    pdb_lines = [
        line for line in pdbpath.read_text().splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]

    need(len(pdb_lines) == n, "Raw PDB atom count mismatch")
    need(
        [line[12:16].strip() for line in pdb_lines]
        == [a["name"] for a in ref_atoms],
        "Raw PDB atom identity mismatch",
    )

    edges = set()
    adj = [set() for _ in range(n)]

    for bond in saved["bonds"]:
        i = bond["atom1_index"]
        j = bond["atom2_index"]

        need(
            0 <= i < n and 0 <= j < n and i != j,
            "Invalid explicit bond indices",
        )

        edge = tuple(sorted((i, j)))
        need(edge not in edges, "Duplicate explicit bond")

        edges.add(edge)
        adj[i].add(j)
        adj[j].add(i)

    need(all(adj), "Disconnected atom in reference topology")

    need(
        all(
            len(adj[i]) == 1
            for i, e in enumerate(elements)
            if e == "H"
        ),
        "Reference hydrogen valence mismatch",
    )

    if row["c_terminus"] == "AMD":
        last = max(a["residue_index"] for a in ref_atoms)

        names = {
            a["name"]: a["index"]
            for a in ref_atoms
            if a["residue_index"] == last
        }

        need(
            all(k in names for k in ("C", "NT", "HT1", "HT2")),
            "Explicit amide atoms missing",
        )
        need("OXT" not in names, "Unexpected amide OXT")

        need(
            adj[names["NT"]] == {
                names["C"], names["HT1"], names["HT2"]
            },
            "Explicit amide connectivity mismatch",
        )

    pdb_edges = {
        tuple(sorted((a.index, b.index)))
        for a, b in pdb.topology.bonds()
    }

    print(
        "TOPOLOGY_SOURCE: EXPLICIT_JSON",
        f"bonds={len(edges)}",
        f"pdb_extra={len(pdb_edges - edges)}",
        f"pdb_missing={len(edges - pdb_edges)}",
        f"sha256={base.sha(topology_path)}",
        flush=True,
    )

    return [(atoms[i], atoms[j]) for i, j in sorted(edges)]


def validate(case, target):
    rows = base.read_manifest()
    matches = [
        r for r in rows if r["xtb_case_id"] == case
    ]
    need(len(matches) == 1, f"Unknown case: {case}")
    row = matches[0]

    need(
        row["input_qc_status"] == "INDEPENDENT_QC_VALIDATED",
        "Original structure QC not validated",
    )

    original, elements = base.verify_case(row)
    pdbpath = base.file_under_root(
        row["pdb"], row["pdb_sha256"]
    )

    pdb = PDBFile(str(pdbpath))
    atoms = list(pdb.topology.atoms())

    need(
        [a.element.symbol for a in atoms] == elements,
        "PDB/XYZ atom order mismatch",
    )

    original_elements, old = xyz(original)
    need(original_elements == elements, "Original XYZ mismatch")

    pdbcoords = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom), float
    )
    need(
        np.max(np.linalg.norm(pdbcoords - old, axis=1)) < 0.003,
        "Original PDB/XYZ coordinates differ",
    )

    target = Path(target)
    need(target.is_file(), f"Missing geometry: {target}")

    new_elements, new = xyz(target)
    need(new_elements == elements, "Atom identity/order changed")
    need(len(new) == int(row["atom_count"]), "Atom count changed")

    adjacency = [set() for _ in atoms]
    disulfides = set()
    max_bond_delta = 0.0

    bonds = reference_bonds(
        row, original, pdbpath, pdb, atoms, elements
    )

    for a, b in bonds:
        i, j = a.index, b.index
        adjacency[i].add(j)
        adjacency[j].add(i)

        if (
            a.name == b.name == "SG"
            and a.element.symbol == b.element.symbol == "S"
        ):
            disulfides.add(tuple(sorted((
                a.residue.index + 1,
                b.residue.index + 1,
            ))))

        d = float(np.linalg.norm(new[i] - new[j]))
        d0 = float(np.linalg.norm(old[i] - old[j]))
        max_bond_delta = max(max_bond_delta, abs(d - d0))

        pair = {elements[i], elements[j]}
        if "H" in pair:
            low, high = 0.65, 1.45
        elif pair == {"S"}:
            low, high = 1.70, 2.50
        else:
            low, high = 0.85, 2.25

        need(
            low <= d <= high,
            f"Covalent bond {i}-{j} "
            f"{a.name}-{b.name}: {d:.3f} A",
        )

    need(
        len(disulfides) == int(row["disulfide_count"]),
        "Disulfide topology count mismatch",
    )

    stereo_checked = 0
    for residue in pdb.topology.residues():
        before = signed_volume(old, residue)
        after = signed_volume(new, residue)

        if before is None:
            continue

        need(
            after is not None
            and abs(before) > 0.20
            and abs(after) > 0.20
            and before * after > 0,
            f"C-alpha chirality inverted/degenerate: "
            f"residue {residue.index + 1}",
        )
        stereo_checked += 1

    need(stereo_checked > 0, "No C-alpha stereocenters checked")

    heavy = [
        a.index for a in atoms
        if a.element.symbol != "H"
    ]

    minimum = float("inf")
    severe = []

    for pos, i in enumerate(heavy):
        excluded = set(adjacency[i]) | {i}
        for j in adjacency[i]:
            excluded.update(adjacency[j])

        for j in heavy[pos + 1:]:
            if j in excluded:
                continue

            d = float(np.linalg.norm(new[i] - new[j]))
            minimum = min(minimum, d)

            if d < 1.65:
                severe.append((i, j, round(d, 4)))

    need(
        not severe,
        f"Severe nonbonded heavy contacts: "
        f"{len(severe)}; examples={severe[:5]}",
    )

    print(
        f"QC_PASS case={case} "
        f"peptide={row['peptide_id']} "
        f"atoms={len(atoms)} "
        f"SS={len(disulfides)} "
        f"CA={stereo_checked} "
        f"min_nonbonded_heavy={minimum:.3f}A "
        f"max_bond_delta={max_bond_delta:.3f}A "
        f"xyz_sha256={base.sha(target)} "
        "FINAL_INDEPENDENT_QC_STILL_REQUIRED",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--all-fire", action="store_true")
    parser.add_argument("--case")
    parser.add_argument("--xyz", type=Path)
    args = parser.parse_args()

    if args.all_fire:
        need(
            args.case is None and args.xyz is None,
            "--all-fire is exclusive",
        )
        selected = []

        for case, job in FIRE.items():
            folder = (
                base.ROOT
                / "data/qm/full_msa/orca_native/gfnff_pilot_v7_1_1"
                / case / "B_fire_alpb" / f"job_{job}"
            )
            need(
                (folder / "pilot_status.txt").read_text().strip()
                == "GFNFF_TECHNICAL_PASS_QC_PENDING",
                f"FIRE pilot not passed: {case}",
            )
            selected.append((case, folder / "xtbopt.xyz"))
    else:
        need(
            args.case is not None and args.xyz is not None,
            "Provide --case and --xyz",
        )
        selected = [(args.case, args.xyz)]

    for case, target in selected:
        validate(case, target)

    print(
        f"ALL_PILOT_GEOMETRIES_PASS count={len(selected)} "
        "NO_FILES_MODIFIED"
    )


if __name__ == "__main__":
    main()
