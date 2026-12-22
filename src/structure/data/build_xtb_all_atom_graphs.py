#!/usr/bin/env python3
"""Build atom-level graphs from the frozen xTB dataset v1."""

import argparse
import csv
import hashlib
import json
import re

from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from openmm import unit
from openmm.app import PDBFile
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "dataset/xtb"
OUT = ROOT / "artifacts/gnn/xtb_all_atom"

PERIODIC = Chem.GetPeriodicTable()


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def xyz(path):
    lines = path.read_text().splitlines()
    n = int(lines[0])
    rows = [x.split() for x in lines[2:] if x.strip()]

    need(len(rows) == n, "XYZ atom count mismatch")

    elements = [r[0].capitalize() for r in rows]
    coords = np.array(
        [[float(v) for v in r[1:4]] for r in rows],
        dtype=np.float64
    )

    need(np.isfinite(coords).all(), "Invalid XYZ coordinates")

    return elements, coords


def edge(i, j):
    return tuple(sorted((int(i), int(j))))


def neighbours(edges, i):
    return {
        b if a == i else a
        for a, b in edges
        if i in (a, b)
    }


def pdb_topology(row, folder, elements, original):

    path = folder / "reference.pdb"

    need(
        sha(path) == row["reference_pdb_sha256"],
        "Reference PDB checksum mismatch"
    )

    pdb = PDBFile(str(path))
    atoms = list(pdb.topology.atoms())
    residues = list(pdb.topology.residues())

    raw = [
        line for line in path.read_text().splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]

    names = [line[12:16].strip() for line in raw]

    need(len(atoms) == len(raw) == len(elements),
         "PDB atom count mismatch")

    need(
        [a.element.symbol for a in atoms] == elements,
        "PDB atom order mismatch"
    )

    pdb_xyz = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom)
    )

    need(
        np.linalg.norm(pdb_xyz - original, axis=1).max() <= 0.05,
        "PDB/XYZ coordinate mapping mismatch"
    )

    source = row["topology_source"]

    edges = {
        edge(a.index, b.index)
        for a, b in pdb.topology.bonds()
    }

    def find(residue, name, required=True):

        hits = [
            a.index for a in residue.atoms()
            if names[a.index] == name
        ]

        need(
            len(hits) <= 1 and (hits or not required),
            f"Missing/duplicate atom: {name}"
        )

        return hits[0] if hits else None

    if source == "EXPLICIT_TOPOLOGY_JSON":

        path = folder / "reference_topology.json"

        need(
            sha(path) == row["topology_json_sha256"],
            "Topology JSON checksum mismatch"
        )

        data = json.loads(path.read_text())

        need(
            [a["index"] for a in data["atoms"]]
            == list(range(len(elements))),
            "JSON atom indexing mismatch"
        )

        need(
            [a["element"] for a in data["atoms"]] == elements,
            "JSON element mismatch"
        )

        need(
            [a["name"] for a in data["atoms"]] == names,
            "JSON atom name mismatch"
        )

        need(
            [a["residue_index"] for a in data["atoms"]]
            == [a.residue.index for a in atoms],
            "JSON residue order mismatch"
        )

        edges = {
            edge(b["atom1_index"], b["atom2_index"])
            for b in data["bonds"]
        }

        need(len(edges) == len(data["bonds"]),
             "Duplicate JSON bonds")

    elif source.startswith("CORRECTED_AMD_TOPOLOGY"):

        last = residues[-1]

        c = find(last, "C")
        nt = find(last, "NT")
        h1 = find(last, "HT1")
        h2 = find(last, "HT2")

        special = {h1, h2}

        edges = {
            e for e in edges
            if not set(e) & special
        }

        edges.update({
            edge(c, nt),
            edge(nt, h1),
            edge(nt, h2)
        })

        need(
            neighbours(edges, nt) == {c, h1, h2},
            "Incorrect terminal amide topology"
        )

    elif source.startswith("CORRECTED_CAP_TOPOLOGY"):

        first = residues[0]
        last = residues[-1]

        n = find(first, "N")
        ac = find(first, "AC")
        ao = find(first, "AO")

        modified = {ac, ao}

        new = {
            edge(n, ac),
            edge(ac, ao)
        }

        am = find(first, "AM", False)

        if am is not None:

            modified.add(am)
            new.add(edge(ac, am))

            for name in ("AH1", "AH2", "AH3"):
                h = find(first, name)
                modified.add(h)
                new.add(edge(am, h))

        else:

            carbons = []

            for atom in first.atoms():

                match = re.fullmatch(
                    r"C(\d+)", names[atom.index]
                )

                if match:
                    carbons.append(
                        (int(match.group(1)), atom.index)
                    )

            carbons.sort()

            if not carbons:

                h = find(first, "AFH")
                modified.add(h)
                new.add(edge(ac, h))

            else:

                need(
                    [k for k, _ in carbons]
                    == list(range(1, len(carbons) + 1)),
                    "Noncontiguous acyl chain"
                )

                previous = ac

                for k, carbon in carbons:

                    modified.add(carbon)
                    new.add(edge(previous, carbon))
                    previous = carbon

                    for letter in "ABC":

                        h = find(
                            first, f"H{k}{letter}", False
                        )

                        if h is not None:
                            modified.add(h)
                            new.add(edge(carbon, h))

        hn = find(first, "HN", False)

        if hn is not None:

            need(
                neighbours(edges, hn) == {n},
                "Unexpected cap HN connectivity"
            )

            modified.add(hn)
            new.add(edge(n, hn))

        nt = find(last, "NT", False)

        if nt is not None:

            c = find(last, "C")
            h1 = find(last, "HT1")
            h2 = find(last, "HT2")

            modified.update({nt, h1, h2})

            new.update({
                edge(c, nt),
                edge(nt, h1),
                edge(nt, h2)
            })

        edges = {
            e for e in edges
            if not set(e) & modified
        }

        edges.update(new)

        if nt is not None:
            need(
                neighbours(edges, nt) == {c, h1, h2},
                "Incorrect capped amide topology"
            )

    else:

        need(
            source in {
                "STANDARD_UNMODIFIED_PDB",
                "FULL_MSA_UNMODIFIED_PDB"
            },
            f"Unsupported PDB topology source: {source}"
        )

    # Restore only the previously documented N-H bond.
    match = re.search(
        r"RESTORED_BACKBONE_NH:(\d+)-(\d+)",
        source
    )

    if match:

        i, j = (int(x) - 1 for x in match.groups())

        need(
            {elements[i], elements[j]} == {"N", "H"},
            "Documented N-H atom identity mismatch"
        )

        need(
            {names[i], names[j]} == {"N", "H"},
            "Documented N-H atom name mismatch"
        )

        edges.add(edge(i, j))

    need(
        len(edges) == int(row["reference_bond_count"]),
        "Reference bond count mismatch"
    )

    ss = sum(
        names[i] == names[j] == "SG"
        for i, j in edges
    )

    need(
        ss == int(row["disulfide_count"] or 0),
        "Disulfide count mismatch"
    )

    return edges, "REFERENCE_TOPOLOGY"


def load_verified_exotic_references():

    folder = OUT / "exotic_reference_bonds_v1"

    for line in (folder / "SHA256SUMS").read_text().splitlines():

        checksum, name = line.split(maxsplit=1)

        need(
            sha(folder / name.strip()) == checksum,
            f"Independent reference checksum mismatch: {name}"
        )

    summary = json.loads(
        (folder / "summary.json").read_text()
    )

    need(
        summary["manifest_sha256"] == sha(DATA / "manifest.csv"),
        "Independent reference dataset mismatch"
    )

    need(
        summary["independent_qc_sha256"] == sha(
            DATA / "qc/production_evidence/"
            "exotic41_xtb_final_qc_v1.csv"
        ),
        "Independent QC report mismatch"
    )

    need(
        summary["all_exact_match"] is True,
        "Independent topology verification incomplete"
    )

    need(
        summary["counts"].get("EXACT_MATCH", 0) == 32
        and summary["counts"].get("REVIEW", 0) == 0,
        "Unexpected independent reference status"
    )

    records = json.loads(
        (folder / "reference_bonds.json").read_text()
    )

    references = {
        r["peptide_id"]: r for r in records
    }

    need(
        len(records) == len(references) == 32,
        "Independent reference population mismatch"
    )

    return references


def exotic_topology(
    row, elements, original, final, audit, verified
):

    pid = row["peptide_id"]
    folder = DATA / "outputs" / pid

    report = audit[pid.lower()]

    need(
        report["status"] == "CHEMISTRY_QC_PASS",
        "Missing independent exotic QC"
    )

    need(
        report["optimized_sha256"] == row["geometry_sha256"],
        "Exotic geometry provenance mismatch"
    )

    need(
        report["input_sha256"] == row["reference_xyz_sha256"],
        "Exotic input provenance mismatch"
    )

    sdf = list(folder.rglob("reference.sdf"))
    mol = list(folder.rglob("xtbtopo.mol"))

    if sdf:

        need(len(sdf) == 1, "Ambiguous SDF")

        molecule = Chem.SDMolSupplier(
            str(sdf[0]),
            removeHs=False,
            sanitize=False
        )[0]

        status = "REFERENCE_SDF"

    else:

        need(len(mol) == 1, "Ambiguous/missing MOL")

        molecule = Chem.MolFromMolFile(
            str(mol[0]),
            removeHs=False,
            sanitize=False
        )

        status = "MOL_CANDIDATE"

    need(molecule is not None, "Invalid molecular file")

    need(
        [a.GetSymbol() for a in molecule.GetAtoms()]
        == elements,
        "MOL/SDF atom order mismatch"
    )

    positions = molecule.GetConformer().GetPositions()

    d0 = np.linalg.norm(positions - original, axis=1).max()
    d1 = np.linalg.norm(positions - final, axis=1).max()

    if sdf:
        need(d0 <= 0.005, "SDF/Reference XYZ mismatch")
    else:
        need(min(d0, d1) <= 0.02,
             "MOL/XYZ coordinate mapping mismatch")

    edges = {
        edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        for b in molecule.GetBonds()
    }

    heavy_edges = {
        (i, j) for i, j in edges
        if elements[i] != "H" and elements[j] != "H"
    }

    need(
        len(heavy_edges) == int(report["expected_heavy_bonds"]),
        "Exotic heavy-bond count mismatch"
    )

    # WBO is used only for graph integrity screening,
    # not as a model feature.
    files = list(folder.rglob("wbo"))

    need(len(files) == 1, "Ambiguous/missing WBO")

    wbo = {}

    for line in files[0].read_text().splitlines():

        parts = line.split()

        if len(parts) >= 3:

            i, j = int(parts[0]) - 1, int(parts[1]) - 1

            key = edge(i, j)

            wbo[key] = max(
                wbo.get(key, 0.0), float(parts[2])
            )

    need(
        all(wbo.get(e, 0) >= 0.35 for e in heavy_edges),
        "Weak heavy-atom bond"
    )

    for (i, j), value in wbo.items():

        need(
            0 <= i < len(elements)
            and 0 <= j < len(elements),
            "Invalid WBO atom index"
        )

        if (
            elements[i] != "H"
            and elements[j] != "H"
            and value >= 0.75
        ):
            need(
                (i, j) in heavy_edges,
                "Unexpected strong heavy-atom bond"
            )

    heavy = [i for i, e in enumerate(elements) if e != "H"]

    for i, element in enumerate(elements):

        if element != "H":
            continue

        parent = heavy[
            np.argmin(
                np.linalg.norm(original[heavy] - original[i], axis=1)
            )
        ]

        need(
            neighbours(edges, i) == {parent},
            "Hydrogen anchor mismatch"
        )

        need(
            wbo.get(edge(i, parent), 0) >= 0.20,
            "Weak hydrogen bond"
        )

    if status == "MOL_CANDIDATE":

        need(
            pid in verified,
            "Missing independently verified exotic topology"
        )

        ref = verified[pid]

        need(
            ref["status"] == "EXACT_MATCH",
            "Independent reference not released"
        )

        need(
            ref["index_base"] == 0,
            "Unexpected reference index convention"
        )

        need(
            ref["elements"] == elements,
            "Independent reference element order mismatch"
        )

        need(
            ref["geometry_sha256"] == row["geometry_sha256"],
            "Independent reference geometry mismatch"
        )

        need(
            ref["reference_xyz_sha256"]
            == row["reference_xyz_sha256"],
            "Independent input geometry mismatch"
        )

        need(
            ref["mol_sha256"] == sha(mol[0]),
            "Independent MOL checksum mismatch"
        )

        expected = {
            edge(i, j) for i, j in ref["bonds"]
        }

        need(
            len(expected) == ref["reference_bond_count"],
            "Independent reference bond count mismatch"
        )

        need(
            expected == edges,
            "Exact independent connectivity mismatch"
        )

        edges = expected
        status = "INDEPENDENT_REFERENCE"

    return edges, status


def validate_edges(edges, elements, coords):

    n = len(elements)
    degree = np.zeros(n, dtype=np.int32)

    for i, j in edges:

        need(0 <= i < j < n, "Invalid bond indices")

        distance = np.linalg.norm(coords[i] - coords[j])

        if "H" in (elements[i], elements[j]):
            low, high = 0.65, 1.45
        elif elements[i] == elements[j] == "S":
            low, high = 1.70, 2.50
        else:
            low, high = 0.85, 2.25

        need(low <= distance <= high, "Invalid bond distance")

        degree[i] += 1
        degree[j] += 1

    need(np.all(degree > 0), "Disconnected atom")

    need(
        all(degree[i] == 1
            for i, e in enumerate(elements) if e == "H"),
        "Invalid hydrogen connectivity"
    )

    pairs = np.asarray(sorted(edges), dtype=np.int64)

    matrix = coo_matrix(
        (
            np.ones(len(pairs)),
            (pairs[:, 0], pairs[:, 1])
        ),
        shape=(n, n)
    )

    components = connected_components(
        matrix, directed=False, return_labels=False
    )

    need(components == 1, "Disconnected molecular graph")

    return degree


def spatial_edges(coords, bonds, cutoff=5.0, cap=32):

    n = len(coords)

    adjacency = [set() for _ in range(n)]

    for i, j in bonds:
        adjacency[i].add(j)
        adjacency[j].add(i)

    pairs = cKDTree(coords).query_pairs(
        cutoff, output_type="ndarray"
    )

    distances = np.linalg.norm(
        coords[pairs[:, 0]] - coords[pairs[:, 1]],
        axis=1
    )

    counts = np.zeros(n, dtype=np.int32)
    selected = []

    # Symmetric distance-ranked neighbour cap.
    order = np.lexsort(
        (pairs[:, 1], pairs[:, 0], distances)
    )

    for k in order:

        i, j = map(int, pairs[k])

        if j in adjacency[i]:
            continue

        # Exclude 1-3 interactions.
        if adjacency[i] & adjacency[j]:
            continue

        if counts[i] >= cap or counts[j] >= cap:
            continue

        selected.append((i, j))
        counts[i] += 1
        counts[j] += 1

    return selected


def directed(pairs):

    pairs = np.asarray(list(pairs), dtype=np.int32).reshape(-1, 2)

    return np.concatenate(
        (pairs, pairs[:, ::-1]), axis=0
    ).T


def pilot_rows(rows):

    groups = defaultdict(list)
    selected = {}

    for row in rows:

        pid = row["peptide_id"]
        pdb = DATA / "topology" / pid / "reference.pdb"

        if not pdb.is_file():

            # Include all exotic peptides.
            selected[pid] = row

        else:

            group = row["topology_source"].split(";")[0]

            restored = (
                "RESTORED_BACKBONE_NH"
                in row["topology_source"]
            )

            groups[
                (row["cohort"], group, restored)
            ].append(row)

    for group in groups.values():

        group.sort(key=lambda x: int(x["atom_count"]))

        for row in (group[0], group[len(group)//2], group[-1]):

            selected[row["peptide_id"]] = row

    return list(selected.values())


def main():

    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)

    mode.add_argument("--pilot", action="store_true")
    mode.add_argument("--production", action="store_true")
    args = parser.parse_args()

    rows = table(DATA / "manifest.csv")

    need(len(rows) == 8982, "Unexpected release population")

    need(
        len({r["peptide_id"] for r in rows}) == len(rows),
        "Duplicate peptide IDs"
    )

    report = table(
        DATA / "qc/production_evidence/"
        "exotic41_xtb_final_qc_v1.csv"
    )

    audit = {
        r["peptide_id"].lower(): r
        for r in report
        if r["peptide_id"].upper() != "DBAASPS_24572"
    }

    verified = load_verified_exotic_references()

    selected = pilot_rows(rows) if args.pilot else rows

    out = OUT / (
        "graphs_pilot_v2" if args.pilot else "graphs_v1"
    )

    print("MODE:", "pilot" if args.pilot else "production")
    print("SELECTED:", len(selected))
    print("VERIFIED_EXOTIC_REFERENCES:", len(verified))

    out.mkdir(parents=True, exist_ok=False)

    records = []

    for row in selected:

        pid = row["peptide_id"]

        try:

            geometry = DATA / row["dataset_geometry"]
            folder = DATA / "topology" / pid

            need(
                sha(geometry) == row["geometry_sha256"],
                "Geometry checksum mismatch"
            )

            ref = folder / "reference.xyz"

            need(
                sha(ref) == row["reference_xyz_sha256"],
                "Reference XYZ checksum mismatch"
            )

            elements, coords = xyz(geometry)
            ref_elements, original = xyz(ref)

            need(
                elements == ref_elements,
                "Reference atom order mismatch"
            )

            need(
                len(elements) == int(row["atom_count"]),
                "Atom count mismatch"
            )

            if (folder / "reference.pdb").is_file():

                bonds, source = pdb_topology(
                    row, folder, elements, original
                )

            else:

                bonds, source = exotic_topology(
                    row, elements, original, coords,
                    audit, verified
                )

            degree = validate_edges(
                bonds, elements, coords
            )

            contacts = spatial_edges(coords, bonds)

            bond_index = directed(sorted(bonds))
            contact_index = directed(contacts)

            np.savez_compressed(
                out / f"{pid}.npz",
                atomic_number=np.array(
                    [PERIODIC.GetAtomicNumber(e) for e in elements],
                    dtype=np.uint8
                ),
                xyz=coords.astype(np.float32),
                degree=degree.astype(np.uint8),
                bond_edge_index=bond_index,
                spatial_edge_index=contact_index,
                peptide_id=np.array(pid),
                topology_source=np.array(source),
                geometry_sha256=np.array(row["geometry_sha256"])
            )

            status = source

            records.append({
                "peptide_id": pid,
                "status": status,
                "n_atoms": len(elements),
                "n_bonds": len(bonds),
                "n_contacts": len(contacts),
                "graph_sha256": sha(out / f"{pid}.npz"),
                "reason": ""
            })

            print(
                pid, status,
                f"atoms={len(elements)}",
                f"bonds={len(bonds)}",
                f"contacts={len(contacts)}",
                flush=True
            )

        except Exception as exc:

            reason = f"{type(exc).__name__}: {exc}"

            records.append({
                "peptide_id": pid,
                "status": "REVIEW",
                "n_atoms": "",
                "n_bonds": "",
                "n_contacts": "",
                "graph_sha256": "",
                "reason": reason
            })

            print(pid, "REVIEW", reason, flush=True)

    with (out / "audit.csv").open("w", newline="") as f:

        writer = csv.DictWriter(
            f, fieldnames=list(records[0])
        )

        writer.writeheader()
        writer.writerows(records)

    summary = {
        "dataset_version": "v1",
        "release_population": len(rows),
        "pilot_population": len(selected),
        "counts": dict(Counter(r["status"] for r in records)),
        "manifest_sha256": sha(DATA / "manifest.csv"),
        "cutoff_angstrom": 5.0,
        "max_spatial_neighbours": 32,
        "qm_features": False,
        "labels_loaded": False,
        "mode": "pilot" if args.pilot else "production",
        "independent_reference_sha256": sha(
            OUT / "exotic_reference_bonds_v1/reference_bonds.json"
        ),
        "builder_sha256": sha(Path(__file__)),
        "successful_graphs": sum(
            r["status"] != "REVIEW" for r in records
        ),
        "production_ready": (
            args.production
            and len(records) == 8982
            and sum(
                r["status"] == "INDEPENDENT_REFERENCE"
                for r in records
            ) == 32
            and sum(
                r["status"] == "REFERENCE_SDF"
                for r in records
            ) == 2
            and sum(
                r["status"] == "REFERENCE_TOPOLOGY"
                for r in records
            ) == 8948
            and all(
                r["status"] != "REVIEW" for r in records
            )
        ),
        "dataset_modified": False
    }

    (out / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print(json.dumps(summary, indent=2), flush=True)

    if any(r["status"] == "REVIEW" for r in records):
        raise RuntimeError("Graph dataset requires review")

    if args.production:
        need(
            summary["production_ready"],
            "Production release criteria not fulfilled"
        )

        print("ALL_ATOM_GRAPH_PRODUCTION_COMPLETE")
    else:
        print("ALL_ATOM_GRAPH_PILOT_COMPLETE")


if __name__ == "__main__":
    main()
