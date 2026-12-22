#!/usr/bin/env python3
"""Build one validated C-alpha graph per AF3 SCREEN_PASS DBAASP ID.

The graph archive deliberately contains no MIC targets and no split labels.
Each graph has residue identity + CA XYZ nodes, backbone-sequence edges and
CA spatial edges. Annotation-based disulfide edges are NOT included in v1;
they require a separately verified explicit bond-topology input.

Graph arrays have concatenated/global node indexes and offset vectors, which
allow downstream training to reconstruct individual graphs without creating
thousands of tiny filesystem objects.

Smoke test (default, at most 12 peptides spread across the AF3 groups):
    python src/structure/data/build_ca_graphs.py
Full CPU batch run:
    python src/structure/data/build_ca_graphs.py --limit 0
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "artifacts/gnn/af3_ca/af3_ca_unique_structures.csv"
MANIFEST = ROOT / "artifacts/alphafold3/af3_final_qc_manifest.csv"
OUTPUT = ROOT / "artifacts/gnn/af3_ca"

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
AA1 = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INDEX = {a: i for i, a in enumerate(AA1)}


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def checksum(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def cif_field(data: dict, key: str, n: int, default: str | None = None) -> list[str]:
    value = data.get("_atom_site." + key)
    if value is None:
        if default is None:
            raise ValueError(f"Missing CIF column _atom_site.{key}")
        return [default] * n
    if not isinstance(value, list):
        value = [value]
    if len(value) != n:
        raise ValueError(f"Inconsistent CIF column length for {key}")
    return value


def ca_from_cif(path: Path, expected_sequence: str) -> np.ndarray:
    # Mirror the AF3 geometry-QC atom-selection conventions.
    data = MMCIF2Dict(str(path))
    atom = data.get("_atom_site.label_atom_id")
    if atom is None:
        raise ValueError("CIF contains no _atom_site.label_atom_id")
    if not isinstance(atom, list):
        atom = [atom]
    n = len(atom)
    names = cif_field(data, "label_comp_id", n)
    chains = cif_field(data, "label_asym_id", n)
    residue_ids = cif_field(data, "label_seq_id", n)
    xs = cif_field(data, "Cartn_x", n)
    ys = cif_field(data, "Cartn_y", n)
    zs = cif_field(data, "Cartn_z", n)
    model = cif_field(data, "pdbx_PDB_model_num", n, "1")
    alt = cif_field(data, "label_alt_id", n, ".")
    group = cif_field(data, "group_PDB", n, "ATOM")

    ca = {}
    residue_name = {}
    for i, name in enumerate(atom):
        if model[i] != "1" or group[i] != "ATOM":
            continue
        if alt[i] not in (".", "?", "A"):
            continue
        try:
            resid = int(residue_ids[i])
        except (ValueError, TypeError):
            continue
        key = (chains[i], resid)
        if key in residue_name and residue_name[key] != names[i]:
            raise ValueError("Inconsistent residue names at one sequence position")
        residue_name[key] = names[i]
        if name == "CA":
            point = (float(xs[i]), float(ys[i]), float(zs[i]))
            if not all(math.isfinite(x) for x in point):
                raise ValueError("Non-finite CA coordinate")
            if key in ca:
                # Some CIFs contain duplicate alternate-occupancy records.
                # Do not silently use an arbitrary coordinate.
                if not np.allclose(ca[key], point, rtol=0.0, atol=1e-4):
                    raise ValueError("Conflicting duplicate CA coordinates")
            else:
                ca[key] = point

    if not ca:
        raise ValueError("No C-alpha atoms in first polymer model")
    if len({chain for chain, _ in residue_name}) != 1:
        raise ValueError("Expected exactly one polymer chain")
    ordered = sorted(residue_name, key=lambda k: (k[0], k[1]))
    observed = "".join(AA3_TO_1.get(residue_name[k], "X") for k in ordered)
    if observed != expected_sequence:
        raise ValueError(f"CIF sequence mismatch: expected {expected_sequence}, observed {observed}")
    if len(ca) != len(ordered):
        raise ValueError(f"Missing CA atoms: {len(ca)}/{len(ordered)}")
    numbered = [k[1] for k in ordered]
    if numbered != list(range(1, len(ordered) + 1)):
        raise ValueError(f"Noncontiguous or non-1-based CIF numbering: {numbered[:10]}")
    coords = np.asarray([ca[key] for key in ordered], dtype=np.float32)
    if not np.isfinite(coords).all():
        raise ValueError("Non-finite coordinates in graph")
    return coords


def construct_edges(coords: np.ndarray, cutoff: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Directed edges with type 0=sequence, 1=non-adjacent 3D proximity.

    Distances are true Euclidean CA-CA distances, including sequence edges.
    Sequence-neighbour edges are excluded from the spatial edge set to avoid
    double counting the same residue pair.
    """
    n = len(coords)
    source: list[int] = []
    target: list[int] = []
    kinds: list[int] = []
    dist_values: list[float] = []

    # One pairwise distance matrix per peptide, not per MIC observation.
    delta = coords[:, None, :] - coords[None, :, :]
    distance_matrix = np.sqrt(np.sum(delta.astype(np.float64) ** 2, axis=-1))

    for i in range(n):
        for j in range(i + 1, n):
            d = float(distance_matrix[i, j])
            if j == i + 1:
                kind = 0
            elif d <= cutoff:
                kind = 1
            else:
                continue
            if not math.isfinite(d) or d <= 0:
                raise ValueError("Invalid edge distance")
            for a, b in ((i, j), (j, i)):
                source.append(a)
                target.append(b)
                kinds.append(kind)
                dist_values.append(d)

    return (np.asarray([source, target], dtype=np.int32),
            np.asarray(kinds, dtype=np.uint8),
            np.asarray(dist_values, dtype=np.float32))


def select_smoke(rows: list[dict], limit: int) -> list[dict]:
    if limit == 0 or limit >= len(rows):
        return rows
    by_group: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_group[row["af3_group"]].append(row)
    groups = sorted(by_group)
    output = []
    step = 0
    while len(output) < limit:
        added = False
        for group in groups:
            if len(output) >= limit:
                break
            if step < len(by_group[group]):
                output.append(by_group[group][step])
                added = True
        if not added:
            break
        step += 1
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=12,
                        help="Number of peptides for smoke test (0=full production)")
    parser.add_argument("--cutoff", type=float, default=8.0,
                        help="CA spatial-contact cutoff in Angstrom")
    args = parser.parse_args()
    if args.limit < 0 or not 0 < args.cutoff < 100:
        parser.error("Require --limit >=0 and 0 < --cutoff < 100")

    if not DATA.is_file() or not MANIFEST.is_file():
        raise FileNotFoundError("Run build_af3_dataset.py first")
    selected = read_csv(DATA)
    manifest = read_csv(MANIFEST)
    screen = {r["dbaasp_id"]: r for r in manifest
              if r["gnn_screen_status"] == "SCREEN_PASS"}
    if len(screen) != len({r["dbaasp_id"] for r in screen.values()}):
        raise ValueError("Duplicate AF3 IDs in SCREEN_PASS records")
    if len({r["dbaasp_id"] for r in selected}) != len(selected):
        raise ValueError("Duplicate IDs in unique-structures CSV")
    if {r["dbaasp_id"] for r in selected} != set(screen):
        raise ValueError("Mismatch: selected structure IDs differ from AF3 SCREEN_PASS cohort")

    rows = []
    for item in selected:
        pid = item["dbaasp_id"]
        src = screen[pid]
        if item["sequence"] != src["sequence"] or item["af3_model_cif"] != src["af3_model_cif"]:
            raise ValueError(f"Mismatch between selected dataset and final QC for {pid}")
        rows.append({**item, "af3_group": src["af3_group"]})
    rows.sort(key=lambda r: r["dbaasp_id"])
    rows = select_smoke(rows, args.limit)
    is_full = args.limit == 0 or args.limit >= len(selected)
    label = "" if is_full else f"_smoke_{len(rows)}"
    OUTPUT.mkdir(parents=True, exist_ok=True)

    ids: list[str] = []
    sequences: list[str] = []
    groups: list[str] = []
    all_xyz: list[np.ndarray] = []
    all_aa: list[np.ndarray] = []
    all_edge_index: list[np.ndarray] = []
    all_edge_type: list[np.ndarray] = []
    all_edge_distance: list[np.ndarray] = []
    node_offsets = [0]
    edge_offsets = [0]
    failures = []
    index_rows = []

    print(f"Building {len(rows):,} AF3 C-alpha graph(s); cutoff={args.cutoff:g} A", flush=True)
    for k, row in enumerate(rows, 1):
        pid = row["dbaasp_id"]
        seq = row["sequence"]
        path = Path(row["af3_model_cif"])
        try:
            if not path.is_file():
                raise FileNotFoundError(f"Missing {path}")
            coords = ca_from_cif(path, seq)
            residue_idx = np.asarray([AA_TO_INDEX[a] for a in seq], dtype=np.uint8)
            edge_index, edge_type, edge_distance = construct_edges(coords, args.cutoff)
            edge_index = edge_index + node_offsets[-1]  # global node indexing
            if len(edge_type) < 2 * max(len(seq) - 1, 0):
                raise ValueError("Missing consecutive sequence edges")
        except (OSError, ValueError, KeyError, IndexError) as exc:
            failures.append({"dbaasp_id": pid, "af3_group": row["af3_group"],
                             "error_type": type(exc).__name__, "error": str(exc)})
            continue
        ids.append(pid)
        sequences.append(seq)
        groups.append(row["af3_group"])
        all_xyz.append(coords)
        all_aa.append(residue_idx)
        all_edge_index.append(edge_index)
        all_edge_type.append(edge_type)
        all_edge_distance.append(edge_distance)
        index_rows.append({
            "dbaasp_id": pid, "sequence": seq, "af3_group": row["af3_group"],
            "node_start": node_offsets[-1], "node_end": node_offsets[-1] + len(seq),
            "edge_start": edge_offsets[-1], "edge_end": edge_offsets[-1] + len(edge_type),
            "n_residues": len(seq), "n_directed_sequence_edges": int(np.sum(edge_type == 0)),
            "n_directed_spatial_edges": int(np.sum(edge_type == 1)),
        })
        node_offsets.append(node_offsets[-1] + len(seq))
        edge_offsets.append(edge_offsets[-1] + len(edge_type))
        if k % 250 == 0 or k == len(rows):
            print(f"Parsed {k:,}/{len(rows):,}; valid={len(ids):,}, failed={len(failures)}", flush=True)

    if failures:
        error_file = OUTPUT / f"ca_graph_errors{label}.csv"
        with error_file.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=failures[0].keys())
            writer.writeheader()
            writer.writerows(failures)
        raise RuntimeError(f"{len(failures)} CIF graph errors. No final graph archive written. See {error_file}")

    archive = OUTPUT / f"ca_graphs{label}.npz"
    np.savez_compressed(
        archive,
        dbaasp_ids=np.asarray(ids, dtype="U40"),
        sequences=np.asarray(sequences, dtype=f"U{max(map(len, sequences))}"),
        af3_groups=np.asarray(groups, dtype="U50"),
        residue_aa_index=np.concatenate(all_aa),
        residue_ca_xyz=np.concatenate(all_xyz, axis=0),
        node_offsets=np.asarray(node_offsets, dtype=np.int64),
        edge_index=np.concatenate(all_edge_index, axis=1),
        edge_type=np.concatenate(all_edge_type),
        edge_distance_angstrom=np.concatenate(all_edge_distance),
        edge_offsets=np.asarray(edge_offsets, dtype=np.int64),
        aa_alphabet=np.asarray(list(AA1), dtype="U1"),
    )
    index_csv = OUTPUT / f"ca_graph_index{label}.csv"
    with index_csv.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=index_rows[0].keys())
        writer.writeheader()
        writer.writerows(index_rows)

    summary = {
        "graph_schema_version": 1,
        "description": "C-alpha residue graph; global-offset concatenated arrays",
        "full_production": is_full,
        "unique_peptide_graphs": len(ids),
        "af3_group_counts": dict(Counter(groups)),
        "total_nodes": node_offsets[-1],
        "total_directed_edges": edge_offsets[-1],
        "directed_sequence_edges": int(sum(r["n_directed_sequence_edges"] for r in index_rows)),
        "directed_spatial_edges": int(sum(r["n_directed_spatial_edges"] for r in index_rows)),
        "node_representation": "AA identity (index in aa_alphabet) and CA xyz in Angstrom",
        "edge_type_0": "Bidirectional sequential neighbours",
        "edge_type_1": "Bidirectional spatial neighbours (not sequence-adjacent)",
        "disulfide_edges_included": False,
        "spatial_cutoff_angstrom": args.cutoff,
        "output_sha256": checksum(archive),
        "source_mic_af3_selected_sha256": checksum(DATA),
        "source_af3_final_qc_sha256": checksum(MANIFEST),
        "labels_or_split_in_graph_archive": False,
        "note": "SCREEN_PASS=computational QC, not experimental validation; explicit DSB edge types reserved for later verified connectivity stage",
    }
    summary_file = OUTPUT / f"ca_graph_summary{label}.json"
    summary_file.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)
    print(f"Saved: {archive}")
    print(f"Saved: {index_csv}")
    print(f"Saved: {summary_file}")


if __name__ == "__main__":
    main()
