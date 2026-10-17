#!/usr/bin/env python3
"""Build atom-level AF3 peptide backbone graphs (N, CA, C, O per residue).

Graph modes for downstream models:
  bond_only: edges with type 0..3 (chemical backbone bonds)
  spatial:   edges with type 0..4 (plus nonlocal spatial edges <= 5 A)

Bond-edge types (directed both ways):
  0 N(i)-CA(i), 1 CA(i)-C(i), 2 C(i)-O(i), 3 C(i)-N(i+1)
  4 noncovalent backbone-atom contact across residues |i-j| > 1.

Atom order per residue: N, CA, C, O. No side chains, SG--SG disulfide
edges, or explicit terminal-modification atoms are represented.

CIF parsing follows the existing build_ca_graphs.py conventions: model 1,
ATOM records, altloc '.', '?' or 'A', 1-based contiguous residue IDs,
exact sequence matching, and consistency with the frozen C-alpha archive.

Use --limit 12 for a stratified smoke test; --limit 0 for all peptides.
This script does not read MIC targets or train/validation/test labels.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[3]
BACKBONE_ATOMS = ("N", "CA", "C", "O")
ATOM_INDEX = {atom: i for i, atom in enumerate(BACKBONE_ATOMS)}
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
EDGE_TYPES = (
    "N-CA_cov", "CA-C_cov", "C-O_cov", "C(i)-N(i+1)_cov",
    "nonlocal_spatial_contact",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def cif_field(data: dict, key: str, n: int, default: str | None = None) -> list[str]:
    item = data.get("_atom_site." + key)
    if item is None:
        if default is None:
            raise ValueError(f"Missing CIF column: _atom_site.{key}")
        return [default] * n
    if not isinstance(item, list):
        item = [item]
    if len(item) != n:
        raise ValueError(f"CIF column has inconsistent length: {key}")
    return item


def backbone_from_cif(path: Path, expected_sequence: str) -> np.ndarray:
    """Return [length*4, 3] float32 coordinates in residue-major N/CA/C/O order."""
    data = MMCIF2Dict(str(path))
    atom = data.get("_atom_site.label_atom_id")
    if atom is None:
        raise ValueError("No _atom_site.label_atom_id in CIF")
    if not isinstance(atom, list):
        atom = [atom]
    n = len(atom)
    names = cif_field(data, "label_comp_id", n)
    chains = cif_field(data, "label_asym_id", n)
    residue_ids = cif_field(data, "label_seq_id", n)
    xs = cif_field(data, "Cartn_x", n)
    ys = cif_field(data, "Cartn_y", n)
    zs = cif_field(data, "Cartn_z", n)
    models = cif_field(data, "pdbx_PDB_model_num", n, "1")
    alts = cif_field(data, "label_alt_id", n, ".")
    groups = cif_field(data, "group_PDB", n, "ATOM")

    atom_coords: dict[tuple[str, int], dict[str, tuple[float, float, float]]] = {}
    residue_names: dict[tuple[str, int], str] = {}
    for i, atom_name in enumerate(atom):
        if models[i] != "1" or groups[i] != "ATOM" or alts[i] not in (".", "?", "A"):
            continue
        try:
            rid = int(residue_ids[i])
        except (ValueError, TypeError):
            continue
        key = (chains[i], rid)
        if key in residue_names and residue_names[key] != names[i]:
            raise ValueError(f"Inconsistent residue name at {key}")
        residue_names[key] = names[i]
        if atom_name not in ATOM_INDEX:
            continue
        xyz = (float(xs[i]), float(ys[i]), float(zs[i]))
        if not all(math.isfinite(float(x)) for x in xyz):
            raise ValueError(f"Nonfinite {atom_name} coordinate at {key}")
        records = atom_coords.setdefault(key, {})
        if atom_name in records:
            if not np.allclose(records[atom_name], xyz, rtol=0.0, atol=1e-4):
                raise ValueError(f"Conflicting duplicate {atom_name} at {key}")
        else:
            records[atom_name] = xyz

    if not residue_names:
        raise ValueError("No first-model polymer residues found")
    if len({chain for chain, _ in residue_names}) != 1:
        raise ValueError("Expected exactly one polymer chain")
    ordered = sorted(residue_names, key=lambda key: (key[0], key[1]))
    observed = "".join(AA3_TO_1.get(residue_names[key], "X") for key in ordered)
    if observed != expected_sequence:
        raise ValueError(f"Sequence mismatch: expected {expected_sequence}, got {observed}")
    numbering = [key[1] for key in ordered]
    if numbering != list(range(1, len(ordered) + 1)):
        raise ValueError(f"Noncontiguous/non-1-based CIF residue numbers: {numbering[:12]}")

    missing = [(key[1], name) for key in ordered
               for name in BACKBONE_ATOMS if name not in atom_coords.get(key, {})]
    if missing:
        raise ValueError(f"Missing backbone atoms ({len(missing)}): {missing[:12]}")
    coords = np.asarray([atom_coords[key][name]
                         for key in ordered for name in BACKBONE_ATOMS], dtype=np.float32)
    if coords.shape != (len(expected_sequence) * 4, 3) or not np.isfinite(coords).all():
        raise ValueError("Invalid backbone coordinate array")
    return coords


def construct_edges(coords: np.ndarray, cutoff: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return local bidirectional edges, edge type 0..4 and true 3D distances."""
    if coords.ndim != 2 or coords.shape[1] != 3 or len(coords) % 4:
        raise ValueError("Expected 4 backbone atoms per residue")
    n_res = len(coords) // 4
    src: list[int] = []
    dst: list[int] = []
    typ: list[int] = []

    def pair(a: int, b: int, edge_type: int) -> None:
        src.extend((a, b))
        dst.extend((b, a))
        typ.extend((edge_type, edge_type))

    for r in range(n_res):
        k = 4 * r
        pair(k, k + 1, 0)       # N--CA
        pair(k + 1, k + 2, 1)   # CA--C
        pair(k + 2, k + 3, 2)   # C--O
        if r + 1 < n_res:
            pair(k + 2, k + 4, 3)  # C(i)--N(i+1)

    # Cross-residue long-range noncovalent contacts only. This deliberately
    # excludes contacts within the same or immediately adjacent residue, to
    # avoid flooding the graph with chemically trivial local geometry.
    pairs = cKDTree(coords.astype(np.float64)).query_pairs(r=cutoff, output_type="ndarray")
    if len(pairs):
        pairs = pairs[np.abs(pairs[:, 0] // 4 - pairs[:, 1] // 4) > 1]
        if len(pairs):
            pairs = pairs[np.lexsort((pairs[:, 1], pairs[:, 0]))]
            for a, b in pairs:
                pair(int(a), int(b), 4)

    edge_index = np.asarray((src, dst), dtype=np.int32)
    edge_type = np.asarray(typ, dtype=np.uint8)
    distance = np.linalg.norm(coords[edge_index[0]].astype(np.float64)
                              - coords[edge_index[1]].astype(np.float64), axis=1).astype(np.float32)
    if not np.isfinite(distance).all() or np.any(distance <= 0):
        raise ValueError("Invalid zero or nonfinite edge distance")
    if np.any((edge_type == 4) & (distance > cutoff + 1e-4)):
        raise ValueError("Spatial-contact distance above threshold")
    expected_bond_directed = 2 * (4 * n_res - 1)
    if int(np.count_nonzero(edge_type < 4)) != expected_bond_directed:
        raise ValueError("Unexpected count of covalent edges")
    return edge_index, edge_type, distance


def balanced_subset(rows: list[dict], limit: int) -> list[dict]:
    if limit == 0 or limit >= len(rows):
        return rows
    groups: dict[str, list[dict]] = {}
    for row in rows:
        groups.setdefault(row["af3_group"], []).append(row)
    result: list[dict] = []
    for i in range(max(map(len, groups.values()))):
        for group in sorted(groups):
            if i < len(groups[group]) and len(result) < limit:
                result.append(groups[group][i])
        if len(result) == limit:
            break
    return result


def write_csv(path: Path, records: list[dict], columns: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(records)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--limit", type=int, default=12, help="Balanced smoke sample (0 = all SCREEN_PASS peptides)")
    parser.add_argument("--cutoff", type=float, default=5.0, help="Nonlocal backbone-atom contact cutoff in Angstrom")
    parser.add_argument("--manifest", type=Path, default=ROOT / "artifacts/alphafold3/af3_final_qc_manifest.csv")
    parser.add_argument("--selected", type=Path, default=ROOT / "artifacts/gnn/af3_ca/af3_ca_unique_structures.csv")
    parser.add_argument("--ca-graphs", type=Path, default=ROOT / "artifacts/gnn/af3_ca/ca_graphs.npz")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "artifacts/gnn/af3_backbone")
    parser.add_argument("--overwrite", action="store_true", help="Explicitly permit replacing output files")
    args = parser.parse_args()
    if args.limit < 0 or not 0 < args.cutoff < 100:
        parser.error("Require --limit >= 0 and 0 < cutoff < 100 Angstrom")
    for path in (args.manifest, args.selected, args.ca_graphs):
        if not path.is_file():
            parser.error(f"Required input is missing: {path}")

    manifest_rows = csv_rows(args.manifest)
    passed_rows = [r for r in manifest_rows if r["gnn_screen_status"] == "SCREEN_PASS"]
    screen = {r["dbaasp_id"]: r for r in passed_rows}
    selected = csv_rows(args.selected)
    if len(screen) != len(passed_rows) or len(selected) != len({r["dbaasp_id"] for r in selected}):
        raise ValueError("Duplicate peptide IDs in AF3 screen or unique-structure dataset")
    if set(screen) != {r["dbaasp_id"] for r in selected}:
        raise ValueError("SCREEN_PASS and selected structure ID sets differ")
    rows = []
    for row in selected:
        pid = row["dbaasp_id"]
        reference = screen[pid]
        if row["sequence"] != reference["sequence"] or row["af3_model_cif"] != reference["af3_model_cif"]:
            raise ValueError(f"Manifest/selected mismatch at {pid}")
        rows.append({**row, "af3_group": reference["af3_group"]})
    rows.sort(key=lambda x: x["dbaasp_id"])
    full = args.limit == 0 or args.limit >= len(rows)
    rows = balanced_subset(rows, args.limit)
    suffix = "" if full else f"_smoke_{len(rows)}"
    args.output_dir.mkdir(parents=True, exist_ok=True)
    archive_path = args.output_dir / f"backbone_graphs{suffix}.npz"
    index_path = args.output_dir / f"backbone_graph_index{suffix}.csv"
    summary_path = args.output_dir / f"backbone_graph_summary{suffix}.json"
    error_path = args.output_dir / f"backbone_graph_errors{suffix}.csv"
    if not args.overwrite and any(path.exists() for path in (archive_path, index_path, summary_path)):
        raise FileExistsError("Output already exists; use --overwrite only after reviewing the existing archive")

    # The frozen C-alpha graph archive is the authoritative correspondence
    # check: matching ID, exact sequence and parsed CA xyz for every peptide.
    with np.load(args.ca_graphs, allow_pickle=False) as ca:
        ca_ids = [str(x) for x in ca["dbaasp_ids"]]
        ca_seqs = [str(x) for x in ca["sequences"]]
        ca_offsets = ca["node_offsets"]
        ca_coords = ca["residue_ca_xyz"]
        ca_res_aa = ca["residue_aa_index"]
        alphabet = [str(x) for x in ca["aa_alphabet"]]
    if len(ca_ids) != len(set(ca_ids)) or set(ca_ids) != set(screen):
        raise ValueError("Frozen C-alpha graph archive has incompatible peptide IDs")
    ca_lookup = {pid: i for i, pid in enumerate(ca_ids)}
    aa_lookup = {aa: i for i, aa in enumerate(alphabet)}

    ids, sequences, groups = [], [], []
    node_xyz, node_aa, node_atom, node_res_idx = [], [], [], []
    edge_indices, edge_types, edge_distances = [], [], []
    node_offsets, edge_offsets = [0], [0]
    failures: list[dict] = []
    index_rows: list[dict] = []
    max_ca_diff = 0.0
    print(f"Building {len(rows):,} AF3 backbone graphs, cutoff={args.cutoff:g} A", flush=True)
    for k, row in enumerate(rows, 1):
        pid, seq = row["dbaasp_id"], row["sequence"]
        path = Path(row["af3_model_cif"])
        if not path.is_absolute():
            path = ROOT / path
        try:
            if not path.is_file():
                raise FileNotFoundError(str(path))
            coords = backbone_from_cif(path, seq)
            j = ca_lookup[pid]
            if ca_seqs[j] != seq:
                raise ValueError("Peptide sequence disagrees with frozen C-alpha archive")
            start_ca, stop_ca = map(int, (ca_offsets[j], ca_offsets[j + 1]))
            ca_from_backbone = coords[1::4]
            if ca_from_backbone.shape != ca_coords[start_ca:stop_ca].shape:
                raise ValueError("Peptide length disagrees with frozen C-alpha graph")
            diff = float(np.max(np.abs(ca_from_backbone - ca_coords[start_ca:stop_ca])))
            if diff > 1e-4:
                raise ValueError(f"Backbone C-alpha coordinates disagree with original: {diff:.6g} A")
            max_ca_diff = max(max_ca_diff, diff)
            aa = np.asarray([aa_lookup[a] for a in seq], dtype=np.uint8)
            if not np.array_equal(aa, ca_res_aa[start_ca:stop_ca]):
                raise ValueError("Amino-acid encodings disagree with C-alpha archive")
            edges, kinds, distances = construct_edges(coords, args.cutoff)
        except (OSError, ValueError, KeyError, IndexError, TypeError, OverflowError) as exc:
            failures.append({"dbaasp_id": pid, "af3_group": row["af3_group"],
                             "error_type": type(exc).__name__, "error": str(exc)})
            continue

        n = len(seq)
        ids.append(pid)
        sequences.append(seq)
        groups.append(row["af3_group"])
        node_xyz.append(coords)
        node_aa.append(np.repeat(aa, 4))
        node_atom.append(np.tile(np.arange(4, dtype=np.uint8), n))
        node_res_idx.append(np.repeat(np.arange(n, dtype=np.int32), 4))
        edge_indices.append(edges.astype(np.int64) + node_offsets[-1])
        edge_types.append(kinds)
        edge_distances.append(distances)
        index_rows.append({
            "dbaasp_id": pid, "sequence": seq, "af3_group": row["af3_group"],
            "node_start": node_offsets[-1], "node_end": node_offsets[-1] + 4 * n,
            "edge_start": edge_offsets[-1], "edge_end": edge_offsets[-1] + len(kinds),
            "n_residues": n, "n_backbone_atoms": 4 * n,
            "n_directed_covalent_edges": int(np.count_nonzero(kinds < 4)),
            "n_directed_spatial_edges": int(np.count_nonzero(kinds == 4)),
        })
        node_offsets.append(node_offsets[-1] + 4 * n)
        edge_offsets.append(edge_offsets[-1] + len(kinds))
        if k % 250 == 0 or k == len(rows):
            print(f"Parsed {k:,}/{len(rows):,}; valid={len(ids):,}; failed={len(failures)}", flush=True)

    if failures:
        write_csv(error_path, failures, ["dbaasp_id", "af3_group", "error_type", "error"])
        raise RuntimeError(f"{len(failures)} invalid backbone graphs. No archive saved; inspect {error_path}")
    if not ids:
        raise RuntimeError("No valid backbone graphs")

    combined_edge_types = np.concatenate(edge_types)
    np.savez_compressed(
        archive_path,
        dbaasp_ids=np.asarray(ids, dtype="U40"),
        sequences=np.asarray(sequences, dtype=f"U{max(map(len, sequences))}"),
        af3_groups=np.asarray(groups, dtype="U50"),
        node_xyz=np.concatenate(node_xyz).astype(np.float32),
        node_aa_index=np.concatenate(node_aa),
        node_atom_type=np.concatenate(node_atom),
        node_residue_index=np.concatenate(node_res_idx),
        node_offsets=np.asarray(node_offsets, dtype=np.int64),
        edge_index=np.concatenate(edge_indices, axis=1).astype(np.int32),
        edge_type=combined_edge_types,
        edge_distance_angstrom=np.concatenate(edge_distances),
        edge_offsets=np.asarray(edge_offsets, dtype=np.int64),
        atom_type_alphabet=np.asarray(BACKBONE_ATOMS, dtype="U3"),
        edge_type_alphabet=np.asarray(EDGE_TYPES, dtype="U30"),
        aa_alphabet=np.asarray(alphabet, dtype="U1"),
    )
    write_csv(index_path, index_rows, list(index_rows[0]))
    summary = {
        "graph_schema_version": 1,
        "description": "Atom-level backbone N, CA, C, O, fixed residue-major ordering",
        "full_production": full,
        "unique_peptide_graphs": len(ids),
        "af3_group_counts": dict(sorted(Counter(groups).items())),
        "total_residues": sum(len(s) for s in sequences),
        "total_nodes": node_offsets[-1],
        "total_directed_edges": edge_offsets[-1],
        "directed_covalent_edges": int(np.count_nonzero(combined_edge_types < 4)),
        "directed_spatial_edges": int(np.count_nonzero(combined_edge_types == 4)),
        "node_order": "For each residue: N, CA, C, O",
        "atom_type_alphabet": list(BACKBONE_ATOMS),
        "edge_type_alphabet": list(EDGE_TYPES),
        "bond_only_graph_mode": "edge_type < 4",
        "spatial_graph_mode": "all edges (edge_type <= 4)",
        "spatial_cutoff_angstrom": args.cutoff,
        "spatial_contacts_restriction": "Only atom pairs from residue indices separated by > 1",
        "max_ca_coordinate_difference_from_frozen_archive_angstrom": max_ca_diff,
        "disulfide_sg_sg_edges_included": False,
        "terminal_modification_atoms_included": False,
        "labels_or_split_in_graph_archive": False,
        "source_manifest_sha256": sha256_file(args.manifest),
        "source_selected_sha256": sha256_file(args.selected),
        "source_ca_graph_sha256": sha256_file(args.ca_graphs),
        "output_sha256": sha256_file(archive_path),
        "notes": "Only AF3-computed backbone atoms, not side chains; terminally modified sequences remain backbone approximations.",
    }
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)
    print(f"Wrote: {archive_path}", flush=True)
    print(f"Index: {index_path}", flush=True)
    print(f"Summary: {summary_path}", flush=True)


if __name__ == "__main__":
    main()
