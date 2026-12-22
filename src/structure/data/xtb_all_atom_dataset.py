"""Load released xTB graphs and frozen peptide-disjoint MIC labels."""

from pathlib import Path

import json
import numpy as np
import pandas as pd
import torch

from src.structure.training.train_backbone_gnn import (
    BackboneObservationDataset,
    CHEM_FLAGS,
    bool_array,
    sha256,
)

ROOT = Path(__file__).resolve().parents[3]

DEFAULT_LABELS = (
    ROOT / "artifacts/gnn/af3_ca/af3_ca_mic_screen_pass.csv"
)

DEFAULT_GRAPHS = (
    ROOT / "artifacts/gnn/xtb_all_atom/graphs_v1"
)

DEFAULT_SUMMARY = DEFAULT_GRAPHS / "summary.json"

MANIFEST = ROOT / "dataset/xtb/manifest.csv"

ALLOWED_STATUS = {
    "REFERENCE_TOPOLOGY",
    "INDEPENDENT_REFERENCE",
    "REFERENCE_SDF",
}


def need(condition, message):
    if not condition:
        raise ValueError(message)


def check_and_load(labels, graphs, summary_path):

    summary = json.loads(summary_path.read_text())

    need(
        summary.get("production_ready") is True
        and summary.get("mode") == "production",
        "Graph production has not been released"
    )

    need(
        summary["successful_graphs"] == 8982,
        "Incomplete production graph population"
    )

    need(
        summary["manifest_sha256"] == sha256(MANIFEST),
        "xTB release manifest mismatch"
    )

    need(
        summary["cutoff_angstrom"] == 5.0
        and summary["max_spatial_neighbours"] == 32
        and summary["qm_features"] is False,
        "Unexpected graph configuration"
    )

    audit_path = graphs / "audit.csv"

    audit = pd.read_csv(
        audit_path, keep_default_na=False
    )

    manifest = pd.read_csv(
        MANIFEST, keep_default_na=False
    )

    need(
        len(audit) == audit["peptide_id"].nunique() == 8982,
        "Duplicate or missing graph IDs"
    )

    need(
        len(manifest) == manifest["peptide_id"].nunique() == 8982,
        "Duplicate or missing release IDs"
    )

    need(
        set(audit["status"]).issubset(ALLOWED_STATUS),
        "Unreleased topology in graph audit"
    )

    need(
        set(audit["peptide_id"]) == set(manifest["peptide_id"]),
        "Graph and release populations differ"
    )

    need(
        set(p.stem for p in graphs.glob("*.npz"))
        == set(audit["peptide_id"]),
        "NPZ population differs from graph audit"
    )

    manifest = manifest.set_index("peptide_id")
    audit = audit.set_index("peptide_id")

    df = pd.read_csv(
        labels,
        keep_default_na=False,
        dtype={
            "dbaasp_id": "string",
            "sequence": "string",
            "ncbi_species_taxid": "string",
            "peptide_group_id": "string",
        }
    )

    required = {
        "dbaasp_id",
        "sequence",
        "split",
        "peptide_group_id",
        "ncbi_species_taxid",
        "log10_mic_ug_ml",
        "n_terminus_name",
        "c_terminus_name",
        *CHEM_FLAGS,
    }

    need(
        required.issubset(df.columns),
        "Missing MIC label columns"
    )

    df["pid"] = (
        df["dbaasp_id"].str.strip().str.upper()
    )

    df["split"] = df["split"].replace({
        "val": "validation"
    })

    need(
        set(df["split"]).issubset({
            "train", "validation", "test"
        }),
        "Unexpected split names"
    )

    # Check leakage before filtering the population.
    for key in ("pid", "sequence", "peptide_group_id"):

        need(
            not df.groupby(key)["split"].nunique().gt(1).any(),
            f"Split leakage: {key}"
        )

    need(
        not df.groupby("pid")["sequence"].nunique().gt(1).any(),
        "Inconsistent sequence per peptide ID"
    )

    available = df["pid"].isin(audit.index)

    coverage = {}

    for split in ("train", "validation", "test"):

        part = df["split"] == split

        coverage[split] = {
            "original_observations": int(part.sum()),
            "eligible_observations": int((part & available).sum()),
            "excluded_observations": int((part & ~available).sum()),
            "original_peptides": int(df.loc[part, "pid"].nunique()),
            "eligible_peptides": int(
                df.loc[part & available, "pid"].nunique()
            ),
            "excluded_peptides": int(
                df.loc[part & ~available, "pid"].nunique()
            ),
        }

    # No test target processing, graph loading or prediction.
    df = df.loc[
        available & df["split"].isin(("train", "validation"))
    ].copy()

    for col in CHEM_FLAGS[:-1]:
        df[col] = bool_array(df[col], col)

    for col in ("disulfide_bond_count", "log10_mic_ug_ml"):

        df[col] = pd.to_numeric(df[col], errors="raise")

        need(
            np.isfinite(df[col]).all(),
            f"Nonfinite values: {col}"
        )

    need(
        (df["disulfide_bond_count"] >= 0).all(),
        "Invalid disulfide count"
    )

    for col in (*CHEM_FLAGS, "n_terminus_name", "c_terminus_name"):

        need(
            not df.groupby("pid")[col].nunique().gt(1).any(),
            f"Inconsistent chemical annotation: {col}"
        )

    ids = sorted(df["pid"].unique())

    id_to_pos = {
        pid: i for i, pid in enumerate(ids)
    }

    df["graph_position"] = (
        df["pid"].map(id_to_pos).astype(int)
    )

    archive = {"graphs": []}

    for number, pid in enumerate(ids, 1):

        path = graphs / f"{pid}.npz"

        need(
            sha256(path) == audit.loc[pid, "graph_sha256"],
            f"Graph checksum mismatch: {pid}"
        )

        with np.load(path, allow_pickle=False) as z:

            need(
                z["peptide_id"].item() == pid,
                f"Graph peptide ID mismatch: {pid}"
            )

            need(
                z["geometry_sha256"].item()
                == manifest.loc[pid, "geometry_sha256"],
                f"Graph geometry provenance mismatch: {pid}"
            )

            need(
                z["topology_source"].item()
                == audit.loc[pid, "status"],
                f"Graph topology provenance mismatch: {pid}"
            )

            graph = {
                key: z[key]
                for key in (
                    "atomic_number",
                    "degree",
                    "xyz",
                    "bond_edge_index",
                    "spatial_edge_index",
                )
            }

        n = len(graph["atomic_number"])

        need(
            n == int(manifest.loc[pid, "atom_count"]),
            f"Atom count mismatch: {pid}"
        )

        need(
            graph["xyz"].shape == (n, 3)
            and graph["degree"].shape == (n,)
            and np.isfinite(graph["xyz"]).all(),
            f"Invalid graph arrays: {pid}"
        )

        need(
            np.all((graph["atomic_number"] >= 1)
                   & (graph["atomic_number"] <= 118)),
            f"Invalid atomic number: {pid}"
        )

        for key in ("bond_edge_index", "spatial_edge_index"):

            ei = graph[key]

            need(
                ei.ndim == 2 and ei.shape[0] == 2,
                f"Invalid edge shape: {pid}"
            )

            if ei.size:

                need(
                    ei.min() >= 0
                    and ei.max() < n
                    and np.all(ei[0] != ei[1]),
                    f"Invalid edge indices: {pid}"
                )

        bond = graph["bond_edge_index"]
        spatial = graph["spatial_edge_index"]

        need(
            bond.shape[1] == 2 * int(audit.loc[pid, "n_bonds"])
            and spatial.shape[1] == 2 * int(audit.loc[pid, "n_contacts"]),
            f"Edge count mismatch: {pid}"
        )

        degree = np.bincount(
            bond[1].astype(np.int64),
            minlength=n
        )

        need(
            np.array_equal(degree, graph["degree"]),
            f"Covalent degree mismatch: {pid}"
        )

        graph["xyz"] = (
            graph["xyz"]
            - graph["xyz"].mean(axis=0, keepdims=True)
        )

        archive["graphs"].append(graph)

        if number % 1000 == 0:

            print(
                f"Verified and loaded graphs: {number}/{len(ids)}",
                flush=True
            )

    need(
        set(df["split"]) == {"train", "validation"},
        "Empty training or validation split"
    )

    metadata = {
        "graph_sha256": sha256(audit_path),
        "graph_summary_sha256": sha256(summary_path),
        "labels_sha256": sha256(labels),
        "graph_summary": summary,
        "split_coverage": coverage,
        "loaded_unique_graphs": len(ids),
        "test_evaluated": False,
    }

    print("MIC COVERAGE:")
    print(json.dumps(coverage, indent=2), flush=True)

    return df, archive, metadata


class AllAtomObservationDataset(BackboneObservationDataset):

    def collate(self, indices):

        atoms = []
        degrees = []
        coords = []
        edges = []
        kinds = []
        graph_ids = []

        offset = 0

        for batch_i, idx in enumerate(indices):

            graph = self.archive["graphs"][
                int(self.graph_positions[idx])
            ]

            n = len(graph["atomic_number"])

            bond = graph["bond_edge_index"]

            # Reuse the established EGNN layer:
            # edge type 0 = covalent
            # edge type 4 = spatial
            if self.graph_mode == "bond_only":

                ei = bond

                types = np.zeros(
                    bond.shape[1], dtype=np.int64
                )

            elif self.graph_mode == "spatial":

                spatial = graph["spatial_edge_index"]

                ei = np.concatenate(
                    (bond, spatial), axis=1
                )

                types = np.concatenate((
                    np.zeros(bond.shape[1], dtype=np.int64),
                    np.full(spatial.shape[1], 4, dtype=np.int64),
                ))

            else:

                raise ValueError("Unsupported graph mode")

            atoms.append(
                graph["atomic_number"].astype(np.int64)
            )

            degrees.append(
                graph["degree"].astype(np.float32)
            )

            coords.append(graph["xyz"])

            edges.append(ei.astype(np.int64) + offset)

            kinds.append(types)

            graph_ids.append(
                np.full(n, batch_i, dtype=np.int64)
            )

            offset += n

        return {
            "atomic_number": torch.from_numpy(np.concatenate(atoms)),
            "degree": torch.from_numpy(np.concatenate(degrees)),
            "xyz": torch.from_numpy(np.concatenate(coords)),
            "edge_index": torch.from_numpy(np.concatenate(edges, axis=1)),
            "edge_type": torch.from_numpy(np.concatenate(kinds)),
            "graph_index": torch.from_numpy(np.concatenate(graph_ids)),
            "species": torch.tensor(
                [self.species[i] for i in indices], dtype=torch.long
            ),
            "n_term": torch.tensor(
                [self.n_term[i] for i in indices], dtype=torch.long
            ),
            "c_term": torch.tensor(
                [self.c_term[i] for i in indices], dtype=torch.long
            ),
            "chem": torch.from_numpy(self.chem[indices].copy()),
            "target": torch.from_numpy(self.y[indices].copy()),
            "row_number": torch.tensor(indices, dtype=torch.long),
        }
