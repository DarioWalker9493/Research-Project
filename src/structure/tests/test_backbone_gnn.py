#!/usr/bin/env python3
"""Small synthetic tests for AF3-backbone Contact GNN (no real/test MIC data)."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from src.structure.models.backbone_gnn import BackboneMicGNN  # noqa: E402
from src.structure.training.train_backbone_gnn import (  # noqa: E402
    BackboneObservationDataset, check_and_load, make_vocab,
)


AA_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"


def create_fixture(path: Path):
    # 3 synthetic peptides, different sequences, one observation each.
    sequences = ("ACD", "EFG", "HKL")
    edge_ii, edge_types, edge_dists = [], [], []
    edge_offsets, node_offsets = [0], [0]
    atoms, aas, residue_ids, xyz = [], [], [], []
    for seq in sequences:
        n = 4 * len(seq)
        for r, aa in enumerate(seq):
            aas.extend([AA_ALPHABET.index(aa)] * 4)
            atoms.extend(range(4))
            residue_ids.extend([r] * 4)
            for a in range(4):
                xyz.append([float(r * 3 + a), 0.0, 0.0])
        bond_pairs = []
        for r in range(len(seq)):
            k = 4*r
            bond_pairs += [(k,k+1,0),(k+1,k+2,1),(k+2,k+3,2)]
            if r+1 < len(seq):
                bond_pairs += [(k+2,k+4,3)]
        # Synthetic long-range edge between non-adjacent residues.
        bond_pairs.append((0,8,4))
        for a,b,typ in bond_pairs:
            edge_ii.append([a+node_offsets[-1], b+node_offsets[-1]])
            edge_ii.append([b+node_offsets[-1], a+node_offsets[-1]])
            edge_types.extend([typ,typ])
            edge_dists.extend([float(1.0 + 0.2 * typ)]*2)
        node_offsets.append(node_offsets[-1] + n)
        edge_offsets.append(edge_offsets[-1] + 2*len(bond_pairs))
    graphs = path / "backbone_graphs.npz"
    np.savez_compressed(
        graphs, dbaasp_ids=np.asarray(["TEST_1","TEST_2","TEST_3"]),
        sequences=np.asarray(sequences), af3_groups=np.asarray(["mock"]*3),
        node_xyz=np.asarray(xyz, dtype=np.float32),
        node_aa_index=np.asarray(aas, dtype=np.uint8),
        node_atom_type=np.asarray(atoms, dtype=np.uint8),
        node_residue_index=np.asarray(residue_ids, dtype=np.int32),
        node_offsets=np.asarray(node_offsets, dtype=np.int64),
        edge_index=np.asarray(edge_ii, dtype=np.int32).T,
        edge_type=np.asarray(edge_types, dtype=np.uint8),
        edge_distance_angstrom=np.asarray(edge_dists, dtype=np.float32),
        edge_offsets=np.asarray(edge_offsets, dtype=np.int64),
        atom_type_alphabet=np.asarray(["N","CA","C","O"]),
        aa_alphabet=np.asarray(list(AA_ALPHABET)),
    )
    summary = path / "backbone_graph_summary.json"
    summary.write_text(json.dumps({
        "full_production":True,"graph_schema_version":1,
        "unique_peptide_graphs":3,"total_nodes":36,
        "directed_covalent_edges":66,"directed_spatial_edges":6,
        "spatial_cutoff_angstrom":5.0,
        "output_sha256":hashlib.sha256(graphs.read_bytes()).hexdigest(),
    }))
    labels = path / "labels.csv"
    rows = []
    for i, seq in enumerate(sequences):
        rows.append(dict(dbaasp_id=f"TEST_{i+1}",sequence=seq,
                         split=["train","validation","test"][i],
                         peptide_group_id=f"grp_{i}",ncbi_species_taxid="123",
                         log10_mic_ug_ml=float(i), n_terminus_name="free",
                         c_terminus_name="free", n_terminal_modified="false",
                         c_terminal_modified="false",c_terminal_amidated="false",
                         has_disulfide="false",disulfide_bond_count=0))
    pd.DataFrame(rows).to_csv(labels,index=False)
    return labels,graphs,summary


def main():
    torch.manual_seed(42)
    with TemporaryDirectory() as tmp:
        labels, graphs, summary = create_fixture(Path(tmp))
        frame, archive, _ = check_and_load(labels,graphs,summary)
        # The frozen test split is not part of training or validation.
        assert set(frame["split"]) == {"train","validation","test"}
        vocabs = {key:make_vocab(frame.loc[frame["split"]=="train",col])
                  for key,col in (("species","ncbi_species_taxid"),
                                  ("n_term","n_terminus_name"),
                                  ("c_term","c_terminus_name"))}
        frame_train = frame[frame["split"]!="test"].reset_index(drop=True)
        out = {}
        for mode in ("bond_only","spatial"):
            ds = BackboneObservationDataset(frame_train,archive,graph_mode=mode,
                                            species_vocab=vocabs["species"],
                                            n_vocab=vocabs["n_term"],c_vocab=vocabs["c_term"])
            batch = ds.collate([0,1])
            assert batch["aa"].shape == (24,)
            assert batch["atom_type"].shape == (24,)
            assert batch["edge_index"].shape[0] == 2
            assert batch["edge_type"].max().item() == (3 if mode=="bond_only" else 4)
            expected = 44 if mode == "bond_only" else 48
            assert batch["edge_type"].numel() == expected
            assert torch.all(batch["edge_distance"] > 0)
            assert batch["graph_index"].max().item()==1
            model = BackboneMicGNN(n_species=len(vocabs["species"]),
                                   n_n_terminal=len(vocabs["n_term"]),
                                   n_c_terminal=len(vocabs["c_term"]),
                                   width=32,layers=2,dropout=0.0)
            pred = model(batch)
            assert pred.shape == (2,) and torch.isfinite(pred).all()
            loss = (pred-batch["target"]).square().mean()
            loss.backward()
            assert any(p.grad is not None and torch.isfinite(p.grad).all()
                       for p in model.parameters() if p.requires_grad)
            out[mode] = pred.detach()
        print("PASS: synthetic archive QC, two edge modes, forward/backward, no test training")
        print("Shapes:",tuple(out["bond_only"].shape),tuple(out["spatial"].shape))


if __name__ == "__main__":
    main()
