#!/usr/bin/env python3
"""CPU smoke tests: E(3) equivariance, invariance, gradients, batch XYZ alignment."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from src.structure.models.backbone_egnn import BackboneEquivariantMicGNN  # noqa: E402
from src.structure.training.train_backbone_egnn import EquivariantDataset  # noqa: E402


def synthetic_graph(length=3):
    rng = np.random.default_rng(123 + length)
    coords = rng.normal(size=(4 * length, 3)).astype(np.float32)
    src, dst, et = [], [], []
    for r in range(length):
        k = 4 * r
        bonds = [(k, k+1, 0), (k+1, k+2, 1), (k+2, k+3, 2)]
        if r < length - 1:
            bonds.append((k+2, k+4, 3))
        for a, b, t in bonds:
            src += [a, b]
            dst += [b, a]
            et += [t, t]
    if length >= 3:
        src += [0, 4 * (length - 1)]
        dst += [4 * (length - 1), 0]
        et += [4, 4]
    return coords, np.asarray([src, dst], dtype=np.int64), np.asarray(et, dtype=np.uint8)


def test_collate():
    xyz0, ei0, types0 = synthetic_graph(3)
    xyz1, ei1, types1 = synthetic_graph(4)
    xyz1 += np.array([20., -10., 1.], dtype=np.float32)
    archive = {
        "node_xyz": np.concatenate([xyz0, xyz1]),
        "node_aa_index": np.zeros(28, dtype=np.uint8),
        "node_atom_type": np.tile(np.arange(4, dtype=np.uint8), 7),
        "node_offsets": np.array([0, 12, 28], dtype=np.int64),
        "edge_index": np.concatenate([ei0, ei1 + 12], axis=1),
        "edge_type": np.concatenate([types0, types1]),
        "edge_distance_angstrom": np.concatenate([
            np.linalg.norm(xyz0[ei0[0]] - xyz0[ei0[1]], axis=1),
            np.linalg.norm(xyz1[ei1[0]] - xyz1[ei1[1]], axis=1),
        ]).astype(np.float32),
        "edge_offsets": np.array([0, len(types0), len(types0) + len(types1)], dtype=np.int64),
    }
    frame = pd.DataFrame({
        "graph_position": [0, 1],
        "ncbi_species_taxid": ["562", "287"],
        "n_terminus_name": ["free", "free"],
        "c_terminus_name": ["free", "free"],
        "n_terminal_modified": [0., 0.],
        "c_terminal_modified": [0., 0.],
        "c_terminal_amidated": [0., 0.],
        "has_disulfide": [0., 0.],
        "disulfide_bond_count": [0., 0.],
        "log10_mic_ug_ml": [1., 2.],
    })
    result = {}
    for mode in ("bond_only", "spatial"):
        ds = EquivariantDataset(frame, archive, graph_mode=mode,
                                species_vocab={"<UNK>":0,"562":1,"287":2},
                                n_vocab={"<UNK>":0,"free":1},
                                c_vocab={"<UNK>":0,"free":1})
        b = ds.collate([0, 1])
        assert b["xyz"].shape == (28, 3)
        assert torch.allclose(b["xyz"][:12].mean(0), torch.zeros(3), atol=1e-5)
        assert torch.allclose(b["xyz"][12:].mean(0), torch.zeros(3), atol=1e-5)
        assert b["edge_index"].max() < 28
        if mode == "bond_only":
            assert (b["edge_type"] < 4).all()
        else:
            assert (b["edge_type"] == 4).any()
        result[mode] = b
    assert result["bond_only"]["edge_index"].shape[1] + 4 == result["spatial"]["edge_index"].shape[1]
    return result["spatial"]


def main():
    torch.manual_seed(42)
    b = test_collate()
    model = BackboneEquivariantMicGNN(
        n_species=3, n_n_terminal=2, n_c_terminal=2,
        width=32, layers=2, dropout=0.0,
    ).double().eval()
    b = {k: (v.double() if v.is_floating_point() else v) for k, v in b.items()}
    xyz = b["xyz"]
    R = torch.tensor([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]], dtype=torch.float64)
    translation = torch.tensor([13., -7., 4.], dtype=torch.float64)
    reflect = torch.tensor([-1., 1., 1.], dtype=torch.float64)
    with torch.no_grad():
        y0, x0 = model(b, return_geometry=True)
        y1, x1 = model({**b, "xyz":xyz @ R.T + translation}, return_geometry=True)
        y2, x2 = model({**b, "xyz":xyz * reflect}, return_geometry=True)
    assert y0.shape == (2,)
    assert torch.allclose(y0, y1, atol=1e-9, rtol=0)
    assert torch.allclose(y0, y2, atol=1e-9, rtol=0)
    assert torch.allclose(x0 @ R.T + translation, x1, atol=1e-9, rtol=0)
    assert torch.allclose(x0 * reflect, x2, atol=1e-9, rtol=0)
    model.train()
    model(b).square().mean().backward()
    assert all(p.grad is None or torch.isfinite(p.grad).all() for p in model.parameters())
    print("PASS: N/CA/C/O batch alignment, edge filtering, E(3) equivariance, invariant MIC, finite gradients", flush=True)


if __name__ == "__main__":
    main()
