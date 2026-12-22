#!/usr/bin/env python3
"""Fast CPU check of E(3) equivariance, scalar invariance and gradients."""
from __future__ import annotations
import sys
from pathlib import Path

import torch

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from src.structure.models.ca_egnn import CaEquivariantMicGNN  # noqa: E402


def main():
    torch.manual_seed(123)
    model = CaEquivariantMicGNN(n_species=5, n_n_terminal=3,
        n_c_terminal=3, width=32, layers=3, dropout=0).double().eval()
    xyz = torch.tensor([[0,0,0],[2.7,1.4,0],[4.8,2.0,1.1],
        [5.,5.4,.2],[7.5,6.1,-.9]], dtype=torch.float64)
    edges = torch.tensor([[0,1,1,2,2,3,3,4,0,3],
                          [1,0,2,1,3,2,4,3,3,0]])
    batch = {
        'aa': torch.tensor([0,4,8,9,15]), 'xyz': xyz,
        'edge_index': edges, 'edge_type': torch.tensor([0]*8 + [1]*2),
        'graph_index': torch.zeros(5, dtype=torch.long),
        'species': torch.tensor([1]), 'n_term': torch.tensor([1]),
        'c_term': torch.tensor([1]), 'chem': torch.zeros(1,5,dtype=torch.float64),
    }
    R = torch.tensor([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]],dtype=torch.float64)
    T = torch.tensor([16.,-8.,4.],dtype=torch.float64)
    with torch.no_grad():
        y0,x0 = model(batch,return_geometry=True)
        y1,x1 = model({**batch,'xyz': xyz @ R.T + T},return_geometry=True)
        y2,x2 = model({**batch,'xyz': xyz * torch.tensor([-1.,1.,1.])},return_geometry=True)
    assert torch.allclose(y0,y1,atol=1e-9,rtol=0)
    assert torch.allclose(x0 @ R.T + T,x1,atol=1e-9,rtol=0)
    assert torch.allclose(y0,y2,atol=1e-9,rtol=0)
    assert torch.allclose(x0 * torch.tensor([-1.,1.,1.]),x2,atol=1e-9,rtol=0)
    model.train()
    model(batch).square().mean().backward()
    assert all(p.grad is None or torch.isfinite(p.grad).all() for p in model.parameters())
    print('PASS: E(3) equivariance, invariant MIC output, finite gradients',flush=True)


if __name__ == '__main__':
    main()
