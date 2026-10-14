"""E(3)-equivariant C-alpha residue-graph model for AMP log10-MIC regression.

Both graph modes use AF3 C-alpha XYZ coordinates. Only the edge set changes:
spatial: sequence + nonadjacent contacts within 8 A; sequence_only: sequence
edges only (with their actual AF3 distances). Scalar MIC output is E(3)
invariant; internal coordinates update equivariantly.
"""
from __future__ import annotations

import torch
from torch import nn
from torch.nn import functional as F


class EGNNLayer(nn.Module):
    def __init__(self, width: int, dropout: float, n_rbf: int = 16,
                 coord_step: float = 0.25):
        super().__init__()
        self.coord_step = coord_step
        self.register_buffer("rbf_centres", torch.linspace(0.0, 12.0, n_rbf))
        self.rbf_width = 12.0 / max(n_rbf - 1, 1)
        self.message = nn.Sequential(
            nn.Linear(2 * width + n_rbf + 2, width), nn.SiLU(),
            nn.Linear(width, width), nn.SiLU(),
        )
        self.coordinate_weight = nn.Sequential(nn.Linear(width, 1), nn.Tanh())
        # Small initial coordinate update; geometry remains learnable.
        nn.init.normal_(self.coordinate_weight[0].weight, std=1e-3)
        nn.init.zeros_(self.coordinate_weight[0].bias)
        self.node_update = nn.Sequential(
            nn.Linear(2 * width, width), nn.SiLU(), nn.Linear(width, width)
        )
        self.norm = nn.LayerNorm(width)
        self.dropout = nn.Dropout(dropout)

    def forward(self, h, xyz, edge_index, edge_type):
        source, target = edge_index[0], edge_index[1]
        rel = xyz[source] - xyz[target]
        lengths = torch.linalg.vector_norm(rel, dim=-1)
        rbf = torch.exp(-0.5 * (
            (lengths.unsqueeze(-1) - self.rbf_centres) / self.rbf_width
        ).square())
        kinds = F.one_hot(edge_type.long(), num_classes=2).to(h.dtype)
        messages = self.message(torch.cat(
            (h[source], h[target], rbf, kinds), dim=-1
        ))
        n = h.shape[0]
        aggregated = torch.zeros_like(h)
        aggregated.index_add_(0, target, messages)
        degree = h.new_zeros((n, 1))
        degree.index_add_(0, target, h.new_ones((target.numel(), 1)))
        denom = degree.clamp_min(1.0)

        # Rotation/reflection equivariant vector messages: only displacement
        # vectors carry orientation. Use mean aggregation for stability.
        direction = rel / lengths.clamp_min(1e-7).unsqueeze(-1)
        shift = self.coord_step * self.coordinate_weight(messages) * direction
        aggregated_shift = torch.zeros_like(xyz)
        aggregated_shift.index_add_(0, target, shift)
        updated_xyz = xyz + aggregated_shift / denom
        updated_h = self.norm(h + self.dropout(self.node_update(
            torch.cat((h, aggregated / denom), dim=-1)
        )))
        return updated_h, updated_xyz


class CaEquivariantMicGNN(nn.Module):
    def __init__(self, *, n_species: int, n_n_terminal: int,
                 n_c_terminal: int, n_chem: int = 5, width: int = 128,
                 layers: int = 3, dropout: float = 0.15,
                 coord_step: float = 0.25):
        super().__init__()
        self.aa_embedding = nn.Embedding(20, width)
        self.species_embedding = nn.Embedding(n_species, 32, padding_idx=0)
        self.n_terminal_embedding = nn.Embedding(n_n_terminal, 8, padding_idx=0)
        self.c_terminal_embedding = nn.Embedding(n_c_terminal, 8, padding_idx=0)
        self.layers = nn.ModuleList([
            EGNNLayer(width, dropout, coord_step=coord_step)
            for _ in range(layers)
        ])
        self.head = nn.Sequential(
            nn.Linear(width + 32 + 8 + 8 + n_chem, width), nn.SiLU(),
            nn.Dropout(dropout), nn.Linear(width, width // 2), nn.SiLU(),
            nn.Linear(width // 2, 1),
        )

    def forward(self, batch, return_geometry: bool = False):
        h = self.aa_embedding(batch["aa"])
        xyz = batch["xyz"]
        for layer in self.layers:
            h, xyz = layer(h, xyz, batch["edge_index"], batch["edge_type"])
        n_graphs = batch["species"].numel()
        pooled = h.new_zeros((n_graphs, h.shape[-1]))
        pooled.index_add_(0, batch["graph_index"], h)
        counts = h.new_zeros((n_graphs, 1))
        counts.index_add_(0, batch["graph_index"], h.new_ones((h.shape[0], 1)))
        pooled = pooled / counts.clamp_min(1)
        features = torch.cat((
            pooled, self.species_embedding(batch["species"]),
            self.n_terminal_embedding(batch["n_term"]),
            self.c_terminal_embedding(batch["c_term"]), batch["chem"]
        ), dim=-1)
        pred = self.head(features).squeeze(-1)
        return (pred, xyz) if return_geometry else pred
