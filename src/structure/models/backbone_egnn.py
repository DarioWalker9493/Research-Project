"""E(3)-equivariant atom-level AF3 backbone MIC model.

Each residue contributes four N/CA/C/O nodes. Both modes use real AF3 XYZ:
  bond_only: only backbone covalent edges (types 0..3)
  spatial: same bonds plus nonlocal <=5 A contacts (edge type 4).
Messages use scalar distances/types; coordinates update with relative vectors.
The scalar MIC prediction is invariant to rigid transformations/reflection.
"""
from __future__ import annotations

import torch
from torch import nn
from torch.nn import functional as F


class BackboneEGNNLayer(nn.Module):
    def __init__(self, width: int, dropout: float, *, n_rbf: int = 16,
                 rbf_max: float = 6.0, coord_step: float = 0.25):
        super().__init__()
        if width < 16 or n_rbf < 2 or rbf_max <= 0 or coord_step <= 0:
            raise ValueError("Invalid BackboneEGNNLayer configuration")
        self.coord_step = float(coord_step)
        self.register_buffer("rbf_centres", torch.linspace(0, rbf_max, n_rbf))
        self.rbf_width = float(rbf_max) / (n_rbf - 1)
        self.message = nn.Sequential(
            nn.Linear(2 * width + n_rbf + 5, width), nn.SiLU(),
            nn.Linear(width, width), nn.SiLU(),
        )
        self.coordinate_weight = nn.Sequential(nn.Linear(width, 1), nn.Tanh())
        nn.init.normal_(self.coordinate_weight[0].weight, std=1e-3)
        nn.init.zeros_(self.coordinate_weight[0].bias)
        self.node_update = nn.Sequential(
            nn.Linear(2 * width, width), nn.SiLU(), nn.Linear(width, width)
        )
        self.norm = nn.LayerNorm(width)
        self.dropout = nn.Dropout(dropout)

    def forward(self, h: torch.Tensor, xyz: torch.Tensor,
                edge_index: torch.Tensor, edge_type: torch.Tensor):
        src, dst = edge_index[0], edge_index[1]
        rel = xyz[src] - xyz[dst]
        length = torch.linalg.vector_norm(rel, dim=-1)
        radial = torch.exp(-0.5 * (
            (length[:, None] - self.rbf_centres) / self.rbf_width
        ).square())
        kind = F.one_hot(edge_type.long(), num_classes=5).to(h.dtype)
        msg = self.message(torch.cat([h[src], h[dst], radial, kind], dim=-1))
        n = h.shape[0]
        avg_msg = torch.zeros_like(h)
        avg_msg.index_add_(0, dst, msg)
        degree = h.new_zeros((n, 1))
        degree.index_add_(0, dst, h.new_ones((dst.numel(), 1)))
        norm_degree = degree.clamp_min(1.0)
        avg_msg = avg_msg / norm_degree

        # The only directional quantity is relative XYZ, so update is E(3)-equivariant.
        direction = rel / length.clamp_min(1e-7).unsqueeze(-1)
        displacement = self.coord_step * self.coordinate_weight(msg) * direction
        shift = torch.zeros_like(xyz)
        shift.index_add_(0, dst, displacement)
        xyz_next = xyz + shift / norm_degree
        h_next = self.norm(h + self.dropout(self.node_update(
            torch.cat([h, avg_msg], dim=-1)
        )))
        return h_next, xyz_next


class BackboneEquivariantMicGNN(nn.Module):
    def __init__(self, *, n_species: int, n_n_terminal: int,
                 n_c_terminal: int, n_chem: int = 5, width: int = 128,
                 layers: int = 3, dropout: float = 0.15,
                 coord_step: float = 0.25, n_rbf: int = 16,
                 rbf_max: float = 6.0):
        super().__init__()
        if layers < 1 or not 0 <= dropout < 1:
            raise ValueError("Invalid EGNN architecture hyperparameters")
        self.aa_embedding = nn.Embedding(20, width)
        self.atom_embedding = nn.Embedding(4, width)
        self.species_embedding = nn.Embedding(n_species, 32, padding_idx=0)
        self.n_terminal_embedding = nn.Embedding(n_n_terminal, 8, padding_idx=0)
        self.c_terminal_embedding = nn.Embedding(n_c_terminal, 8, padding_idx=0)
        self.layers = nn.ModuleList([
            BackboneEGNNLayer(width, dropout, n_rbf=n_rbf,
                              rbf_max=rbf_max, coord_step=coord_step)
            for _ in range(layers)
        ])
        self.head = nn.Sequential(
            nn.Linear(width + 32 + 8 + 8 + n_chem, width), nn.SiLU(),
            nn.Dropout(dropout), nn.Linear(width, width // 2), nn.SiLU(),
            nn.Linear(width // 2, 1),
        )

    def forward(self, batch: dict[str, torch.Tensor],
                return_geometry: bool = False):
        h = (self.aa_embedding(batch["aa"])
             + self.atom_embedding(batch["atom_type"]))
        xyz = batch["xyz"]
        for layer in self.layers:
            h, xyz = layer(h, xyz, batch["edge_index"], batch["edge_type"])
        n_graphs = batch["species"].numel()
        pooled = h.new_zeros((n_graphs, h.shape[-1]))
        pooled.index_add_(0, batch["graph_index"], h)
        counts = h.new_zeros((n_graphs, 1))
        counts.index_add_(0, batch["graph_index"], h.new_ones((h.shape[0], 1)))
        pooled = pooled / counts.clamp_min(1.0)
        features = torch.cat([
            pooled, self.species_embedding(batch["species"]),
            self.n_terminal_embedding(batch["n_term"]),
            self.c_terminal_embedding(batch["c_term"]), batch["chem"]
        ], dim=-1)
        pred = self.head(features).squeeze(-1)
        return (pred, xyz) if return_geometry else pred
