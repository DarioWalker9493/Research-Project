"""Distance-aware, C-alpha residue graph network for AMP log10-MIC regression.

Graph edges: type 0 = consecutive sequence residues; type 1 = nonadjacent
C-alpha contacts within 8 Angstrom. The 'sequence_only' ablation uses only
sequence edges at constant distance, so it is genuinely 3D-independent.
"""
from __future__ import annotations

import torch
from torch import nn
from torch.nn import functional as F


class DistanceMessageLayer(nn.Module):
    def __init__(self, width: int, rbf_count: int, dropout: float):
        super().__init__()
        self.message = nn.Sequential(
            nn.Linear(2 * width + rbf_count + 2, width),
            nn.SiLU(),
            nn.Linear(width, width),
        )
        self.update = nn.Sequential(
            nn.Linear(2 * width, width),
            nn.SiLU(),
            nn.Linear(width, width),
        )
        self.norm = nn.LayerNorm(width)
        self.drop = nn.Dropout(dropout)

    def forward(self, h, edge_index, edge_attr):
        source, target = edge_index[0], edge_index[1]
        message_input = torch.cat((h[source], h[target], edge_attr), dim=-1)
        messages = self.message(message_input)
        aggregated = torch.zeros_like(h)
        aggregated.index_add_(0, target, messages)
        counts = h.new_zeros((h.shape[0], 1))
        counts.index_add_(0, target, h.new_ones((target.numel(), 1)))
        aggregated = aggregated / counts.clamp_min(1.0)
        return self.norm(h + self.drop(self.update(torch.cat((h, aggregated), dim=-1))))


class CaMicGNN(nn.Module):
    def __init__(self, *, n_species: int, n_n_terminal: int,
                 n_c_terminal: int, n_chem: int = 5, width: int = 128,
                 layers: int = 3, dropout: float = 0.15, rbf_count: int = 16,
                 spatial_cutoff: float = 8.0):
        super().__init__()
        self.aa_embedding = nn.Embedding(20, width)
        self.species_embedding = nn.Embedding(n_species, 32, padding_idx=0)
        self.n_terminal_embedding = nn.Embedding(n_n_terminal, 8, padding_idx=0)
        self.c_terminal_embedding = nn.Embedding(n_c_terminal, 8, padding_idx=0)
        self.layers = nn.ModuleList([
            DistanceMessageLayer(width, rbf_count, dropout) for _ in range(layers)
        ])
        self.register_buffer("rbf_centres", torch.linspace(0.0, spatial_cutoff, rbf_count))
        self.rbf_width = spatial_cutoff / max(rbf_count - 1, 1)
        self.head = nn.Sequential(
            nn.Linear(width + 32 + 8 + 8 + n_chem, width),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(width, width // 2),
            nn.SiLU(),
            nn.Linear(width // 2, 1),
        )

    def forward(self, batch):
        aa = batch["aa"]
        edge_index = batch["edge_index"]
        distances = batch["edge_distance"]
        edge_types = batch["edge_type"]
        rbf = torch.exp(-0.5 * ((distances[:, None] - self.rbf_centres[None])
                                / self.rbf_width) ** 2)
        type_features = F.one_hot(edge_types.long(), num_classes=2).float()
        edge_attr = torch.cat((rbf, type_features), dim=-1)
        h = self.aa_embedding(aa)
        for layer in self.layers:
            h = layer(h, edge_index, edge_attr)
        n_graphs = batch["species"].numel()
        pooled = h.new_zeros((n_graphs, h.shape[-1]))
        pooled.index_add_(0, batch["graph_index"], h)
        counts = h.new_zeros((n_graphs, 1))
        counts.index_add_(0, batch["graph_index"], h.new_ones((h.shape[0], 1)))
        pooled = pooled / counts.clamp_min(1.0)
        features = torch.cat((
            pooled,
            self.species_embedding(batch["species"]),
            self.n_terminal_embedding(batch["n_term"]),
            self.c_terminal_embedding(batch["c_term"]),
            batch["chem"],
        ), dim=-1)
        return self.head(features).squeeze(-1)
