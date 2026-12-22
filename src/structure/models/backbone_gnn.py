"""Distance-aware, atom-level AF3 backbone GNN for species-conditioned MIC.

Each residue is represented by four backbone atoms (N, CA, C, O). Directed
edges: 0=N-CA, 1=CA-C, 2=C-O, 3=C(i)-N(i+1), and 4=nonlocal contacts
from different residues separated by more than one position (<=5 Angstrom).

The model uses *distances* (rotation/translation invariant), not direction
vectors or dynamically updated coordinates; it is not equivariant.
"""
from __future__ import annotations

import torch
from torch import nn
from torch.nn import functional as F


class BackboneMessageLayer(nn.Module):
    """Residual, degree-normalized message passing with typed edges."""

    def __init__(self, width: int, rbf_count: int, dropout: float):
        super().__init__()
        self.message = nn.Sequential(
            nn.Linear(2 * width + rbf_count + 5, width),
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

    def forward(self, h: torch.Tensor, edge_index: torch.Tensor,
                edge_features: torch.Tensor) -> torch.Tensor:
        source, target = edge_index[0], edge_index[1]
        msg = self.message(torch.cat((h[source], h[target], edge_features), dim=-1))
        summed = torch.zeros_like(h)
        summed.index_add_(0, target, msg)
        degree = h.new_zeros((h.shape[0], 1))
        degree.index_add_(0, target, h.new_ones((target.numel(), 1)))
        avg = summed / degree.clamp_min(1.0)
        return self.norm(h + self.drop(self.update(torch.cat((h, avg), dim=-1))))


class BackboneMicGNN(nn.Module):
    """Peptide-backbone graph encoder with unchanged species/chemistry context."""

    def __init__(self, *, n_species: int, n_n_terminal: int,
                 n_c_terminal: int, n_chem: int = 5, width: int = 128,
                 layers: int = 3, dropout: float = 0.15,
                 rbf_count: int = 16, spatial_cutoff: float = 5.0):
        super().__init__()
        if width < 16 or layers < 1 or rbf_count < 2 or spatial_cutoff <= 0:
            raise ValueError("Invalid GNN configuration")
        self.aa_embedding = nn.Embedding(20, width)
        self.atom_embedding = nn.Embedding(4, width)
        self.species_embedding = nn.Embedding(n_species, 32, padding_idx=0)
        self.n_terminal_embedding = nn.Embedding(n_n_terminal, 8, padding_idx=0)
        self.c_terminal_embedding = nn.Embedding(n_c_terminal, 8, padding_idx=0)
        self.layers = nn.ModuleList([
            BackboneMessageLayer(width, rbf_count, dropout) for _ in range(layers)
        ])
        self.register_buffer("rbf_centres", torch.linspace(0.0, spatial_cutoff, rbf_count))
        self.rbf_width = spatial_cutoff / (rbf_count - 1)
        self.head = nn.Sequential(
            nn.Linear(width + 32 + 8 + 8 + n_chem, width),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(width, width // 2),
            nn.SiLU(),
            nn.Linear(width // 2, 1),
        )

    def forward(self, batch: dict[str, torch.Tensor]) -> torch.Tensor:
        # A scalar prediction is invariant to rotating/translating a peptide.
        d = batch["edge_distance"]
        rbf = torch.exp(-0.5 * ((d[:, None] - self.rbf_centres[None])
                               / self.rbf_width) ** 2)
        edge_type = F.one_hot(batch["edge_type"].long(), num_classes=5).to(rbf.dtype)
        edge_features = torch.cat((rbf, edge_type), dim=-1)
        h = self.aa_embedding(batch["aa"]) + self.atom_embedding(batch["atom_type"])
        for layer in self.layers:
            h = layer(h, batch["edge_index"], edge_features)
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
