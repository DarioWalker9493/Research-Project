"""Species-aware E(3)-equivariant all-atom xTB MIC model."""

from __future__ import annotations

import torch
from torch import nn

from src.structure.models.backbone_egnn import BackboneEGNNLayer


class AllAtomEquivariantMicGNN(nn.Module):

    def __init__(
        self,
        *,
        n_species: int,
        n_n_terminal: int,
        n_c_terminal: int,
        n_chem: int = 5,
        width: int = 128,
        layers: int = 3,
        dropout: float = 0.15,
        coord_step: float = 0.25,
        n_rbf: int = 16,
        rbf_max: float = 6.0,
    ):

        super().__init__()

        if layers < 1 or not 0 <= dropout < 1:
            raise ValueError("Invalid model configuration")

        # Atomic number: 1..118.
        # Index zero is reserved.
        self.atom_embedding = nn.Embedding(
            119, width, padding_idx=0
        )

        self.degree_projection = nn.Sequential(
            nn.Linear(1, width),
            nn.SiLU(),
            nn.Linear(width, width),
        )

        self.species_embedding = nn.Embedding(
            n_species, 32, padding_idx=0
        )

        self.n_terminal_embedding = nn.Embedding(
            n_n_terminal, 8, padding_idx=0
        )

        self.c_terminal_embedding = nn.Embedding(
            n_c_terminal, 8, padding_idx=0
        )

        self.layers = nn.ModuleList([
            BackboneEGNNLayer(
                width,
                dropout,
                n_rbf=n_rbf,
                rbf_max=rbf_max,
                coord_step=coord_step,
            )
            for _ in range(layers)
        ])

        self.head = nn.Sequential(
            nn.Linear(width + 32 + 8 + 8 + n_chem, width),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(width, width // 2),
            nn.SiLU(),
            nn.Linear(width // 2, 1),
        )

    def forward(
        self,
        batch: dict[str, torch.Tensor],
        return_geometry: bool = False,
    ):

        degree = torch.log1p(
            batch["degree"].float()
        ).reshape(-1, 1)

        h = (
            self.atom_embedding(batch["atomic_number"])
            + self.degree_projection(degree)
        )

        xyz = batch["xyz"]

        for layer in self.layers:

            h, xyz = layer(
                h,
                xyz,
                batch["edge_index"],
                batch["edge_type"],
            )

        n_graphs = batch["species"].numel()

        pooled = h.new_zeros(
            (n_graphs, h.shape[-1])
        )

        pooled.index_add_(
            0, batch["graph_index"], h
        )

        counts = h.new_zeros((n_graphs, 1))

        counts.index_add_(
            0,
            batch["graph_index"],
            h.new_ones((h.shape[0], 1)),
        )

        pooled = pooled / counts.clamp_min(1.0)

        features = torch.cat([
            pooled,
            self.species_embedding(batch["species"]),
            self.n_terminal_embedding(batch["n_term"]),
            self.c_terminal_embedding(batch["c_term"]),
            batch["chem"],
        ], dim=-1)

        pred = self.head(features).squeeze(-1)

        return (pred, xyz) if return_geometry else pred
