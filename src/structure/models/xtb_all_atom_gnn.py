"""Species-aware distance-invariant all-atom xTB MIC model."""

from __future__ import annotations

import torch
from torch import nn

from torch.nn import functional as F


class FixedDistanceMessageLayer(nn.Module):
    """Scalar message passing using unchanged interatomic distances."""

    def __init__(
        self,
        width,
        dropout,
        *,
        n_rbf=16,
        rbf_max=6.0,
    ):

        super().__init__()

        if width < 16 or n_rbf < 2 or rbf_max <= 0:
            raise ValueError("Invalid message layer configuration")

        self.register_buffer(
            "rbf_centres",
            torch.linspace(0.0, rbf_max, n_rbf),
        )

        self.rbf_width = float(rbf_max) / (n_rbf - 1)

        self.message = nn.Sequential(
            nn.Linear(2 * width + n_rbf + 5, width),
            nn.SiLU(),
            nn.Linear(width, width),
            nn.SiLU(),
        )

        self.node_update = nn.Sequential(
            nn.Linear(2 * width, width),
            nn.SiLU(),
            nn.Linear(width, width),
        )

        self.norm = nn.LayerNorm(width)
        self.dropout = nn.Dropout(dropout)

    def forward(
        self,
        h,
        xyz,
        edge_index,
        edge_type,
    ):

        src, dst = edge_index

        # The original xTB coordinates remain unchanged.
        rel = xyz[src] - xyz[dst]
        length = torch.linalg.vector_norm(rel, dim=-1)

        radial = torch.exp(
            -0.5 * (
                (length[:, None] - self.rbf_centres)
                / self.rbf_width
            ).square()
        )

        kind = F.one_hot(
            edge_type.long(),
            num_classes=5,
        ).to(h.dtype)

        msg = self.message(
            torch.cat(
                [h[src], h[dst], radial, kind],
                dim=-1,
            )
        )

        n = h.shape[0]

        avg_msg = torch.zeros_like(h)
        avg_msg.index_add_(0, dst, msg)

        degree = h.new_zeros((n, 1))

        degree.index_add_(
            0,
            dst,
            h.new_ones((dst.numel(), 1)),
        )

        avg_msg = avg_msg / degree.clamp_min(1.0)

        h_next = self.norm(
            h + self.dropout(
                self.node_update(
                    torch.cat([h, avg_msg], dim=-1)
                )
            )
        )

        return h_next



class AllAtomFixedDistanceMicGNN(nn.Module):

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
            FixedDistanceMessageLayer(
                width,
                dropout,
                n_rbf=n_rbf,
                rbf_max=rbf_max,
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

            h = layer(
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

        return pred
