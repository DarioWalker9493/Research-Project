"""CPU smoke tests for the xTB all-atom EGNN."""

import sys
from pathlib import Path

import torch
from torch.nn import functional as F

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from src.structure.models.xtb_all_atom_egnn import (
    AllAtomEquivariantMicGNN,
)


def batch_data(spatial):

    # Two graphs with different atom counts.
    xyz = torch.tensor([
        [0.0, 0.0, 0.0],
        [1.1, 0.0, 0.0],
        [0.0, 1.4, 0.0],
        [0.0, 1.4, 1.0],
        [0.0, 0.0, 0.0],
        [1.3, 0.0, 0.0],
        [1.3, 1.1, 0.0],
    ])

    bonds = [
        (0, 1), (0, 2), (2, 3),
        (4, 5), (5, 6),
    ]

    edges = bonds + [(j, i) for i, j in bonds]

    types = [0] * len(edges)

    if spatial:

        edges += [(1, 3), (3, 1)]
        types += [4, 4]

    return {
        "atomic_number": torch.tensor([6, 1, 7, 1, 6, 8, 1]),
        "degree": torch.tensor([2., 1., 2., 1., 1., 2., 1.]),
        "xyz": xyz,
        "edge_index": torch.tensor(edges).T.contiguous(),
        "edge_type": torch.tensor(types),
        "graph_index": torch.tensor([0, 0, 0, 0, 1, 1, 1]),
        "species": torch.tensor([1, 2]),
        "n_term": torch.tensor([1, 1]),
        "c_term": torch.tensor([1, 2]),
        "chem": torch.zeros((2, 5)),
        "target": torch.tensor([1.2, 2.1]),
    }


def test_mode(spatial):

    torch.manual_seed(42)

    model = AllAtomEquivariantMicGNN(
        n_species=4,
        n_n_terminal=4,
        n_c_terminal=4,
        width=64,
        layers=3,
        dropout=0.15,
    )

    batch = batch_data(spatial)

    model.eval()

    with torch.no_grad():

        pred, xyz = model(
            batch, return_geometry=True
        )

        assert pred.shape == (2,)
        assert xyz.shape == (7, 3)
        assert torch.isfinite(pred).all()

        # Rotation
        q, _ = torch.linalg.qr(torch.randn(3, 3))

        if torch.det(q) < 0:
            q[:, 0] *= -1

        # Test proper rotation and reflection.
        reflection = q.clone()
        reflection[:, 0] *= -1

        translation = torch.tensor([2., -3., 5.])

        for transform in (q, reflection):

            transformed = dict(batch)

            transformed["xyz"] = (
                batch["xyz"] @ transform + translation
            )

            pred_t, xyz_t = model(
                transformed, return_geometry=True
            )

            torch.testing.assert_close(
                pred_t, pred,
                atol=2e-5, rtol=2e-5
            )

            torch.testing.assert_close(
                xyz_t,
                xyz @ transform + translation,
                atol=2e-5, rtol=2e-5
            )

        # Node permutation and corresponding edge remapping.
        permutation = torch.randperm(7)
        inverse = torch.argsort(permutation)

        permuted = dict(batch)

        for key in (
            "atomic_number", "degree", "xyz", "graph_index"
        ):

            permuted[key] = batch[key][permutation]

        permuted["edge_index"] = inverse[
            batch["edge_index"]
        ]

        pred_p, xyz_p = model(
            permuted, return_geometry=True
        )

        torch.testing.assert_close(
            pred_p, pred,
            atol=2e-5, rtol=2e-5
        )

        torch.testing.assert_close(
            xyz_p[inverse], xyz,
            atol=2e-5, rtol=2e-5
        )

    print("INVARIANCE / EQUIVARIANCE PASS")
    print("PERMUTATION PASS")

    # Backward and optimizer step.
    model.train()

    optimizer = torch.optim.AdamW(
        model.parameters(), lr=1e-3
    )

    optimizer.zero_grad(set_to_none=True)

    pred = model(batch)

    loss = F.smooth_l1_loss(
        pred, batch["target"], beta=0.5
    )

    assert torch.isfinite(loss)

    loss.backward()

    gradients = [
        p.grad for p in model.parameters()
        if p.grad is not None
    ]

    assert gradients
    assert all(torch.isfinite(g).all() for g in gradients)
    assert model.atom_embedding.weight.grad is not None

    optimizer.step()

    assert all(
        torch.isfinite(p).all()
        for p in model.parameters()
    )

    print("FORWARD / BACKWARD / OPTIMIZER PASS")

    print(
        "MODE PASS:",
        "spatial" if spatial else "bond_only"
    )


if __name__ == "__main__":

    torch.set_num_threads(1)

    test_mode(False)
    test_mode(True)

    print("ALL XTB ALL-ATOM EGNN TESTS PASSED")
