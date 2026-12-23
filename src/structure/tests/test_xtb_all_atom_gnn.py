"""CPU tests for the fixed-distance xTB all-atom GNN."""

import torch

from torch.nn import functional as F

from src.structure.models.backbone_egnn import (
    BackboneEGNNLayer,
)

from src.structure.models.xtb_all_atom_gnn import (
    FixedDistanceMessageLayer,
    AllAtomFixedDistanceMicGNN,
)

from src.structure.tests.test_xtb_all_atom_egnn import (
    batch_data,
)


def test_scalar_message_equivalence():

    torch.manual_seed(42)

    reference = BackboneEGNNLayer(
        64,
        0.15,
    ).eval()

    fixed = FixedDistanceMessageLayer(
        64,
        0.15,
    ).eval()

    state = reference.state_dict()

    fixed.load_state_dict({
        key: state[key]
        for key in fixed.state_dict()
    })

    batch = batch_data(True)

    h = torch.randn(7, 64)

    with torch.no_grad():

        expected, _ = reference(
            h,
            batch["xyz"],
            batch["edge_index"],
            batch["edge_type"],
        )

        actual = fixed(
            h,
            batch["xyz"],
            batch["edge_index"],
            batch["edge_type"],
        )

    torch.testing.assert_close(
        actual,
        expected,
        atol=1e-6,
        rtol=1e-6,
    )

    print("SCALAR_MESSAGE_EQUIVALENCE: PASS")


def test_mode(spatial):

    torch.manual_seed(42)

    model = AllAtomFixedDistanceMicGNN(
        n_species=4,
        n_n_terminal=4,
        n_c_terminal=4,
        width=64,
        layers=3,
        dropout=0.15,
    )

    batch = batch_data(spatial)
    original_xyz = batch["xyz"].clone()

    assert not any(
        "coordinate_weight" in name
        for name, _ in model.named_parameters()
    )

    model.eval()

    with torch.no_grad():

        pred = model(batch)

        assert pred.shape == (2,)
        assert torch.isfinite(pred).all()

        q, _ = torch.linalg.qr(
            torch.randn(3, 3)
        )

        if torch.det(q) < 0:
            q[:, 0] *= -1

        reflection = q.clone()
        reflection[:, 0] *= -1

        translation = torch.tensor(
            [2., -3., 5.]
        )

        for transform in (q, reflection):

            transformed = dict(batch)

            transformed["xyz"] = (
                batch["xyz"] @ transform
                + translation
            )

            torch.testing.assert_close(
                model(transformed),
                pred,
                atol=2e-5,
                rtol=2e-5,
            )

        print("RIGID_TRANSFORMATION_INVARIANCE: PASS")

        permutation = torch.randperm(7)
        inverse = torch.argsort(permutation)

        permuted = dict(batch)

        for key in (
            "atomic_number",
            "degree",
            "xyz",
            "graph_index",
        ):

            permuted[key] = batch[key][permutation]

        permuted["edge_index"] = inverse[
            batch["edge_index"]
        ]

        torch.testing.assert_close(
            model(permuted),
            pred,
            atol=2e-5,
            rtol=2e-5,
        )

        print("NODE_PERMUTATION: PASS")

    assert torch.equal(
        batch["xyz"],
        original_xyz,
    )

    print("FIXED_COORDINATES: PASS")

    model.train()

    optimizer = torch.optim.AdamW(
        model.parameters(),
        lr=1e-3,
    )

    optimizer.zero_grad(set_to_none=True)

    pred = model(batch)

    loss = F.smooth_l1_loss(
        pred,
        batch["target"],
        beta=0.5,
    )

    assert torch.isfinite(loss)

    loss.backward()

    for parameter in model.parameters():

        assert parameter.grad is not None
        assert torch.isfinite(parameter.grad).all()

    optimizer.step()

    assert all(
        torch.isfinite(p).all()
        for p in model.parameters()
    )

    print("FORWARD_BACKWARD_OPTIMIZER: PASS")

    print(
        "MODE PASS:",
        "spatial" if spatial else "bond_only",
    )


if __name__ == "__main__":

    torch.set_num_threads(1)

    test_scalar_message_equivalence()

    test_mode(False)
    test_mode(True)

    print("\nALL XTB ALL-ATOM GNN TESTS PASSED")
