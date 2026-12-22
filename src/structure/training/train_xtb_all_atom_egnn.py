#!/usr/bin/env python3
"""Train xTB All-atom EGNN with frozen MIC splits. No test evaluation."""
from __future__ import annotations

import argparse
import copy
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import t
from torch import nn
from torch.nn import functional as F
from torch.utils.data import DataLoader

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from src.structure.models.xtb_all_atom_egnn import AllAtomEquivariantMicGNN
from src.structure.data.xtb_all_atom_dataset import (
    AllAtomObservationDataset,
    check_and_load,
    DEFAULT_LABELS,
    DEFAULT_GRAPHS,
    DEFAULT_SUMMARY,
)
from src.structure.training.train_backbone_gnn import (
    make_vocab,
    move_batch,
    eval_epoch,
    metrics,
    seed_everything,
)


def train_one(seed, args, train_frame, val_frame, archive, vocabs, out, metadata, device):
    seed_everything(seed)
    train_ds = AllAtomObservationDataset(
        train_frame, archive, graph_mode=args.graph_mode,
        species_vocab=vocabs["species"], n_vocab=vocabs["n_term"],
        c_vocab=vocabs["c_term"],
    )
    val_ds = AllAtomObservationDataset(
        val_frame, archive, graph_mode=args.graph_mode,
        species_vocab=vocabs["species"], n_vocab=vocabs["n_term"],
        c_vocab=vocabs["c_term"],
    )
    train_loader = DataLoader(train_ds, batch_size=args.batch_size, shuffle=True,
                              num_workers=0, collate_fn=train_ds.collate)
    val_loader = DataLoader(val_ds, batch_size=args.batch_size, shuffle=False,
                            num_workers=0, collate_fn=val_ds.collate)
    cfg = dict(n_species=len(vocabs["species"]),
               n_n_terminal=len(vocabs["n_term"]),
               n_c_terminal=len(vocabs["c_term"]), width=args.width,
               layers=args.layers, dropout=args.dropout,
               coord_step=args.coord_step, n_rbf=args.n_rbf,
               rbf_max=args.rbf_max)
    model = AllAtomEquivariantMicGNN(**cfg).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr,
                            weight_decay=args.weight_decay)
    best_mae = math.inf
    best_epoch = 0
    best_weights = None
    history = []
    for epoch in range(1, args.epochs + 1):
        model.train()
        total_loss, total_rows = 0.0, 0
        for batch in train_loader:
            batch = move_batch(batch, device)
            opt.zero_grad(set_to_none=True)
            pred = model(batch)
            loss = F.smooth_l1_loss(pred, batch["target"], beta=0.5)
            if not torch.isfinite(loss):
                raise ValueError(f"Nonfinite loss, seed {seed}, epoch {epoch}")
            loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            count = int(batch["target"].numel())
            total_loss += float(loss.item()) * count
            total_rows += count
        y, p, idx = eval_epoch(model, val_loader, device)
        result = metrics(y, p)
        val_mae = result["mae"]
        if not math.isfinite(val_mae):
            raise ValueError(f"Nonfinite validation MAE: seed {seed}, epoch {epoch}")
        if val_mae < best_mae - 1e-5:
            best_mae, best_epoch = val_mae, epoch
            best_weights = copy.deepcopy({
                k: v.detach().cpu() for k, v in model.state_dict().items()
            })
        history.append({"seed": seed, "epoch": epoch,
                        "train_smooth_l1": total_loss / total_rows,
                        **{f"validation_{key}": v for key, v in result.items()}})
        print(f"seed={seed} epoch={epoch:03d} train_huber={total_loss/total_rows:.4f} "
              f"val_MAE={val_mae:.4f} best={best_mae:.4f}", flush=True)
        if epoch - best_epoch >= args.patience:
            print(f"seed={seed}: early stopping after {epoch} epochs", flush=True)
            break
    assert best_weights is not None
    model.load_state_dict(best_weights)
    y, p, idx = eval_epoch(model, val_loader, device)
    result = metrics(y, p)
    checkpoint = {
        "model_state": best_weights, "model_config": cfg, "vocabs": vocabs,
        "seed": seed, "best_epoch": best_epoch, "graph_mode": args.graph_mode,
        "architecture": "xTB-AllAtom-EGNN-v1", "target": "log10_mic_ug_ml",
        "metadata": metadata,
    }
    torch.save(checkpoint, out / f"seed_{seed}.pt")
    pd.DataFrame(history).to_csv(out / f"history_seed_{seed}.csv", index=False)
    rows = val_frame.iloc[idx][[
        "dbaasp_id", "sequence", "ncbi_species_taxid",
        "peptide_group_id", "log10_mic_ug_ml",
    ]].copy()
    rows["prediction"] = p
    rows.to_csv(out / f"validation_predictions_seed_{seed}.csv", index=False)
    return {"seed": seed, "best_epoch": best_epoch, **result}, p, idx


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--graphs", type=Path, default=DEFAULT_GRAPHS)
    ap.add_argument("--graph-summary", type=Path, default=DEFAULT_SUMMARY)
    ap.add_argument("--output", type=Path)
    ap.add_argument("--graph-mode", choices=["spatial", "bond_only"],
                    default="spatial")
    ap.add_argument("--device", choices=["cpu", "cuda"], default="cuda")
    ap.add_argument("--epochs", type=int, default=100)
    ap.add_argument("--patience", type=int, default=12)
    ap.add_argument("--batch-size", type=int, default=8)
    ap.add_argument("--width", type=int, default=128)
    ap.add_argument("--layers", type=int, default=3)
    ap.add_argument("--dropout", type=float, default=0.15)
    ap.add_argument("--coord-step", type=float, default=0.25)
    ap.add_argument("--n-rbf", type=int, default=16)
    ap.add_argument("--rbf-max", type=float, default=6.0)
    ap.add_argument("--lr", type=float, default=0.001)
    ap.add_argument("--weight-decay", type=float, default=0.0001)
    ap.add_argument("--seeds", type=int, nargs="+", default=[42, 123, 456, 789, 2026])
    ap.add_argument("--pilot", action="store_true")
    args = ap.parse_args()
    if (args.epochs < 1 or args.patience < 1 or args.batch_size < 1 or
            args.width < 16 or args.layers < 1 or args.coord_step <= 0 or
            args.n_rbf < 2 or args.rbf_max <= 0 or
            not 0 <= args.dropout < 1 or args.lr <= 0 or args.weight_decay < 0 or
            len(args.seeds) != len(set(args.seeds))):
        ap.error("Invalid hyperparameters or repeated seed")
    if args.device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("No CUDA device: submit on H100 or use --device cpu")
    torch.set_num_threads(min(4, torch.get_num_threads()))
    device = torch.device(args.device)
    if device.type == "cuda":
        print("GPU:", torch.cuda.get_device_name(0), flush=True)
    df, archive, metadata = check_and_load(args.labels, args.graphs, args.graph_summary)
    train_frame = df.loc[df["split"] == "train"].copy()
    val_frame = df.loc[df["split"].isin(("validation", "val"))].copy()
    if args.pilot:
        def pilot_subset(frame, limit):

            atom_counts = frame["graph_position"].map(
                lambda i: len(archive["graphs"][int(i)]["atomic_number"])
            )

            largest = frame.loc[[atom_counts.idxmax()]]

            subset = pd.concat(
                [frame.iloc[:limit - 1], largest]
            )

            return subset.loc[
                ~subset.index.duplicated()
            ].copy()

        train_frame = pilot_subset(train_frame, 1024)
        val_frame = pilot_subset(val_frame, 256)
        print("PILOT ONLY - NOT for scientific reporting", flush=True)
    vocabs = {
        "species": make_vocab(train_frame["ncbi_species_taxid"]),
        "n_term": make_vocab(train_frame["n_terminus_name"]),
        "c_term": make_vocab(train_frame["c_terminus_name"]),
    }
    print("Unknown validation species observations:",
          int((~val_frame["ncbi_species_taxid"].isin(vocabs["species"])).sum()),
          flush=True)
    print("Training:", len(train_frame), "Validation:", len(val_frame), flush=True)
    print("Graph mode:", args.graph_mode,
          "(both modes use QC-released xTB all-atom XYZ)", flush=True)
    output = args.output or (ROOT / "artifacts/gnn/xtb_all_atom/egnn" /
                              (("pilot_" + args.graph_mode) if args.pilot
                               else args.graph_mode + "_v1"))
    output.mkdir(parents=True, exist_ok=False)
    (output / "run_config.json").write_text(json.dumps({
        **vars(args), "output": str(output), "torch_version": torch.__version__,
        "graph_sha256": metadata["graph_sha256"],
        "labels_sha256": metadata["labels_sha256"],
        "architecture": "xTB-AllAtom-EGNN-v1", "test_evaluated": False,
    }, default=str, indent=2) + "\n")
    runs, preds, indices = [], [], []
    for seed in args.seeds:
        run, prediction, index = train_one(
            seed, args, train_frame, val_frame, archive, vocabs,
            output, metadata, device
        )
        runs.append(run)
        preds.append(prediction)
        indices.append(index)
    if not all(np.array_equal(indices[0], idx) for idx in indices):
        raise ValueError("Validation row mismatch across seeds")
    pd.DataFrame(runs).to_csv(output / "validation_metrics_by_seed.csv", index=False)
    seed_maes = np.array([run["mae"] for run in runs])
    mean = float(seed_maes.mean())
    sd = float(seed_maes.std(ddof=1)) if len(runs) > 1 else None
    halfwidth = (float(t.ppf(.975, len(runs) - 1)) * sd / math.sqrt(len(runs))
                 if len(runs) > 1 else None)
    stacked = np.stack(preds)
    ensemble_pred = stacked.mean(axis=0)
    observed = val_frame.iloc[indices[0]]["log10_mic_ug_ml"].to_numpy()
    ensemble_metrics = metrics(observed, ensemble_pred)
    rows = val_frame.iloc[indices[0]][[
        "dbaasp_id", "sequence", "ncbi_species_taxid",
        "peptide_group_id", "log10_mic_ug_ml",
    ]].copy()
    rows["prediction_mean"] = ensemble_pred
    rows["prediction_sd_across_seeds"] = (
        stacked.std(axis=0, ddof=1) if len(runs) > 1 else np.nan
    )
    rows.to_csv(output / "validation_deep_ensemble_predictions.csv", index=False)
    summary = {
        "architecture": "xTB-AllAtom-EGNN-v1", "graph_mode": args.graph_mode,
        "pilot": args.pilot, "train_observations": len(train_frame),
        "validation_observations": len(val_frame), "num_seeds": len(runs),
        "mean_validation_mae": mean, "sd_validation_mae_across_seeds": sd,
        "student_t_95_ci_mean_validation_mae": (
            [mean - halfwidth, mean + halfwidth] if halfwidth is not None else None
        ),
        "ensemble_validation_metrics": ensemble_metrics,
        "test_evaluated": False, "metadata": metadata,
        "note": "Five-seed interval quantifies seed variability, not population uncertainty; "
                "hyperparameter selection on validation can cause optimism.",
    }
    (output / "validation_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    print("\n===== RESULTS =====", flush=True)
    print(json.dumps(summary, indent=2), flush=True)
    print("Saved to", output, flush=True)


if __name__ == "__main__":
    main()
