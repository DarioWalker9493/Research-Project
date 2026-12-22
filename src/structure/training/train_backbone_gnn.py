#!/usr/bin/env python3
"""Train AF3 atom-level backbone MIC GNN with frozen peptide-disjoint split.

Pilot (first check on CPU or GPU, NO test):
  python src/structure/training/train_backbone_gnn.py --pilot --device cpu --epochs 3 --seeds 42

GPU training (five independent seeds):
  python src/structure/training/train_backbone_gnn.py --device cuda --epochs 100 \
      --patience 12 --seeds 42 123 456 789 2026

Ablation (only covalent bonds; retains their true bond lengths):
  python src/structure/training/train_backbone_gnn.py --device cuda --graph-mode bond_only

This script NEVER loads or evaluates test observations. Checkpoints and
validation predictions are saved separately from the graph/label archives.
"""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
import math
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr, t
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from torch import nn
from torch.nn import functional as F
from torch.utils.data import DataLoader, Dataset

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from src.structure.models.backbone_gnn import BackboneMicGNN  # noqa: E402

DEFAULT_LABELS = ROOT / "artifacts/gnn/af3_ca/af3_ca_mic_screen_pass.csv"
DEFAULT_GRAPHS = ROOT / "artifacts/gnn/af3_backbone/backbone_graphs.npz"
DEFAULT_SUMMARY = ROOT / "artifacts/gnn/af3_backbone/backbone_graph_summary.json"

CHEM_FLAGS = ("n_terminal_modified", "c_terminal_modified",
              "c_terminal_amidated", "has_disulfide", "disulfide_bond_count")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def bool_array(series, label):
    as_str = series.astype("string").str.strip().str.lower()
    conv = as_str.map({"true": 1, "false": 0, "1": 1, "0": 0})
    if conv.isna().any():
        raise ValueError(f"Invalid boolean {label}: {as_str[conv.isna()].unique()[:5]}")
    return conv.to_numpy(dtype=np.float32)


def make_vocab(series: pd.Series):
    vocab = {"<UNK>": 0}
    for val in sorted({str(s) for s in series.fillna("").tolist()}):
        if val != "<UNK>":
            vocab[val] = len(vocab)
    return vocab


def check_and_load(labels: Path, graphs: Path, summary_path: Path):
    for path in (labels, graphs, summary_path):
        if not path.is_file():
            raise FileNotFoundError(path)
    summary = json.loads(summary_path.read_text())
    if not summary.get("full_production") or summary.get("graph_schema_version") != 1:
        raise ValueError("Expected final production graph archive, schema version 1")
    actual = sha256(graphs)
    if summary["output_sha256"] != actual:
        raise ValueError("Graph archive SHA256 does not match production QC summary")
    z = np.load(graphs, allow_pickle=False)
    keys = ["dbaasp_ids", "sequences", "aa_alphabet", "node_aa_index", "node_atom_type", "node_residue_index",
            "node_offsets", "edge_index", "edge_type", "edge_distance_angstrom",
            "edge_offsets", "atom_type_alphabet"]
    if any(key not in z for key in keys):
        raise ValueError("Graph archive missing keys: " + str([k for k in keys if k not in z]))
    archive = {key: z[key] for key in keys}
    z.close()
    ids = archive["dbaasp_ids"].tolist()
    sequences = archive["sequences"].tolist()
    alphabet = "".join(archive["aa_alphabet"].tolist())
    if alphabet != "ACDEFGHIKLMNPQRSTVWY":
        raise ValueError("Unexpected amino acid alphabet")
    if len(ids) != int(summary["unique_peptide_graphs"]) or len(set(ids)) != len(ids):
        raise ValueError("Unexpected / duplicate graph IDs")
    node_offsets, edge_offsets = archive["node_offsets"], archive["edge_offsets"]
    if node_offsets.shape != (len(ids) + 1,) or edge_offsets.shape != (len(ids) + 1,):
        raise ValueError("Invalid graph offsets")
    if (np.diff(node_offsets) <= 0).any() or (np.diff(edge_offsets) < 0).any():
        raise ValueError("Invalid node/edge offset monotonicity")
    if node_offsets[-1] != len(archive["node_aa_index"]):
        raise ValueError("Mismatch graph node length")
    if edge_offsets[-1] != len(archive["edge_type"]):
        raise ValueError("Mismatch graph edge length")
    if archive["edge_index"].shape != (2, len(archive["edge_type"])):
        raise ValueError("Mismatch graph edge index length")
    for i, seq in enumerate(sequences):
        if 4 * len(seq) != int(node_offsets[i + 1] - node_offsets[i]):
            raise ValueError(f"Sequence length mismatch: {ids[i]}")
        node_aas = archive["node_aa_index"][node_offsets[i]:node_offsets[i+1]]
        if not np.array_equal(node_aas, np.repeat(np.asarray([alphabet.index(a) for a in seq], dtype=np.uint8), 4)):
            # Every backbone atom inherits its residue's amino acid identity.
            raise ValueError(f"Graph node identity mismatch: {ids[i]}")
    # Atom indices and residue positions must match the frozen backbone builder.
    if archive["node_atom_type"].shape != archive["node_aa_index"].shape:
        raise ValueError("Atom type length mismatch")
    if archive["node_residue_index"].shape != archive["node_aa_index"].shape:
        raise ValueError("Residue index length mismatch")
    if archive["atom_type_alphabet"].tolist() != ["N", "CA", "C", "O"]:
        raise ValueError("Unexpected atom type alphabet")
    if len(archive["node_aa_index"]) != int(summary["total_nodes"]):
        raise ValueError("Unexpected total backbone atoms")
    for i, seq in enumerate(sequences):
        ns, ne = int(node_offsets[i]), int(node_offsets[i+1])
        if not np.array_equal(archive["node_atom_type"][ns:ne],
                              np.tile(np.arange(4, dtype=np.uint8), len(seq))):
            raise ValueError(f"Backbone atom order differs: {ids[i]}")
        if not np.array_equal(archive["node_residue_index"][ns:ne],
                              np.repeat(np.arange(len(seq), dtype=np.int32), 4)):
            raise ValueError(f"Backbone residue index differs: {ids[i]}")
    if np.any(archive["edge_type"] > 4):
        raise ValueError("Unexpected backbone edge type")
    if int(np.count_nonzero(archive["edge_type"] < 4)) != summary["directed_covalent_edges"]:
        raise ValueError("Covalent edge count mismatch")
    if int(np.count_nonzero(archive["edge_type"] == 4)) != summary["directed_spatial_edges"]:
        raise ValueError("Spatial edge count mismatch")
    if summary["spatial_cutoff_angstrom"] != 5.0:
        raise ValueError("Unexpected backbone contact cutoff")
    if archive["edge_index"].shape != (2, len(archive["edge_type"])):
        raise ValueError("Invalid directed edge shape")
    # Edge endpoint containment: zero tolerance for cross-graph connections.
    for i in range(len(ids)):
        local_edge = archive["edge_index"][:, edge_offsets[i]:edge_offsets[i+1]]
        if local_edge.size and (local_edge.min() < node_offsets[i] or
                                local_edge.max() >= node_offsets[i+1]):
            raise ValueError(f"Edges connect outside graph: {ids[i]}")
    if not np.isfinite(archive["edge_distance_angstrom"]).all() or (archive["edge_distance_angstrom"] <= 0).any():
        raise ValueError("Non-finite/nonpositive graph distances")

    df = pd.read_csv(labels, keep_default_na=False, dtype={"dbaasp_id": "string", "sequence": "string",
                                                      "ncbi_species_taxid": "string"})
    required = {"dbaasp_id", "sequence", "split", "peptide_group_id", "ncbi_species_taxid",
                "log10_mic_ug_ml", "n_terminus_name", "c_terminus_name", *CHEM_FLAGS}
    if required - set(df.columns):
        raise ValueError(f"Missing MIC columns: {sorted(required - set(df.columns))}")
    if set(df["split"].unique()) - {"train", "validation", "val", "test"}:
        raise ValueError("Unexpected split values")
    if df.groupby("sequence")["split"].nunique().gt(1).any():
        raise ValueError("Leakage: sequence in multiple splits")
    if df.groupby("peptide_group_id")["split"].nunique().gt(1).any():
        raise ValueError("Leakage: peptide_group_id in multiple splits")
    if df.groupby("dbaasp_id")["split"].nunique().gt(1).any():
        raise ValueError("Leakage: DBAASP ID in multiple splits")
    if df.groupby("dbaasp_id")["sequence"].nunique().gt(1).any():
        raise ValueError("DBAASP ID with more than one sequence")
    id_to_pos = {pid: i for i, pid in enumerate(ids)}
    absent = set(df["dbaasp_id"].tolist()) - set(id_to_pos)
    if absent:
        raise ValueError(f"MIC rows refer to {len(absent)} unrepresented graph IDs")
    per_id_sequence = df.groupby("dbaasp_id")["sequence"].first()
    for pid, seq in per_id_sequence.items():
        if sequences[id_to_pos[pid]] != seq:
            raise ValueError(f"MIC/AF3 sequence disagreement: {pid}")
    for col in ("n_terminal_modified", "c_terminal_modified", "c_terminal_amidated", "has_disulfide"):
        df[col] = bool_array(df[col], col)
    df["disulfide_bond_count"] = pd.to_numeric(df["disulfide_bond_count"], errors="raise")
    df["log10_mic_ug_ml"] = pd.to_numeric(df["log10_mic_ug_ml"], errors="raise")
    if not np.isfinite(df["log10_mic_ug_ml"]).all():
        raise ValueError("Nonfinite MIC target")
    for col in (*CHEM_FLAGS, "n_terminus_name", "c_terminus_name"):
        if df.groupby("dbaasp_id")[col].nunique().gt(1).any():
            raise ValueError(f"Same DBAASP ID with different chemical annotation: {col}")
    df["graph_position"] = df["dbaasp_id"].map(id_to_pos).astype(int)
    if (df["split"] == "train").sum() == 0 or df["split"].isin(["val", "validation"]).sum() == 0:
        raise ValueError("Empty train or validation data")
    print(f"Graph archive verified: {len(ids):,} graphs, {len(archive['node_aa_index']):,} nodes, "
          f"{len(archive['edge_type']):,} directed edges", flush=True)
    print(f"MIC join verified: {len(df):,} observations; splits: {df['split'].value_counts().to_dict()}", flush=True)
    return df, archive, {"graph_sha256": actual, "labels_sha256": sha256(labels), "graph_summary": summary}


class BackboneObservationDataset(Dataset):
    def __init__(self, frame: pd.DataFrame, archive: dict, *, graph_mode: str,
                 species_vocab: dict, n_vocab: dict, c_vocab: dict):
        self.frame = frame.reset_index(drop=True)
        self.archive = archive
        self.graph_mode = graph_mode
        self.graph_positions = self.frame["graph_position"].to_numpy(dtype=np.int64)
        self.species = [species_vocab.get(str(x), 0) for x in self.frame["ncbi_species_taxid"]]
        self.n_term = [n_vocab.get(str(x), 0) for x in self.frame["n_terminus_name"]]
        self.c_term = [c_vocab.get(str(x), 0) for x in self.frame["c_terminus_name"]]
        self.chem = np.stack([
            self.frame[col].to_numpy(dtype=np.float32) for col in CHEM_FLAGS
        ], axis=1)
        # Count is not a binary value; log1p dampens long tails.
        self.chem[:, -1] = np.log1p(self.chem[:, -1])
        self.y = self.frame["log10_mic_ug_ml"].to_numpy(dtype=np.float32)

    def __len__(self):
        return len(self.frame)

    def __getitem__(self, index):
        return index

    def collate(self, indices):
        a = self.archive
        global_aa, global_atom, global_ei, global_dist, global_type, global_graph = [], [], [], [], [], []
        position = 0
        for batch_i, idx in enumerate(indices):
            gi = int(self.graph_positions[idx])
            ns, ne = (int(v) for v in a["node_offsets"][gi:gi+2])
            es, ee = (int(v) for v in a["edge_offsets"][gi:gi+2])
            n = ne - ns
            edge = a["edge_index"][:, es:ee] - ns
            types = a["edge_type"][es:ee]
            distances = a["edge_distance_angstrom"][es:ee]
            if self.graph_mode == "bond_only":
                keep = types < 4
                edge = edge[:, keep]
                types = types[keep]
                distances = distances[keep]
            global_aa.append(a["node_aa_index"][ns:ne])
            global_atom.append(a["node_atom_type"][ns:ne])
            global_ei.append(edge.astype(np.int64) + position)
            global_type.append(types.astype(np.int64))
            global_dist.append(distances.astype(np.float32))
            global_graph.append(np.full(n, batch_i, dtype=np.int64))
            position += n
        return {
            "aa": torch.from_numpy(np.concatenate(global_aa).astype(np.int64)),
            "atom_type": torch.from_numpy(np.concatenate(global_atom).astype(np.int64)),
            "edge_index": torch.from_numpy(np.concatenate(global_ei, axis=1)),
            "edge_type": torch.from_numpy(np.concatenate(global_type)),
            "edge_distance": torch.from_numpy(np.concatenate(global_dist)),
            "graph_index": torch.from_numpy(np.concatenate(global_graph)),
            "species": torch.tensor([self.species[i] for i in indices], dtype=torch.long),
            "n_term": torch.tensor([self.n_term[i] for i in indices], dtype=torch.long),
            "c_term": torch.tensor([self.c_term[i] for i in indices], dtype=torch.long),
            "chem": torch.from_numpy(self.chem[indices].copy()),
            "target": torch.from_numpy(self.y[indices].copy()),
            "row_number": torch.tensor(indices, dtype=torch.long),
        }


def move_batch(batch: dict, device):
    return {key: val.to(device, non_blocking=True) for key, val in batch.items()}


def eval_epoch(model, loader, device):
    model.eval()
    all_y, all_pred, all_indices = [], [], []
    with torch.inference_mode():
        for batch in loader:
            batch = move_batch(batch, device)
            yhat = model(batch)
            all_y.append(batch["target"].cpu().numpy())
            all_pred.append(yhat.cpu().numpy())
            all_indices.append(batch["row_number"].cpu().numpy())
    return (np.concatenate(all_y), np.concatenate(all_pred),
            np.concatenate(all_indices))


def metrics(y, pred):
    rho = spearmanr(y, pred).statistic if len(y) >= 3 else math.nan
    return {
        "mae": float(mean_absolute_error(y, pred)),
        "rmse": float(np.sqrt(mean_squared_error(y, pred))),
        "r2": float(r2_score(y, pred)) if len(y) >= 2 else math.nan,
        "spearman": float(rho),
    }


def seed_everything(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def train_one_seed(*, seed, args, frame_train, frame_val, archive, vocabs, output, metadata, device):
    seed_everything(seed)
    train_ds = BackboneObservationDataset(frame_train, archive, graph_mode=args.graph_mode,
                                    species_vocab=vocabs["species"], n_vocab=vocabs["n_term"],
                                    c_vocab=vocabs["c_term"])
    val_ds = BackboneObservationDataset(frame_val, archive, graph_mode=args.graph_mode,
                                  species_vocab=vocabs["species"], n_vocab=vocabs["n_term"],
                                  c_vocab=vocabs["c_term"])
    train_loader = DataLoader(train_ds, batch_size=args.batch_size, shuffle=True,
                              num_workers=0, collate_fn=train_ds.collate)
    val_loader = DataLoader(val_ds, batch_size=args.batch_size, shuffle=False,
                            num_workers=0, collate_fn=val_ds.collate)
    model = BackboneMicGNN(n_species=len(vocabs["species"]), n_n_terminal=len(vocabs["n_term"]),
                     n_c_terminal=len(vocabs["c_term"]), width=args.width, layers=args.layers,
                     dropout=args.dropout).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=args.weight_decay)
    best_mae, best_epoch, best_state = math.inf, -1, None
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
                raise ValueError(f"Nonfinite loss: seed={seed} epoch={epoch}")
            loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            total_loss += float(loss.item()) * int(batch["target"].numel())
            total_rows += int(batch["target"].numel())
        y_val, p_val, val_index = eval_epoch(model, val_loader, device)
        result = metrics(y_val, p_val)
        val_mae = result["mae"]
        if not math.isfinite(val_mae):
            raise ValueError(f"Nonfinite validation MAE: seed={seed} epoch={epoch}")
        improved = val_mae < best_mae - 1e-5
        if improved:
            best_mae = val_mae
            best_epoch = epoch
            best_state = copy.deepcopy({k: v.detach().cpu() for k, v in model.state_dict().items()})
        history.append({"seed": seed, "epoch": epoch,
                        "train_smooth_l1": total_loss / total_rows,
                        **{f"validation_{k}": v for k, v in result.items()}})
        print(f"seed={seed} epoch={epoch:03d} train_huber={total_loss / total_rows:.4f} "
              f"val_MAE={val_mae:.4f} best={best_mae:.4f}", flush=True)
        if epoch - best_epoch >= args.patience:
            print(f"seed={seed}: early stopping after {epoch} epochs", flush=True)
            break
    assert best_state is not None
    model.load_state_dict(best_state)
    y_val, p_val, val_index = eval_epoch(model, val_loader, device)
    result = metrics(y_val, p_val)
    checkpoint = {
        "model_state": best_state,
        "model_config": {"width": args.width, "layers": args.layers, "dropout": args.dropout,
                         "n_species": len(vocabs["species"]),
                         "n_n_terminal": len(vocabs["n_term"]),
                         "n_c_terminal": len(vocabs["c_term"])},
        "vocabs": vocabs,
        "seed": seed,
        "best_epoch": best_epoch,
        "architecture": "AF3-Backbone-Contact-GNN-v1",
        "graph_mode": args.graph_mode,
        "target": "log10_mic_ug_ml",
        "metadata": metadata,
    }
    torch.save(checkpoint, output / f"seed_{seed}.pt")
    pd.DataFrame(history).to_csv(output / f"history_seed_{seed}.csv", index=False)
    validation = frame_val.iloc[val_index][["dbaasp_id", "sequence", "ncbi_species_taxid",
                                         "peptide_group_id", "log10_mic_ug_ml"]].copy()
    validation["prediction"] = p_val
    validation.to_csv(output / f"validation_predictions_seed_{seed}.csv", index=False)
    return {"seed": seed, "best_epoch": best_epoch, **result}, p_val, val_index


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    parser.add_argument("--graphs", type=Path, default=DEFAULT_GRAPHS)
    parser.add_argument("--graph-summary", type=Path, default=DEFAULT_SUMMARY)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--graph-mode", choices=["spatial", "bond_only"], default="spatial")
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cuda")
    parser.add_argument("--epochs", type=int, default=100)
    parser.add_argument("--patience", type=int, default=12)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--width", type=int, default=128)
    parser.add_argument("--layers", type=int, default=3)
    parser.add_argument("--dropout", type=float, default=0.15)
    parser.add_argument("--lr", type=float, default=0.001)
    parser.add_argument("--weight-decay", type=float, default=0.0001)
    parser.add_argument("--seeds", type=int, nargs="+", default=[42, 123, 456, 789, 2026])
    parser.add_argument("--pilot", action="store_true", help="Restrict to 1024 train and 256 val rows")
    args = parser.parse_args()
    if args.epochs < 1 or args.patience < 1 or args.batch_size < 1 or args.width < 16 or args.layers < 1 or not 0 <= args.dropout < 1 or args.lr <= 0 or args.weight_decay < 0:
        parser.error("Invalid training configuration")
    if len(set(args.seeds)) != len(args.seeds):
        parser.error("Seeds must be distinct")
    if args.device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA not available: run inside a GPU allocation, or pass --device cpu")
    device = torch.device(args.device)
    if args.device == "cuda":
        print("GPU:", torch.cuda.get_device_name(0), flush=True)
    torch.set_num_threads(min(4, torch.get_num_threads()))
    df, archive, metadata = check_and_load(args.labels, args.graphs, args.graph_summary)
    frame_train = df.loc[df["split"] == "train"].copy()
    frame_val = df.loc[df["split"].isin(("validation", "val"))].copy()
    # Do not even create a test DataLoader or touch held-out labels.
    if args.pilot:
        frame_train = frame_train.iloc[:1024].copy()
        frame_val = frame_val.iloc[:256].copy()
        print("PILOT: subset only; metrics NOT suitable for scientific reporting", flush=True)
    # Learn categorical vocabularies from TRAIN only (with one reserved UNK index).
    vocabs = {
        "species": make_vocab(frame_train["ncbi_species_taxid"]),
        "n_term": make_vocab(frame_train["n_terminus_name"]),
        "c_term": make_vocab(frame_train["c_terminus_name"]),
    }
    print("Validation species not in TRAIN:",
          sum(~frame_val["ncbi_species_taxid"].isin(vocabs["species"])), flush=True)
    print("Training rows:", len(frame_train), "Validation rows:", len(frame_val), flush=True)
    output = args.output or (ROOT / "artifacts/gnn/af3_backbone" /
                              ("pilot_" + args.graph_mode if args.pilot else args.graph_mode + "_v1"))
    output.mkdir(parents=True, exist_ok=True)
    (output / "run_config.json").write_text(json.dumps({
        **vars(args), "labels": str(args.labels), "graphs": str(args.graphs),
        "graph_summary": str(args.graph_summary), "output": str(output),
        "graph_sha256": metadata["graph_sha256"],
        "labels_sha256": metadata["labels_sha256"],
        "torch_version": torch.__version__,
        "device": str(device), "cuda_device_name": torch.cuda.get_device_name(0) if args.device == "cuda" else None,
    }, indent=2, default=str) + "\n")
    runs, preds, indices = [], [], []
    for seed in args.seeds:
        row, prediction, val_index = train_one_seed(
            seed=seed, args=args, frame_train=frame_train, frame_val=frame_val,
            archive=archive, vocabs=vocabs, output=output, metadata=metadata, device=device)
        runs.append(row)
        preds.append(prediction)
        indices.append(val_index)
    pd.DataFrame(runs).to_csv(output / "validation_metrics_by_seed.csv", index=False)
    mae = np.asarray([r["mae"] for r in runs], dtype=float)
    n = len(mae)
    mean = float(mae.mean())
    std = float(mae.std(ddof=1)) if n > 1 else None
    crit = float(t.ppf(0.975, n - 1)) if n > 1 else None
    halfwidth = crit * std / math.sqrt(n) if n > 1 else None
    if not all(np.array_equal(indices[0], idx) for idx in indices):
        raise ValueError("Validation row order differs across seeds")
    averaged_predictions = np.mean(np.stack(preds, axis=0), axis=0)
    ensemble_metrics = metrics(frame_val.iloc[indices[0]]["log10_mic_ug_ml"].to_numpy(),
                               averaged_predictions)
    ensemble_rows = frame_val.iloc[indices[0]][["dbaasp_id", "sequence", "ncbi_species_taxid",
                                               "peptide_group_id", "log10_mic_ug_ml"]].copy()
    ensemble_rows["prediction_mean"] = averaged_predictions
    ensemble_rows["prediction_sd_across_seeds"] = (
        np.std(np.stack(preds, axis=0), axis=0, ddof=1) if n > 1 else np.nan)
    ensemble_rows.to_csv(output / "validation_deep_ensemble_predictions.csv", index=False)
    summary = {
        "architecture": "AF3-Backbone-Contact-GNN-v1",
        "graph_mode": args.graph_mode,
        "pilot": args.pilot,
        "train_observations": len(frame_train),
        "validation_observations": len(frame_val),
        "num_seeds": n,
        "mean_validation_mae": mean,
        "sd_validation_mae_across_seeds": std,
        "student_t_95_ci_mean_validation_mae": [mean-halfwidth, mean+halfwidth] if n > 1 else None,
        "student_t_ci_assumption": "Independence and approximate normality of seed-level MAEs; same fixed validation set",
        "ensemble_validation_metrics": ensemble_metrics,
        "test_evaluated": False,
        "note": "Variation over training seeds is not a confidence interval for peptide-population generalization; validation-selected epochs may be optimistic",
        "metadata": metadata,
    }
    (output / "validation_summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n")
    print("\n===== RESULTS =====", flush=True)
    print(json.dumps(summary, indent=2, default=str), flush=True)
    print("Saved to", output, flush=True)

if __name__ == "__main__":
    main()
