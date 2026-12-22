#!/usr/bin/env python3
"""Build an AF3/MIC observation table using exact DBAASP ID matches.

No peptide is redistributed between train/validation/test partitions.
Unmatched chemical variants are preserved in an exclusions audit.
"""
from pathlib import Path
import hashlib

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
MIC_FILE = ROOT / "data/processed/mic_gram_canonical_sequence_split.csv"
AF3_FILE = ROOT / "artifacts/alphafold3/af3_final_qc_manifest.csv"
OUT = ROOT / "artifacts/gnn/af3_ca"
FLAGS = [
    "n_terminal_modified", "c_terminal_modified", "c_terminal_amidated",
    "has_disulfide", "has_other_intrachain_bond",
]
COUNTS = ["disulfide_bond_count", "coordination_bond_count"]


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def require(df, fields, name):
    missing = [c for c in fields if c not in df.columns]
    if missing:
        raise ValueError(f"{name} missing columns: {missing}")


def normalized_boolean(s, label):
    x = s.astype("string").str.strip().str.lower()
    y = x.map({"true": True, "false": False, "1": True, "0": False})
    if y.isna().any():
        raise ValueError(f"{label}: unknown boolean values: {x[y.isna()].unique()[:5]}")
    return y.to_numpy(dtype=bool)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    mic = pd.read_csv(MIC_FILE, keep_default_na=False, low_memory=False,
                      dtype={"dbaasp_id": "string", "sequence": "string"})
    af3 = pd.read_csv(AF3_FILE, keep_default_na=False, low_memory=False,
                      dtype={"dbaasp_id": "string", "sequence": "string"})
    require(mic, ["dbaasp_id", "sequence", "split", "peptide_group_id",
                  "ncbi_species_taxid", "log10_mic_ug_ml", *FLAGS], "MIC")
    require(af3, ["dbaasp_id", "sequence", "gnn_screen_status", "af3_model_cif",
                  "af3_group", *FLAGS], "AF3")

    for name, df in [("MIC", mic), ("AF3", af3)]:
        for col in ["dbaasp_id", "sequence"]:
            df[col] = df[col].str.strip()
            if df[col].isna().any() or df[col].eq("").any():
                raise ValueError(f"{name}: missing {col}")
    if af3["dbaasp_id"].duplicated().any():
        raise ValueError("AF3 manifest has duplicate DBAASP IDs")
    if mic.groupby("dbaasp_id")["sequence"].nunique().gt(1).any():
        raise ValueError("A MIC DBAASP ID is assigned to multiple sequences")

    # Leakage checks use the FULL original dataset, before filtering.
    if mic.groupby("sequence")["split"].nunique().gt(1).any():
        raise ValueError("Leakage: same sequence in multiple original splits")
    if mic.groupby("peptide_group_id")["split"].nunique().gt(1).any():
        raise ValueError("Leakage: same peptide_group_id in multiple splits")
    if not set(mic["split"].astype(str).unique()) <= {"train", "val", "validation", "test"}:
        raise ValueError("Unexpected original split labels")

    # A single AF3 representative ID maps to several species MIC observations.
    metadata = ["dbaasp_id", "sequence", "gnn_screen_status", "gnn_screen_reasons",
                "af3_model_cif", "af3_group", "af3_mode", "af3_backbone_approximation",
                "af3_confidence_status", "af3_geometry_status",
                "af3_disulfide_topology_status", "main_structure_cohort", *FLAGS,
                *COUNTS]
    metadata = [c for c in metadata if c in af3.columns]
    joined = mic.merge(af3[metadata], how="left", on="dbaasp_id",
                       suffixes=("", "_af3"), validate="many_to_one", indicator=True)
    matches = joined["_merge"].eq("both")
    different_sequences = matches & joined["sequence"].ne(joined["sequence_af3"])
    if different_sequences.any():
        path = OUT / "id_sequence_mismatches.csv"
        joined.loc[different_sequences].to_csv(path, index=False)
        raise ValueError(f"DBAASP IDs with different sequences: {different_sequences.sum()}; {path}")

    selected = matches & joined["gnn_screen_status"].eq("SCREEN_PASS")
    if not selected.any():
        raise ValueError("No MIC observations match a SCREEN_PASS AF3 DBAASP ID")

    # Verify that each retained MIC record agrees with the exact-ID AF3 record.
    selected_rows = joined.loc[selected].copy()
    mismatch = np.zeros(len(selected_rows), dtype=bool)
    for flag in FLAGS:
        left = normalized_boolean(selected_rows[flag], f"MIC {flag}")
        right = normalized_boolean(selected_rows[f"{flag}_af3"], f"AF3 {flag}")
        mismatch |= left != right
    for count_col in COUNTS:
        if count_col in selected_rows and f"{count_col}_af3" in selected_rows:
            a = pd.to_numeric(selected_rows[count_col], errors="coerce")
            b = pd.to_numeric(selected_rows[f"{count_col}_af3"], errors="coerce")
            mismatch |= a.isna().to_numpy() | b.isna().to_numpy() | a.ne(b).to_numpy()
    if mismatch.any():
        path = OUT / "id_chemical_mismatches.csv"
        selected_rows.loc[mismatch].to_csv(path, index=False)
        raise ValueError(f"{mismatch.sum()} exact-ID MIC rows disagree chemically with AF3; see {path}")

    selected_rows["log10_mic_ug_ml"] = pd.to_numeric(
        selected_rows["log10_mic_ug_ml"], errors="coerce")
    if not np.isfinite(selected_rows["log10_mic_ug_ml"].to_numpy(float)).all():
        raise ValueError("Selected rows include invalid MIC labels")

    structures = selected_rows[["dbaasp_id", "sequence", "af3_model_cif"]].drop_duplicates()
    if structures["dbaasp_id"].duplicated().any():
        raise ValueError("Multiple structure paths for a DBAASP ID")
    def present(value):
        if not isinstance(value, str) or not value.strip():
            return False
        path = Path(value)
        return (path if path.is_absolute() else ROOT / path).is_file()
    missing_cif = structures.loc[~structures["af3_model_cif"].map(present)]
    if len(missing_cif):
        path = OUT / "missing_cifs.csv"
        missing_cif.to_csv(path, index=False)
        raise FileNotFoundError(f"{len(missing_cif)} missing CIF files, see {path}")

    excluded = joined.loc[~selected].copy()
    excluded["join_exclusion_reason"] = np.where(
        ~excluded["_merge"].eq("both"), "NO_MATCHING_AF3_DBAASP_ID",
        "AF3_" + excluded["gnn_screen_status"].fillna("UNKNOWN").astype(str))
    # Exclusions are not deletions from the original MIC/split source files.
    selected_rows.drop(columns=["_merge"]).to_csv(
        OUT / "af3_ca_mic_screen_pass.csv", index=False)
    excluded.drop(columns=["_merge"]).to_csv(
        OUT / "af3_ca_excluded_observations.csv", index=False)
    structures.to_csv(OUT / "af3_ca_unique_structures.csv", index=False)

    lines = [
        "# AF3 C-alpha: exact DBAASP-ID join (before graph generation)",
        f"MIC source: {MIC_FILE.relative_to(ROOT)}",
        f"MIC SHA256: {sha256(MIC_FILE)}",
        f"AF3 source: {AF3_FILE.relative_to(ROOT)}",
        f"AF3 SHA256: {sha256(AF3_FILE)}",
        f"Original MIC observations: {len(mic):,}",
        f"Original unique sequences: {mic.sequence.nunique():,}",
        f"AF3 SCREEN_PASS entries: {af3.gnn_screen_status.eq('SCREEN_PASS').sum():,}",
        f"All exact-ID matched MIC observations: {matches.sum():,}",
        f"Selected SCREEN_PASS MIC observations: {len(selected_rows):,}",
        f"Selected unique DBAASP IDs: {selected_rows.dbaasp_id.nunique():,}",
        f"Selected unique peptide sequences: {selected_rows.sequence.nunique():,}",
        f"Selected species (taxids): {selected_rows.ncbi_species_taxid.nunique():,}",
        f"Excluded / deferred observations: {len(excluded):,}",
        "", "Selected observations by ORIGINAL split:",
    ]
    for split, part in selected_rows.groupby("split", sort=True):
        lines.append(f"  {split}: {len(part):,} observations; {part.sequence.nunique():,} sequences")
    lines += ["", "Excluded/deferred MIC observations by reason:"]
    for label, count in excluded["join_exclusion_reason"].value_counts().items():
        lines.append(f"  {label}: {count:,}")
    lines += [
        "", "No peptide or group was reassigned to a different split.",
        "Other DBAASP IDs sharing a sequence are deferred, not discarded.",
        "SCREEN_PASS is structural screening, not experimental validation.",
        "No test performance metrics were calculated.",
    ]
    report = "\n".join(lines) + "\n"
    (OUT / "af3_ca_join_summary.txt").write_text(report, encoding="utf-8")
    print(report)
    print(f"Output directory: {OUT}")


if __name__ == "__main__":
    main()
