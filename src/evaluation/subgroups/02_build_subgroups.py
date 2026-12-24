#!/usr/bin/env python3

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path("dataset/split/homology_split")
OUT = Path("figures/subgroups/validation/data")

DATASET = ROOT / "mic_observations.csv"
PEPTIDES = ROOT / "peptide_split_manifest.csv"

PAIRWISE = ROOT / "pairwise_identity"

XTB = Path(
    "artifacts/qm_global/final_xtb_release_v1/manifest.csv"
)

INTEGRATION = Path(
    "artifacts/homology_split/v1/"
    "dataset_integration_manifest.json"
)

GROUP = "homology_cluster_id"
TARGET = "log10_mic_ug_ml"

MIN_OBSERVATIONS = 30
MIN_PEPTIDES = 20
MIN_CLUSTERS = 10

TOP_SPECIES = 20

EXPECTED_DATASET_SHA = (
    "8fa27f4fc3e5dfc0ca5bcb8b6a1b49970"
    "bfcd081fd5931f766311d7cbb27db35"
)

EXPECTED_XTB_SHA = (
    "7e3d79f61e1e719e9165f79ed85b7f724"
    "8493a7229bfc06158f0e4398dea5f54"
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    return json.loads(path.read_text())


def boolean(series):

    values = series.str.strip().str.lower()

    assert values.isin(
        ["true", "false", "1", "0"]
    ).all()

    return values.isin(["true", "1"])


# ==================================================
# Input integrity
# ==================================================

assert sha(DATASET) == EXPECTED_DATASET_SHA
assert sha(XTB) == EXPECTED_XTB_SHA

integration = read_json(INTEGRATION)

assert integration["status"] == "PASS"

assert sha(PEPTIDES) == (
    integration["files"]["peptide_split_manifest.csv"]["sha256"]
)

df = pd.read_csv(
    DATASET,
    dtype=str,
)

train = df.loc[
    df["split"] == "train"
].copy()

val = df.loc[
    df["split"].isin(["val", "validation"])
].reset_index(drop=True).copy()

assert len(val) == 3467
assert val["sequence"].nunique() == 898
assert val[GROUP].nunique() == 336

assert df.groupby(GROUP)["split"].nunique().max() == 1

val.insert(
    0,
    "observation_index",
    np.arange(len(val)),
)

peptides = pd.read_csv(
    PEPTIDES,
    dtype=str,
)

assert peptides["peptide_id"].is_unique
assert peptides["dbaasp_id"].is_unique

peptide_lookup = peptides.set_index("dbaasp_id")

assert val["dbaasp_id"].isin(
    peptide_lookup.index
).all()

for column in [
    "sequence",
    "peptide_group_id",
    GROUP,
]:

    assert val[column].equals(
        val["dbaasp_id"].map(peptide_lookup[column])
    ), column

print("DATASET_INTEGRITY: PASS")


# ==================================================
# A. Structural classes
# ==================================================

structure_mapping = {
    "simple_backbone_unmodified":
        "Unmodified",
    "simple_backbone_terminal_modified":
        "Terminally modified",
    "disulfide":
        "Disulfide-containing",
}

val["structural_class"] = (
    val["dbaasp_id"]
    .map(peptide_lookup["af3_group"])
    .map(structure_mapping)
)

assert val["structural_class"].notna().all()


# ==================================================
# B. Peptide size
# ==================================================

length = val["sequence_length"].astype(int)

assert length.equals(
    val["sequence"].str.len()
)

val["peptide_size"] = pd.cut(
    length,
    bins=[0, 10, 20, 30, 40, 50, np.inf],
    labels=["S", "M", "L", "XL", "XXL", ">XXL"],
)


# ==================================================
# C. Terminal modifications
# ==================================================

n_mod = boolean(val["n_terminal_modified"])
c_mod = boolean(val["c_terminal_modified"])

val["terminal_modification"] = np.select(
    [
        n_mod & c_mod,
        n_mod & ~c_mod,
        ~n_mod & c_mod,
    ],
    [
        "Both termini",
        "N-terminal only",
        "C-terminal only",
    ],
    default="None",
)


# ==================================================
# D. Disulfide bond count
# ==================================================

bonds = val["disulfide_bond_count"].astype(int)

assert (bonds >= 0).all()

val["disulfide_class"] = np.where(
    bonds >= 3,
    ">=3",
    bonds.astype(str),
)


# ==================================================
# E. Molecular net charge
# ==================================================

xtb = pd.read_csv(
    XTB,
    dtype=str,
    usecols=[
        "peptide_id",
        "status",
        "provenance_status",
        "geometry_sha256",
        "charge",
    ],
)

assert xtb["peptide_id"].is_unique

xtb = xtb.set_index("peptide_id")

val_ids = val["dbaasp_id"].map(
    peptide_lookup["peptide_id"]
)

assert val_ids.isin(xtb.index).all()

assert val_ids.map(
    xtb["status"]
).str.startswith("QC_PASS").all()

assert val_ids.map(
    xtb["provenance_status"]
).eq("PASS").all()

assert val_ids.map(
    xtb["geometry_sha256"]
).equals(
    val["dbaasp_id"].map(
        peptide_lookup["geometry_sha256"]
    )
)

charge = val_ids.map(
    xtb["charge"]
).astype(float)

assert np.isfinite(charge).all()
assert (charge == np.floor(charge)).all()

val["net_charge"] = charge.astype(int)

val["charge_class"] = pd.cut(
    charge,
    bins=[-np.inf, 0, 3, 6, np.inf],
    labels=["<=0", "+1 to +3", "+4 to +6", ">=+7"],
)

print("XTB_CHARGE_ALIGNMENT: PASS")


# ==================================================
# F. MIC activity range
# ==================================================

mic = val[TARGET].astype(float)

assert np.isfinite(mic).all()

val["mic_range"] = pd.cut(
    mic,
    bins=[-np.inf, 1, 2, np.inf],
    labels=[
        "<=10",
        ">10 to 100",
        ">100",
    ],
)


# ==================================================
# G. Nearest training sequence identity
# ==================================================

qc_path = PAIRWISE / "pairwise_merge_summary.json"

assert sha(qc_path) == integration["files"][
    "pairwise_identity/pairwise_merge_summary.json"
]["sha256"]

qc = read_json(qc_path)

assert qc["status"] == "PASS"
assert qc["sequence_count"] == 8982
assert qc["pair_count"] == 40333671

assert qc["columns"] == [
    "alignment_length",
    "identical_positions",
    "aligned_non_gap_positions",
]

seq_path = PAIRWISE / "sequence_table.csv"
chunks_path = PAIRWISE / "chunks/chunk_manifest.csv"

assert sha(seq_path) == qc["sequence_table_sha256"]
assert sha(chunks_path) == qc["chunk_manifest_sha256"]

seq = pd.read_csv(
    seq_path,
    dtype={
        "peptide_id": str,
        "sequence": str,
    },
)

chunks = pd.read_csv(chunks_path)

mapping = seq.merge(
    peptides[["peptide_id", "sequence", "split"]],
    on=["peptide_id", "sequence"],
    validate="one_to_one",
).sort_values("seq_idx")

n = len(mapping)

assert n == 8982

assert np.array_equal(
    mapping["seq_idx"].to_numpy(),
    np.arange(n),
)

is_train = mapping["split"].eq(
    "train"
).to_numpy()

is_val = mapping["split"].isin(
    ["val", "validation"]
).to_numpy()

assert is_val.sum() == 898

row_starts = (
    np.arange(n, dtype=np.int64)
    * (2 * n - np.arange(n) - 1)
    // 2
)

nearest = np.full(n, -np.inf)

pair_counts = np.zeros(
    n,
    dtype=np.int64,
)

assert {
    p.name
    for p in (PAIRWISE / "results").glob("chunk_*.npy")
} == set(qc["chunk_sha256"])

total_pairs = 0

for row in chunks.itertuples(index=False):

    path = (
        PAIRWISE / "results"
        / f"chunk_{int(row.chunk_id):05d}.npy"
    )

    assert sha(path) == qc["chunk_sha256"][path.name]

    data = np.load(
        path,
        allow_pickle=False,
    )

    assert data.shape == (int(row.pair_count), 3)
    assert data.dtype == np.uint16

    assert int(row.start_pair_id) == total_pairs

    pair_ids = np.arange(
        int(row.start_pair_id),
        int(row.end_pair_id) + 1,
        dtype=np.int64,
    )

    i = np.searchsorted(
        row_starts,
        pair_ids,
        side="right",
    ) - 1

    j = i + 1 + pair_ids - row_starts[i]

    mask = (
        (is_train[i] & is_val[j])
        | (is_val[i] & is_train[j])
    )

    if mask.any():

        val_indices = np.where(
            is_val[i[mask]],
            i[mask],
            j[mask],
        )

        alignment_length = data[mask, 0].astype(float)
        identical = data[mask, 1].astype(float)

        assert (alignment_length > 0).all()
        assert (identical <= alignment_length).all()

        identity = 100 * identical / alignment_length

        assert (identity < 60).all()

        np.maximum.at(
            nearest,
            val_indices,
            identity,
        )

        np.add.at(
            pair_counts,
            val_indices,
            1,
        )

    total_pairs += len(data)

    if int(row.chunk_id) % 25 == 0:

        print(
            "Identity chunks:",
            int(row.chunk_id) + 1,
            "/",
            len(chunks),
        )

assert total_pairs == qc["pair_count"]

assert np.isfinite(nearest[is_val]).all()

assert (
    pair_counts[is_val] == is_train.sum()
).all()

identity_lookup = pd.Series(
    nearest[is_val],
    index=mapping.loc[is_val, "peptide_id"],
)

val["nearest_train_identity_pct"] = (
    val_ids.map(identity_lookup)
)

assert val["nearest_train_identity_pct"].notna().all()

val["identity_class"] = pd.cut(
    val["nearest_train_identity_pct"],
    bins=[0, 30, 40, 50, 60],
    labels=[
        "<30%",
        "30-<40%",
        "40-<50%",
        "50-<60%",
    ],
    right=False,
)

print("NEAREST_TRAIN_IDENTITY: PASS")


# ==================================================
# H. Species and Gram stain
# ==================================================

species_order = (
    train.groupby("ncbi_species")
    .size()
    .sort_index()
    .sort_values(
        ascending=False,
        kind="stable",
    )
    .index.tolist()
)

assert val["ncbi_species"].isin(species_order).all()

val["species"] = val["ncbi_species"]

val["gram_class"] = val["gram_stain"].map({
    "positive": "Gram-positive",
    "negative": "Gram-negative",
})

assert val["gram_class"].notna().all()

val["overall"] = "All peptides"


# ==================================================
# Subgroup definitions
# ==================================================

definitions = {

    "overall": [
        "All peptides",
    ],

    "species": species_order,

    "gram_class": [
        "Gram-positive",
        "Gram-negative",
    ],

    "peptide_size": [
        "S", "M", "L", "XL", "XXL", ">XXL",
    ],

    "structural_class": [
        "Unmodified",
        "Terminally modified",
        "Disulfide-containing",
    ],

    "terminal_modification": [
        "None",
        "N-terminal only",
        "C-terminal only",
        "Both termini",
    ],

    "disulfide_class": [
        "0", "1", "2", ">=3",
    ],

    "charge_class": [
        "<=0",
        "+1 to +3",
        "+4 to +6",
        ">=+7",
    ],

    "mic_range": [
        "<=10",
        ">10 to 100",
        ">100",
    ],

    "identity_class": [
        "<30%",
        "30-<40%",
        "40-<50%",
        "50-<60%",
    ],
}


# ==================================================
# Subgroup coverage and eligibility
# ==================================================

rows = []

for dimension_order, (dimension, categories) in enumerate(
    definitions.items()
):

    assert val[dimension].notna().all(), dimension

    assert val[dimension].isin(categories).all(), dimension

    for subgroup_order, subgroup in enumerate(categories):

        subset = val.loc[
            val[dimension] == subgroup
        ]

        observations = len(subset)

        unique_peptides = subset["sequence"].nunique()

        clusters = subset[GROUP].nunique()

        eligible = (
            observations >= MIN_OBSERVATIONS
            and unique_peptides >= MIN_PEPTIDES
            and clusters >= MIN_CLUSTERS
        )

        plot = (
            dimension != "species"
            or subgroup_order < TOP_SPECIES
        )

        rows.append({
            "dimension": dimension,
            "subgroup": subgroup,
            "dimension_order": dimension_order,
            "subgroup_order": subgroup_order,
            "n_observations": observations,
            "n_peptides": unique_peptides,
            "n_clusters": clusters,
            "eligible": eligible,
            "plot": plot,
        })

coverage = pd.DataFrame(rows)

for dimension in definitions:

    assert coverage.loc[
        coverage["dimension"] == dimension,
        "n_observations",
    ].sum() == len(val)


# ==================================================
# Write outputs
# ==================================================

OUT.mkdir(
    parents=True,
    exist_ok=True,
)

observations_path = OUT / "validation_subgroups.csv"
coverage_path = OUT / "subgroup_coverage.csv"
manifest_path = OUT / "subgroup_manifest.json"

for path in [
    observations_path,
    coverage_path,
    manifest_path,
]:

    assert not path.exists(), (
        f"Output already exists: {path}"
    )

val.to_csv(
    observations_path,
    index=False,
)

coverage.to_csv(
    coverage_path,
    index=False,
)

manifest = {
    "status": "PASS",
    "split": "validation",
    "test_evaluated": False,
    "dataset_sha256": EXPECTED_DATASET_SHA,
    "xtb_manifest_sha256": EXPECTED_XTB_SHA,
    "peptide_manifest_sha256": sha(PEPTIDES),
    "pairwise_summary_sha256": sha(qc_path),
    "n_observations": len(val),
    "n_peptides": val["sequence"].nunique(),
    "n_clusters": val[GROUP].nunique(),
    "minimum_observations": MIN_OBSERVATIONS,
    "minimum_peptides": MIN_PEPTIDES,
    "minimum_clusters": MIN_CLUSTERS,
    "species_plot_count": TOP_SPECIES,
    "definitions": definitions,
    "source_sha256": {
        str(DATASET): sha(DATASET),
        str(PEPTIDES): sha(PEPTIDES),
        str(XTB): sha(XTB),
        str(qc_path): sha(qc_path),
        str(seq_path): sha(seq_path),
        str(chunks_path): sha(chunks_path),
    },
    "output_sha256": {
        str(observations_path): sha(observations_path),
        str(coverage_path): sha(coverage_path),
    },
}

manifest_path.write_text(
    json.dumps(
        manifest,
        indent=2,
    ) + "\n"
)

print("\n===== SUBGROUP COVERAGE =====")

print(
    coverage.loc[
        coverage["plot"],
        [
            "dimension",
            "subgroup",
            "n_observations",
            "n_peptides",
            "n_clusters",
            "eligible",
        ],
    ].to_string(index=False)
)

print("\n===== NUMERICAL CHARACTERISTICS =====")

print(
    val[[
        "net_charge",
        "nearest_train_identity_pct",
    ]].describe()
)

print("\nSUBGROUP_DIMENSIONS:", len(definitions))
print("SUBGROUP_BUILD: PASS")
print("TEST_NOT_EVALUATED: PASS")
