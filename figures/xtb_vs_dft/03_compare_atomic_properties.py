#!/usr/bin/env python3

import hashlib
import json
import time
import tempfile

from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import rankdata


START = time.monotonic()

ROOT = Path("figures/xtb_vs_dft/data")
OUT = ROOT / "atomic_comparison"

RELEASES = {
    "dft": Path("dataset/dft/features"),
    "xtb": Path("dataset/xtb/singlepoint/features"),
}

EXPECTED_PEPTIDES = 8982
EXPECTED_ATOMS = 3012016

ATOMIC = "atomic/atomic_features.csv.gz"
BONDS = "bonds/mayer_bond_orders.csv.gz"

BIN_WIDTH = 0.01


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def corr(x, y):
    if len(x) < 2 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return np.nan

    return float(np.corrcoef(x, y)[0, 1])


def statistics(x, y):

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    if not len(x):
        return {"n": 0}

    d = y - x

    return {
        "n": len(x),
        "dft_mean": float(x.mean()),
        "xtb_mean": float(y.mean()),
        "pearson_r": corr(x, y),
        "spearman_rho": corr(rankdata(x), rankdata(y)),
        "bias": float(d.mean()),
        "mae": float(np.abs(d).mean()),
        "rmse": float(np.sqrt(np.mean(d**2))),
    }


def density(x, y, **labels):

    bins = pd.DataFrame({
        "dft_bin": np.floor(
            np.asarray(x) / BIN_WIDTH
        ).astype(int),
        "xtb_bin": np.floor(
            np.asarray(y) / BIN_WIDTH
        ).astype(int),
    })

    result = (
        bins.value_counts(sort=False)
        .rename("count")
        .reset_index()
    )

    result["dft_value"] = (
        result.pop("dft_bin") + 0.5
    ) * BIN_WIDTH

    result["xtb_value"] = (
        result.pop("xtb_bin") + 0.5
    ) * BIN_WIDTH

    for k, v in labels.items():
        result[k] = v

    assert result["count"].sum() == len(x)

    return result


assert not OUT.exists(), "Output directory already exists"

print("===== RELEASE INTEGRITY =====", flush=True)

release_summaries = {}
release_hashes = {}

for method, path in RELEASES.items():

    checksums = path / "manifests/SHA256SUMS"

    expected = {
        line.split(maxsplit=1)[1].strip(): line.split()[0]
        for line in checksums.read_text().splitlines()
    }

    for name in (
        ATOMIC,
        BONDS,
        "molecular/molecular_features.csv",
        "manifests/qc_summary.json",
        "manifests/extraction_manifest.csv",
    ):

        assert sha(path / name) == expected[name], name

        print(
            "PASS:", method, name,
            flush=True,
        )

    summary = json.loads(
        (path / "manifests/qc_summary.json").read_text()
    )

    assert summary["status"] == "PASS"
    assert summary["production_population"] == EXPECTED_PEPTIDES
    assert summary["atomic_records"] == EXPECTED_ATOMS

    release_summaries[method] = summary
    release_hashes[method] = sha(checksums)


print("\n===== MOLECULAR METADATA =====", flush=True)

parent = json.loads(
    (ROOT / "summary.json").read_text()
)

assert parent["status"] == "PASS"
assert parent["geometry_match"] == "PASS"

paired_path = ROOT / "paired_molecular_properties.csv"

assert sha(paired_path) == parent["output_sha256"][paired_path.name]

metadata = pd.read_csv(paired_path).set_index(
    "peptide_id",
    verify_integrity=True,
)

assert len(metadata) == EXPECTED_PEPTIDES
assert metadata.atom_count.sum() == EXPECTED_ATOMS


print("\n===== ATOMIC CHARGES =====", flush=True)

keys = ["peptide_id", "atom_index", "element"]

schemes = ["mulliken", "loewdin"]

columns = keys + [
    f"{s}_charge" for s in schemes
]

atomic = {}

for method, path in RELEASES.items():

    a = pd.read_csv(
        path / ATOMIC,
        usecols=columns,
    )

    assert len(a) == EXPECTED_ATOMS
    assert not a.isna().any().any()

    assert not a.duplicated(
        ["peptide_id", "atom_index"]
    ).any()

    counts = a.groupby("peptide_id").size()

    assert set(counts.index) == set(metadata.index)

    assert counts.reindex(metadata.index).eq(
        metadata.atom_count
    ).all()

    for scheme in schemes:

        col = f"{scheme}_charge"

        assert np.isfinite(a[col]).all()

        sums = a.groupby("peptide_id")[col].sum()

        residual = (
            sums.reindex(metadata.index)
            - metadata.charge
        ).abs()

        tolerance = (
            5e-7 * metadata.atom_count + 1e-5
            if method == "dft"
            else 1e-4
        )

        assert (residual <= tolerance).all()

        print(
            method,
            scheme,
            "max charge residual:",
            residual.max(),
            flush=True,
        )

    atomic[method] = a


a = atomic["dft"].merge(
    atomic["xtb"],
    on=keys,
    how="inner",
    validate="one_to_one",
    suffixes=("_dft", "_xtb"),
)

assert len(a) == EXPECTED_ATOMS

del atomic

print("IDENTICAL_ATOM_PAIRING: PASS", flush=True)

charge_stats = []
charge_density = []
peptide_stats = []

for scheme in schemes:

    dx = f"{scheme}_charge_dft"
    tx = f"{scheme}_charge_xtb"

    groups = [("All", a)] + list(
        a.groupby("element", sort=True)
    )

    for element, g in groups:

        labels = {
            "scheme": scheme,
            "element": element,
        }

        charge_stats.append({
            **labels,
            **statistics(g[dx], g[tx]),
        })

        charge_density.append(
            density(g[dx], g[tx], **labels)
        )

    for pid, g in a.groupby("peptide_id", sort=False):

        peptide_stats.append({
            "peptide_id": pid,
            "structural_class":
                metadata.loc[pid, "structural_class"],
            "scheme": scheme,
            **statistics(g[dx], g[tx]),
        })


del a

charge_stats = pd.DataFrame(charge_stats)
peptide_stats = pd.DataFrame(peptide_stats)

assert len(peptide_stats) == EXPECTED_PEPTIDES * 2

print(
    charge_stats.round(4).to_string(index=False),
    flush=True,
)


print("\n===== MAYER BOND ORDERS =====", flush=True)

bond_tables = {}

for method, path in RELEASES.items():

    b = pd.read_csv(path / BONDS)

    assert len(b) == release_summaries[method]["bond_records"]
    assert not b.isna().any().any()
    assert np.isfinite(b.mayer_bond_order).all()

    assert set(b.peptide_id) == set(metadata.index)

    assert (b.atom_i != b.atom_j).all()

    swap = b.atom_i > b.atom_j

    b.loc[swap, ["atom_i", "atom_j"]] = (
        b.loc[swap, ["atom_j", "atom_i"]].to_numpy()
    )

    b.loc[swap, ["element_i", "element_j"]] = (
        b.loc[swap, ["element_j", "element_i"]].to_numpy()
    )

    assert not b.duplicated([
        "peptide_id", "atom_i", "atom_j"
    ]).any()

    assert np.allclose(
        b.print_threshold,
        0.1,
        rtol=0,
        atol=1e-8,
    )

    tolerance = 0.000051 if method == "dft" else 1e-8

    assert (
        b.mayer_bond_order.abs()
        >= b.print_threshold - tolerance
    ).all()

    bond_tables[method] = b.drop(columns="print_threshold")


b = bond_tables["dft"].merge(
    bond_tables["xtb"],
    on=[
        "peptide_id",
        "atom_i",
        "atom_j",
        "element_i",
        "element_j",
    ],
    how="outer",
    validate="one_to_one",
    suffixes=("_dft", "_xtb"),
    indicator=True,
)

del bond_tables

assert not b.duplicated([
    "peptide_id", "atom_i", "atom_j"
]).any()

b["element_pair"] = np.where(
    b.element_i <= b.element_j,
    b.element_i + "-" + b.element_j,
    b.element_j + "-" + b.element_i,
)

bond_stats = []
bond_density = []
coverage = []


def coverage_stats(g):

    counts = g["_merge"].value_counts()

    both = int(counts.get("both", 0))
    dft_only = int(counts.get("left_only", 0))
    xtb_only = int(counts.get("right_only", 0))

    assert both + dft_only + xtb_only == len(g)

    return {
        "common": both,
        "dft_only": dft_only,
        "xtb_only": xtb_only,
        "union": len(g),
        "jaccard": both / len(g),
    }


for pair, g in [("All", b)] + list(
    b.groupby("element_pair", sort=True)
):

    c = g[g["_merge"] == "both"]

    coverage.append({
        "element_pair": pair,
        **coverage_stats(g),
    })

    bond_stats.append({
        "element_pair": pair,
        **statistics(
            c.mayer_bond_order_dft,
            c.mayer_bond_order_xtb,
        ),
    })

    if len(c):

        bond_density.append(
            density(
                c.mayer_bond_order_dft,
                c.mayer_bond_order_xtb,
                element_pair=pair,
            )
        )


coverage = pd.DataFrame(coverage)
bond_stats = pd.DataFrame(bond_stats)

print("\n===== BOND COVERAGE =====")
print(coverage.round(4).to_string(index=False))

print("\n===== COMMON BOND ORDER STATISTICS =====")
print(bond_stats.round(4).to_string(index=False))


print("\n===== WRITING RESULTS =====", flush=True)

tmp = Path(tempfile.mkdtemp(
    prefix=".atomic_comparison_",
    dir=ROOT,
))

tables = {
    "atomic_charge_statistics.csv": charge_stats,
    "atomic_charge_density.csv": pd.concat(
        charge_density, ignore_index=True
    ),
    "atomic_charge_per_peptide.csv": peptide_stats,
    "mayer_bond_statistics.csv": bond_stats,
    "mayer_bond_density.csv": pd.concat(
        bond_density, ignore_index=True
    ),
    "mayer_bond_coverage.csv": coverage,
}

for name, table in tables.items():
    table.to_csv(tmp / name, index=False)

summary = {
    "status": "PASS",
    "peptides": EXPECTED_PEPTIDES,
    "matched_atoms": EXPECTED_ATOMS,
    "difference_definition": "XTB_MINUS_DFT",
    "bond_comparison": "COMMON_PRINTED_PAIRS_ONLY",
    "bond_print_threshold": 0.1,
    "density_bin_width": BIN_WIDTH,
    "release_sha256": release_hashes,
    "molecular_comparison_sha256": sha(ROOT / "summary.json"),
    "script_sha256": sha(Path(__file__)),
    "elapsed_seconds": round(time.monotonic() - START, 3),
}

(tmp / "summary.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

(tmp / "SHA256SUMS").write_text(
    "".join(
        f"{sha(p)}  {p.name}\n"
        for p in sorted(tmp.iterdir())
        if p.is_file()
    )
)

tmp.rename(OUT)

print(json.dumps(summary, indent=2))

print("XTB_DFT_ATOMIC_COMPARISON: PASS")
