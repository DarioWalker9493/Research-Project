#!/usr/bin/env python3

"""Paired comparison of validated GFN2-xTB and DFT electronic properties."""

import hashlib
import json

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]

DFT = ROOT / "dataset/dft/features"
XTB = ROOT / "dataset/xtb/singlepoint/features"

DM = (
    ROOT / "src/qm/xTB_DFT_production/manifests"
    / "dft_production_manifest.csv"
)

XM = (
    ROOT / "src/qm/xtb_singlepoint/manifests"
    / "xtb_singlepoint_manifest.csv"
)

MASTER = (
    ROOT / "dataset/split/homology_split"
    / "master_population.csv"
)

AF3 = ROOT / "figures/af3/data/af3_structural_assessment.csv"

OUT = ROOT / "figures/xtb_vs_dft/data"

EXPECTED = 8982

CLASSES = {
    "Unmodified": 3427,
    "Terminally modified": 4567,
    "Disulfide-containing": 988,
}

DESCRIPTORS = [
    "homo_eV",
    "lumo_eV",
    "homo_lumo_gap_eV",
    "dipole_magnitude_D",
    "mulliken_min",
    "mulliken_max",
    "mulliken_std",
    "mulliken_abs_mean",
    "loewdin_min",
    "loewdin_max",
    "loewdin_std",
    "loewdin_abs_mean",
]


def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def indexed(df):
    need(len(df) == EXPECTED, "Population mismatch")
    need(df.peptide_id.notna().all(), "Missing peptide IDs")
    need(df.peptide_id.is_unique, "Duplicate peptide IDs")
    return df.set_index("peptide_id").sort_index()


def load_release(base):

    checksums = {}

    for line in (
        base / "manifests/SHA256SUMS"
    ).read_text().splitlines():

        digest, name = line.split(maxsplit=1)
        checksums[name.lstrip("*")] = digest

    for name in [
        "manifests/qc_summary.json",
        "manifests/extraction_manifest.csv",
        "molecular/molecular_features.csv",
    ]:

        need(
            sha(base / name) == checksums[name],
            f"Checksum mismatch: {base / name}",
        )

        print("PASS:", base / name, flush=True)

    summary = json.loads(
        (base / "manifests/qc_summary.json").read_text()
    )

    need(
        summary["status"] == "PASS"
        and summary["production_population"] == EXPECTED
        and summary["molecular_records"] == EXPECTED
        and summary["atomic_records"] == 3012016,
        "Invalid release",
    )

    need(
        sha(base / "manifests/extraction_manifest.csv")
        == summary["manifest_sha256"],
        "Extraction manifest mismatch",
    )

    table = indexed(
        pd.read_csv(base / "molecular/molecular_features.csv")
    )

    table = table.rename(columns={
        "homo_minus_0_eV": "homo_eV",
        "lumo_plus_0_eV": "lumo_eV",
    })

    need(
        table.dipole_origin.eq("CENTER_OF_MASS").all(),
        "Unexpected dipole origin",
    )

    need(
        np.isfinite(table[DESCRIPTORS].to_numpy()).all(),
        "Non-finite descriptors",
    )

    need(
        np.allclose(
            table.lumo_eV - table.homo_eV,
            table.homo_lumo_gap_eV,
            rtol=0, atol=1e-8,
        ),
        "HOMO-LUMO gap inconsistency",
    )

    return table, summary


def compare(x, y):

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    need(len(x) == len(y) and len(x) > 0, "Unpaired values")

    need(
        np.isfinite(x).all() and np.isfinite(y).all(),
        "Non-finite comparison values",
    )

    delta = y - x

    valid_corr = (
        len(x) > 1
        and np.std(x) > 0
        and np.std(y) > 0
    )

    pearson = (
        float(np.corrcoef(x, y)[0, 1])
        if valid_corr else np.nan
    )

    spearman = (
        float(pd.Series(x).corr(
            pd.Series(y), method="spearman"
        ))
        if valid_corr else np.nan
    )

    return {
        "n": len(x),
        "dft_mean": float(x.mean()),
        "xtb_mean": float(y.mean()),
        "dft_median": float(np.median(x)),
        "xtb_median": float(np.median(y)),
        "dft_sd": float(x.std(ddof=1)) if len(x) > 1 else np.nan,
        "xtb_sd": float(y.std(ddof=1)) if len(y) > 1 else np.nan,
        "pearson_r": pearson,
        "spearman_rho": spearman,
        "bias": float(delta.mean()),
        "mae": float(np.abs(delta).mean()),
        "rmse": float(np.sqrt(np.mean(delta**2))),
        "median_absolute_difference": float(np.median(np.abs(delta))),
        "difference_p05": float(np.quantile(delta, 0.05)),
        "difference_median": float(np.median(delta)),
        "difference_p95": float(np.quantile(delta, 0.95)),
    }


def main():

    print("===== RELEASE INTEGRITY =====", flush=True)

    dft, ds = load_release(DFT)
    xtb, xs = load_release(XTB)

    dm = indexed(pd.read_csv(DM))
    xm = indexed(pd.read_csv(XM))

    master = indexed(pd.read_csv(
        MASTER, usecols=["peptide_id"]
    ))

    af3 = indexed(pd.read_csv(
        AF3,
        usecols=[
            "dbaasp_id",
            "sequence_length",
            "structural_class",
        ],
    ).rename(columns={"dbaasp_id": "peptide_id"}))

    for table in (xtb, dm, xm, master, af3):
        need(
            table.index.equals(dft.index),
            "Cross-method peptide ID mismatch",
        )

    need(
        xm.dft_manifest_sha256.eq(sha(DM)).all(),
        "DFT parent manifest mismatch",
    )

    need(
        dm.input_sha256.equals(xm.input_sha256),
        "Cross-method geometry mismatch",
    )

    for col in ["atom_count", "charge", "multiplicity"]:

        for table in (xtb, dm, xm):

            need(
                np.array_equal(dft[col], table[col]),
                f"Cross-method metadata mismatch: {col}",
            )

    need(
        af3.structural_class.value_counts().to_dict() == CLASSES,
        "Structural class mismatch",
    )

    print("MATCHED_PEPTIDES:", len(dft))
    print("IDENTICAL_GEOMETRY_PROVENANCE: PASS")
    print("MOLECULAR_METADATA: PASS")

    paired = af3.copy()

    for col in ["atom_count", "charge", "multiplicity"]:
        paired[col] = dft[col]

    paired["charge_group"] = np.select(
        [
            paired.charge < 0,
            paired.charge == 0,
        ],
        [
            "Negative",
            "Neutral",
        ],
        default="Positive",
    )

    for col in DESCRIPTORS:

        paired["dft_" + col] = dft[col]
        paired["xtb_" + col] = xtb[col]

        paired["delta_" + col] = (
            xtb[col] - dft[col]
        )

    groups = [
        ("All", "All", paired)
    ]

    for group, table in paired.groupby("structural_class"):
        groups.append(("Structural class", group, table))

    for group, table in paired.groupby("charge_group"):
        groups.append(("Charge group", group, table))

    statistics = []

    for group_type, group, table in groups:

        for col in DESCRIPTORS:

            statistics.append({
                "group_type": group_type,
                "group": group,
                "descriptor": col,
                **compare(
                    table["dft_" + col],
                    table["xtb_" + col],
                ),
            })

    stats = pd.DataFrame(statistics)

    print("\n===== GLOBAL METHOD COMPARISON =====")

    print(
        stats.loc[
            stats.group_type.eq("All"),
            [
                "descriptor",
                "dft_mean",
                "xtb_mean",
                "pearson_r",
                "spearman_rho",
                "bias",
                "mae",
                "rmse",
            ]
        ].round(4).to_string(index=False)
    )

    # Compare nominal relative orbital positions.
    # This does not assume correspondence of orbital character.

    frontier = [
        (k, f"HOMO{k:+d}" if k else "HOMO",
         f"homo_minus_{abs(k)}_eV")
        for k in range(-10, 1)
    ] + [
        (k + 1, f"LUMO+{k}" if k else "LUMO",
         f"lumo_plus_{k}_eV")
        for k in range(11)
    ]

    orbital_stats = []

    for group_type, group, table in groups:

        if group_type == "Charge group":
            continue

        for position, label, col in frontier:

            if col == "homo_minus_0_eV":
                col = "homo_eV"

            if col == "lumo_plus_0_eV":
                col = "lumo_eV"

            orbital_stats.append({
                "group": group,
                "relative_index": position,
                "orbital": label,
                **compare(
                    dft.loc[table.index, col],
                    xtb.loc[table.index, col],
                ),
            })

    need(not OUT.exists(), "Comparison output already exists")

    OUT.mkdir(parents=True)

    paired.to_csv(
        OUT / "paired_molecular_properties.csv",
        index_label="peptide_id",
    )

    stats.to_csv(
        OUT / "method_comparison_statistics.csv",
        index=False,
    )

    pd.DataFrame(orbital_stats).to_csv(
        OUT / "frontier_orbital_comparison.csv",
        index=False,
    )

    summary = {
        "status": "PASS",
        "population": EXPECTED,
        "geometry_match": "PASS",
        "difference_definition": "XTB_MINUS_DFT",
        "xtb_method": "Native-GFN2-xTB/ALPB(Water)",
        "dipole_origin": "CENTER_OF_MASS",
        "dft_release_sha256": sha(
            DFT / "manifests/qc_summary.json"
        ),
        "xtb_release_sha256": sha(
            XTB / "manifests/qc_summary.json"
        ),
        "dft_manifest_sha256": sha(DM),
        "xtb_manifest_sha256": sha(XM),
        "master_population_sha256": sha(MASTER),
        "af3_metadata_sha256": sha(AF3),
        "script_sha256": sha(Path(__file__)),
        "output_sha256": {
            p.name: sha(p)
            for p in sorted(OUT.glob("*.csv"))
        },
    }

    (OUT / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print("\nXTB_DFT_MOLECULAR_COMPARISON: PASS")


if __name__ == "__main__":
    main()
