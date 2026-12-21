#!/usr/bin/env python3

"""Collect and characterize validated DFT electronic properties."""

import hashlib
import json

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]

FEATURES = ROOT / "dataset/dft/features"

HOMOLOGY = ROOT / "dataset/split/homology_split"

AF3 = (
    ROOT / "figures/af3/data"
    / "af3_structural_assessment.csv"
)

OUT = ROOT / "figures/dft/data"

EXPECTED = 8982

EXPECTED_CLASSES = {
    "Unmodified": 3427,
    "Terminally modified": 4567,
    "Disulfide-containing": 988,
}


def need(condition, message):

    if not condition:
        raise RuntimeError(message)


def sha(path):

    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def describe(values):

    x = np.asarray(values, dtype=float)

    need(np.isfinite(x).all(), "Non-finite descriptor")

    quantiles = np.quantile(
        x,
        [0, 0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.99, 1],
    )

    return {
        "n": len(x),
        "mean": float(x.mean()),
        "sd": float(x.std(ddof=1)),
        "min": float(quantiles[0]),
        "p01": float(quantiles[1]),
        "p05": float(quantiles[2]),
        "q25": float(quantiles[3]),
        "median": float(quantiles[4]),
        "q75": float(quantiles[5]),
        "p95": float(quantiles[6]),
        "p99": float(quantiles[7]),
        "max": float(quantiles[8]),
    }


def main():

    OUT.mkdir(parents=True, exist_ok=True)

    print("===== INPUT INTEGRITY =====", flush=True)

    summary_path = FEATURES / "manifests/qc_summary.json"

    release = json.loads(summary_path.read_text())

    need(release["status"] == "PASS", "DFT release incomplete")

    need(
        release["production_population"] == EXPECTED,
        "DFT population mismatch",
    )

    checksums = {}

    for line in (
        FEATURES / "manifests/SHA256SUMS"
    ).read_text().splitlines():

        digest, name = line.split(maxsplit=1)

        checksums[name.lstrip("*")] = digest

    for name in (
        "manifests/qc_summary.json",
        "molecular/molecular_features.csv",
        "atomic/atomic_features.csv.gz",
    ):

        need(
            sha(FEATURES / name) == checksums[name],
            f"Checksum mismatch: {name}",
        )

        print("PASS:", name, flush=True)

    master_path = HOMOLOGY / "master_population.csv"

    master = pd.read_csv(
        master_path,
        usecols=["peptide_id"],
    )

    molecular = pd.read_csv(
        FEATURES / "molecular/molecular_features.csv"
    )

    af3 = pd.read_csv(
        AF3,
        usecols=[
            "dbaasp_id",
            "sequence_length",
            "structural_class",
        ],
    ).rename(
        columns={"dbaasp_id": "peptide_id"}
    )

    for name, df in (
        ("Master", master),
        ("DFT", molecular),
        ("AF3", af3),
    ):

        need(len(df) == EXPECTED, f"{name}: population")
        need(df.peptide_id.is_unique, f"{name}: duplicate IDs")
        need(df.peptide_id.notna().all(), f"{name}: missing IDs")

    need(
        set(master.peptide_id)
        == set(molecular.peptide_id)
        == set(af3.peptide_id),
        "Cross-dataset ID mismatch",
    )

    data = molecular.merge(
        af3,
        on="peptide_id",
        how="inner",
        validate="one_to_one",
    )

    need(
        data.structural_class.value_counts().to_dict()
        == EXPECTED_CLASSES,
        "Structural class mismatch",
    )

    need(
        data.sequence_length.gt(0).all(),
        "Invalid sequence length",
    )

    data = data.rename(
        columns={
            "homo_minus_0_eV": "homo_eV",
            "lumo_plus_0_eV": "lumo_eV",
        }
    )

    need(
        np.allclose(
            data.lumo_eV - data.homo_eV,
            data.homo_lumo_gap_eV,
            rtol=0,
            atol=1e-8,
        ),
        "HOMO-LUMO gap mismatch",
    )

    columns = [
        "peptide_id",
        "structural_class",
        "sequence_length",
        "atom_count",
        "electron_count",
        "charge",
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

    data = data[columns].copy()

    need(
        not data.isna().any().any(),
        "Missing molecular data",
    )

    data = data.sort_values("peptide_id")

    data.to_csv(
        OUT / "dft_properties.csv",
        index=False,
    )

    print("\n===== POPULATION =====")

    print("Peptides:", len(data))
    print(data.structural_class.value_counts().to_string())

    # --------------------------------------------------------
    # Molecular descriptive statistics
    # --------------------------------------------------------

    statistics = []

    for col in columns[2:]:

        statistics.append({
            "descriptor": col,
            **describe(data[col]),
        })

    stats = pd.DataFrame(statistics)

    stats.to_csv(
        OUT / "dft_descriptive_statistics.csv",
        index=False,
    )

    print("\n===== MOLECULAR DESCRIPTORS =====")

    print(
        stats[[
            "descriptor",
            "mean",
            "sd",
            "min",
            "q25",
            "median",
            "q75",
            "max",
        ]].round(5).to_string(index=False)
    )

    # --------------------------------------------------------
    # Structural class statistics
    # --------------------------------------------------------

    class_stats = []

    for structural_class, group in data.groupby(
        "structural_class"
    ):

        for col in [
            "sequence_length",
            "charge",
            "homo_eV",
            "lumo_eV",
            "homo_lumo_gap_eV",
            "dipole_magnitude_D",
        ]:

            class_stats.append({
                "structural_class": structural_class,
                "descriptor": col,
                **describe(group[col]),
            })

    class_stats = pd.DataFrame(class_stats)

    class_stats.to_csv(
        OUT / "dft_class_statistics.csv",
        index=False,
    )

    print("\n===== STRUCTURAL CLASS STATISTICS =====")

    print(
        class_stats[[
            "structural_class",
            "descriptor",
            "n",
            "mean",
            "median",
            "sd",
        ]].round(4).to_string(index=False)
    )

    # --------------------------------------------------------
    # Spearman correlations
    # --------------------------------------------------------

    correlation_columns = [
        "sequence_length",
        "charge",
        "homo_eV",
        "lumo_eV",
        "homo_lumo_gap_eV",
        "dipole_magnitude_D",
        "mulliken_std",
        "loewdin_std",
    ]

    correlation = data[correlation_columns].corr(
        method="spearman"
    )

    need(
        np.isfinite(correlation.to_numpy()).all(),
        "Invalid correlation matrix",
    )

    correlation.to_csv(
        OUT / "dft_spearman_correlations.csv",
        index_label="descriptor",
    )

    print("\n===== SPEARMAN CORRELATIONS =====")

    print(correlation.round(3).to_string())

    # --------------------------------------------------------
    # Frontier orbital spectrum
    # --------------------------------------------------------

    spectrum = []

    for offset in range(10, -1, -1):

        col = (
            "homo_minus_0_eV" if offset == 0
            else f"homo_minus_{offset}_eV"
        )

        spectrum.append({
            "orbital": (
                "HOMO" if offset == 0
                else f"HOMO-{offset}"
            ),
            "relative_index": -offset,
            **describe(molecular[col]),
        })

    for offset in range(11):

        col = (
            "lumo_plus_0_eV" if offset == 0
            else f"lumo_plus_{offset}_eV"
        )

        spectrum.append({
            "orbital": (
                "LUMO" if offset == 0
                else f"LUMO+{offset}"
            ),
            "relative_index": offset + 1,
            **describe(molecular[col]),
        })

    pd.DataFrame(spectrum).to_csv(
        OUT / "dft_frontier_spectrum.csv",
        index=False,
    )

    # --------------------------------------------------------
    # Extreme values for scientific review
    # --------------------------------------------------------

    extremes = []

    for col in [
        "homo_eV",
        "lumo_eV",
        "homo_lumo_gap_eV",
        "dipole_magnitude_D",
    ]:

        for direction, group in (
            ("minimum", data.nsmallest(10, col)),
            ("maximum", data.nlargest(10, col)),
        ):

            for _, row in group.iterrows():

                extremes.append({
                    "descriptor": col,
                    "direction": direction,
                    "peptide_id": row.peptide_id,
                    "value": row[col],
                    "sequence_length": row.sequence_length,
                    "atom_count": row.atom_count,
                    "charge": row.charge,
                    "structural_class": row.structural_class,
                })

    extremes = pd.DataFrame(extremes)

    extremes.to_csv(
        OUT / "dft_extreme_values.csv",
        index=False,
    )

    print("\n===== EXTREME VALUES =====")

    print(
        extremes.groupby(
            ["descriptor", "direction"],
            sort=False,
        ).head(3).round(5).to_string(index=False)
    )

    # --------------------------------------------------------
    # Atomic partial charges
    # --------------------------------------------------------

    print("\n===== ATOMIC CHARGES =====", flush=True)

    atomic = pd.read_csv(
        FEATURES / "atomic/atomic_features.csv.gz",
        usecols=[
            "peptide_id",
            "element",
            "mulliken_charge",
            "loewdin_charge",
        ],
    )

    need(
        len(atomic) == release["atomic_records"],
        "Atomic population mismatch",
    )

    need(
        set(atomic.peptide_id) == set(data.peptide_id),
        "Atomic peptide IDs mismatch",
    )

    need(
        not atomic.isna().any().any(),
        "Missing atomic data",
    )

    observed_counts = atomic.groupby(
        "peptide_id"
    ).size()

    expected_counts = data.set_index(
        "peptide_id"
    ).atom_count

    need(
        observed_counts.sort_index().equals(
            expected_counts.sort_index()
        ),
        "Per-peptide atom count mismatch",
    )

    print(
        atomic.element.value_counts().to_string()
    )

    atomic_stats = []
    charge_bins = []

    for element, group in atomic.groupby("element"):

        for method in ("mulliken", "loewdin"):

            values = group[
                f"{method}_charge"
            ].to_numpy()

            atomic_stats.append({
                "element": element,
                "method": method,
                **describe(values),
            })

            # Compact frequency representation at 0.001 e.
            # Retain every atom without random subsampling.

            bins, counts = np.unique(
                np.rint(1000 * values).astype(int),
                return_counts=True,
            )

            need(
                int(counts.sum()) == len(values),
                "Charge histogram accounting mismatch",
            )

            for value, count in zip(bins, counts):

                charge_bins.append({
                    "element": element,
                    "method": method,
                    "charge_e": float(value / 1000),
                    "count": int(count),
                })

    atomic_stats = pd.DataFrame(atomic_stats)

    atomic_stats.to_csv(
        OUT / "dft_atomic_charge_statistics.csv",
        index=False,
    )

    charge_bins = pd.DataFrame(charge_bins)

    charge_bins.to_csv(
        OUT / "dft_atomic_charge_frequencies.csv",
        index=False,
    )

    need(
        int(charge_bins["count"].sum())
        == 2 * len(atomic),
        "Atomic charge frequency mismatch",
    )

    print("\n===== ATOMIC CHARGE STATISTICS =====")

    print(
        atomic_stats[[
            "element",
            "method",
            "n",
            "mean",
            "sd",
            "min",
            "median",
            "max",
        ]].round(5).to_string(index=False)
    )

    # --------------------------------------------------------
    # Provenance
    # --------------------------------------------------------

    # Frontier orbital spectrum by structural class.

    class_spectrum = []

    spectrum_data = molecular.merge(
        af3[["peptide_id", "structural_class"]],
        on="peptide_id",
        validate="one_to_one",
    )

    for structural_class, group in spectrum_data.groupby(
        "structural_class"
    ):

        for offset in range(10, -1, -1):

            col = f"homo_minus_{offset}_eV"

            class_spectrum.append({
                "structural_class": structural_class,
                "orbital": (
                    "HOMO" if offset == 0
                    else f"HOMO-{offset}"
                ),
                "relative_index": -offset,
                "orbital_type": "Occupied",
                **describe(group[col]),
            })

        for offset in range(11):

            col = f"lumo_plus_{offset}_eV"

            class_spectrum.append({
                "structural_class": structural_class,
                "orbital": (
                    "LUMO" if offset == 0
                    else f"LUMO+{offset}"
                ),
                "relative_index": offset + 1,
                "orbital_type": "Unoccupied",
                **describe(group[col]),
            })

    class_spectrum = pd.DataFrame(class_spectrum)

    need(
        len(class_spectrum) == 66,
        "Invalid structural class spectrum",
    )

    class_spectrum.to_csv(
        OUT / "dft_frontier_spectrum_by_class.csv",
        index=False,
    )

    print("CLASS_SPECTRUM: PASS")

    output_files = sorted(OUT.glob("dft_*.csv"))

    summary = {
        "status": "PASS",
        "peptide_count": len(data),
        "atom_count": len(atomic),
        "structural_classes": {
            str(k): int(v)
            for k, v in data.structural_class.value_counts().items()
        },
        "charge_bin_width_e": 0.001,
        "dft_release_sha256": sha(summary_path),
        "master_population_sha256": sha(master_path),
        "af3_metadata_sha256": sha(AF3),
        "script_sha256": sha(Path(__file__)),
        "output_sha256": {
            path.name: sha(path)
            for path in output_files
        },
    }

    (OUT / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print("\n===== OUTPUT FILES =====")

    for path in output_files:

        print(
            f"{path.name:45s} "
            f"{path.stat().st_size/1e6:7.3f} MB"
        )

    print("\nDFT_DESCRIPTIVE_STATISTICS: PASS")


if __name__ == "__main__":
    main()
