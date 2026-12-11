import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


# --------------------------------------------------
# Configuration
# --------------------------------------------------

DATASET_VERSION = "v1"
EXPECTED_PEPTIDES = 8982

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")

MODEL_DATA = Path(
    "data/processed/mic_gram_canonical_grouped.csv"
)

XTB_MANIFEST = Path(
    "dataset/xtb/manifest.csv"
)

XTB_RELEASE_MANIFEST = Path(
    "artifacts/qm_global/final_xtb_release_v1/manifest.csv"
)

AF3_MANIFEST = Path(
    "artifacts/alphafold3/af3_final_qc_manifest.csv"
)

OUTPUT_DIR = Path(
    "artifacts/homology_split/v1"
)

MASTER_OUTPUT = OUTPUT_DIR / "master_population.csv"

SUMMARY_OUTPUT = OUTPUT_DIR / "master_population_summary.json"

OBSERVATIONS_OUTPUT = Path(
    "data/processed/mic_gram_canonical_homology_v1_population.csv"
)


# --------------------------------------------------
# Helpers
# --------------------------------------------------

def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):
    digest = hashlib.sha256()

    with path.open("rb") as handle:
        for block in iter(
            lambda: handle.read(1024 * 1024),
            b"",
        ):
            digest.update(block)

    return digest.hexdigest()


def read_csv(path, required_columns):
    require(path.is_file(), f"Missing file: {path}")

    df = pd.read_csv(
        path,
        dtype=str,
        keep_default_na=False,
        low_memory=False,
    )

    missing = set(required_columns) - set(df.columns)

    require(
        not missing,
        f"{path}: missing columns {sorted(missing)}",
    )

    return df


def normalize_ids(series):
    return series.str.strip().str.upper()


def validate_unique_ids(df, column, label):
    require(
        df[column].ne("").all(),
        f"{label}: empty IDs",
    )

    duplicates = df.loc[
        df[column].duplicated(keep=False),
        column,
    ]

    require(
        duplicates.empty,
        f"{label}: duplicate IDs: "
        f"{duplicates.head(10).tolist()}",
    )


# --------------------------------------------------
# Main workflow
# --------------------------------------------------

def main():

    print("===== MASTER POPULATION v1 =====")

    # ----------------------------------------------
    # Prevent accidental overwrite
    # ----------------------------------------------

    for path in [
        MASTER_OUTPUT,
        SUMMARY_OUTPUT,
        OBSERVATIONS_OUTPUT,
    ]:
        require(
            not path.exists(),
            f"Output already exists: {path}",
        )

    # ----------------------------------------------
    # 1. Load and validate xTB release
    # ----------------------------------------------

    xtb_columns = [
        "peptide_id",
        "status",
        "provenance_status",
        "final_geometry_selected",
        "dft_release",
        "geometry_sha256",
    ]

    xtb = read_csv(
        XTB_MANIFEST,
        xtb_columns,
    )

    release = read_csv(
        XTB_RELEASE_MANIFEST,
        xtb_columns,
    )

    for label, df in [
        ("xTB dataset", xtb),
        ("xTB release", release),
    ]:

        df["peptide_id"] = normalize_ids(
            df["peptide_id"]
        )

        validate_unique_ids(
            df,
            "peptide_id",
            label,
        )

        require(
            len(df) == EXPECTED_PEPTIDES,
            f"{label}: unexpected population {len(df)}",
        )

        print(f"\n{label} status distribution:")
        print(df["status"].value_counts().to_string())

        require(
            df["status"].str.startswith("QC_PASS").all(),
            f"{label}: non-passing QC status",
        )

        require(
            df["provenance_status"].eq("PASS").all(),
            f"{label}: provenance QC failure",
        )

        require(
            df["final_geometry_selected"]
            .str.lower().eq("true").all(),
            f"{label}: unselected geometry",
        )

        require(
            df["dft_release"].eq("YES").all(),
            f"{label}: DFT release mismatch",
        )

        require(
            df["geometry_sha256"]
            .str.fullmatch(r"[a-fA-F0-9]{64}").all(),
            f"{label}: invalid geometry SHA256",
        )

    left = (
        xtb[xtb_columns]
        .sort_values("peptide_id")
        .reset_index(drop=True)
    )

    right = (
        release[xtb_columns]
        .sort_values("peptide_id")
        .reset_index(drop=True)
    )

    require(
        left.equals(right),
        "xTB dataset and release manifest mismatch",
    )

    approved_ids = set(xtb["peptide_id"])

    print("\nXTB_RELEASE_AGREEMENT: PASS")
    print("xTB-approved peptides:", len(approved_ids))

    # ----------------------------------------------
    # 2. Validate AF3 quality control
    # ----------------------------------------------

    af3 = read_csv(
        AF3_MANIFEST,
        [
            "dbaasp_id",
            "sequence",
            "sequence_length",
            "af3_group",
            "gnn_screen_status",
            "cycle_types",
        ],
    )

    af3["dbaasp_id"] = normalize_ids(
        af3["dbaasp_id"]
    )

    validate_unique_ids(
        af3,
        "dbaasp_id",
        "AF3 manifest",
    )

    af3_selected = af3[
        af3["dbaasp_id"].isin(approved_ids)
    ].copy()

    missing_af3 = (
        approved_ids
        - set(af3_selected["dbaasp_id"])
    )

    require(
        not missing_af3,
        f"Missing AF3 entries: {sorted(missing_af3)[:10]}",
    )

    failed_af3 = af3_selected[
        af3_selected["gnn_screen_status"] != "SCREEN_PASS"
    ]

    require(
        failed_af3.empty,
        "xTB population contains non-SCREEN_PASS "
        f"AF3 entries: "
        f"{failed_af3['dbaasp_id'].head(10).tolist()}",
    )

    print("\nAF3_SCREEN_PASS:", len(af3_selected))

    # ----------------------------------------------
    # 3. Load experimental modelling dataset
    # ----------------------------------------------

    observations = read_csv(
        MODEL_DATA,
        [
            "dbaasp_id",
            "sequence",
            "peptide_group_id",
            "ncbi_species",
            "gram_stain",
            "log10_mic_ug_ml",
        ],
    )

    require(
        "split" not in observations.columns,
        "Unexpected existing split column",
    )

    observations["dbaasp_id"] = normalize_ids(
        observations["dbaasp_id"]
    )

    original_rows = len(observations)

    selected = observations[
        observations["dbaasp_id"].isin(approved_ids)
    ].copy()

    missing_observations = (
        approved_ids
        - set(selected["dbaasp_id"])
    )

    require(
        not missing_observations,
        "xTB-approved peptides without MIC observations: "
        f"{sorted(missing_observations)[:10]}",
    )

    require(
        selected["sequence"].map(
            lambda seq: bool(seq)
            and set(seq).issubset(STANDARD_AA)
        ).all(),
        "Invalid canonical amino-acid sequence",
    )

    require(
        selected["peptide_group_id"].ne("").all(),
        "Missing peptide group IDs",
    )

    require(
        selected["ncbi_species"].str.strip().ne("").all(),
        "Missing bacterial species",
    )

    targets = pd.to_numeric(
        selected["log10_mic_ug_ml"],
        errors="coerce",
    )

    require(
        np.isfinite(targets).all(),
        "Invalid MIC regression targets",
    )

    # ----------------------------------------------
    # 4. Check sequence and peptide-group consistency
    # ----------------------------------------------

    peptide_metadata = selected[
        [
            "dbaasp_id",
            "sequence",
            "peptide_group_id",
        ]
    ].drop_duplicates()

    validate_unique_ids(
        peptide_metadata,
        "dbaasp_id",
        "Experimental peptide metadata",
    )

    group_sequences = (
        peptide_metadata
        .groupby("peptide_group_id")["sequence"]
        .nunique()
    )

    require(
        group_sequences.le(1).all(),
        "Peptide group contains multiple sequences",
    )

    sequence_check = peptide_metadata.merge(
        af3_selected[
            [
                "dbaasp_id",
                "sequence",
                "sequence_length",
                "af3_group",
                "gnn_screen_status",
                "cycle_types",
            ]
        ],
        on="dbaasp_id",
        how="inner",
        suffixes=("", "_af3"),
        validate="one_to_one",
    )

    require(
        len(sequence_check) == EXPECTED_PEPTIDES,
        "Unexpected population after AF3 merge",
    )

    require(
        sequence_check["sequence"]
        .eq(sequence_check["sequence_af3"]).all(),
        "AF3 and experimental sequence mismatch",
    )

    require(
        sequence_check["sequence"].str.len().eq(
            pd.to_numeric(
                sequence_check["sequence_length"],
                errors="coerce",
            )
        ).all(),
        "Sequence length mismatch",
    )

    print("SEQUENCE_CONSISTENCY: PASS")
    print("PEPTIDE_GROUP_CONSISTENCY: PASS")

    # ----------------------------------------------
    # 5. Build master population manifest
    # ----------------------------------------------

    observation_counts = (
        selected.groupby("dbaasp_id")
        .agg(
            mic_observation_count=("sequence", "size"),
            species_count=("ncbi_species", "nunique"),
        )
        .reset_index()
    )

    master = sequence_check.drop(
        columns=["sequence_af3"]
    )

    master = master.merge(
        observation_counts,
        on="dbaasp_id",
        validate="one_to_one",
    )

    master = master.merge(
        xtb[
            [
                "peptide_id",
                "status",
                "provenance_status",
                "geometry_sha256",
            ]
        ],
        left_on="dbaasp_id",
        right_on="peptide_id",
        validate="one_to_one",
    )

    master = master.rename(
        columns={"status": "xtb_qc_status"}
    )

    master = master[
        [
            "peptide_id",
            "dbaasp_id",
            "sequence",
            "sequence_length",
            "peptide_group_id",
            "af3_group",
            "gnn_screen_status",
            "cycle_types",
            "xtb_qc_status",
            "provenance_status",
            "geometry_sha256",
            "mic_observation_count",
            "species_count",
        ]
    ].sort_values("peptide_id")

    require(
        len(master) == EXPECTED_PEPTIDES,
        "Unexpected final master population",
    )

    require(
        master["mic_observation_count"].sum()
        == len(selected),
        "MIC observation count mismatch",
    )

    # ----------------------------------------------
    # 6. Save outputs
    # ----------------------------------------------

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    OBSERVATIONS_OUTPUT.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    master.to_csv(
        MASTER_OUTPUT,
        index=False,
    )

    selected.to_csv(
        OBSERVATIONS_OUTPUT,
        index=False,
    )

    # ----------------------------------------------
    # 7. Reproducibility and population summary
    # ----------------------------------------------

    summary = {
        "dataset_version": DATASET_VERSION,
        "population_definition": (
            "Final xTB QC-approved release v1"
        ),
        "dft_final_qc_status": "PENDING",
        "peptide_count": int(len(master)),
        "unique_sequence_count": int(
            master["sequence"].nunique()
        ),
        "unique_peptide_group_count": int(
            master["peptide_group_id"].nunique()
        ),
        "mic_observations": int(len(selected)),
        "original_mic_observations": int(original_rows),
        "excluded_mic_observations": int(
            original_rows - len(selected)
        ),
        "bacterial_species": int(
            selected["ncbi_species"].nunique()
        ),
        "af3_screen_pass": int(len(af3_selected)),
        "sequence_length_min": int(
            master["sequence"].str.len().min()
        ),
        "sequence_length_max": int(
            master["sequence"].str.len().max()
        ),
        "af3_group_counts": {
            str(k): int(v)
            for k, v in master["af3_group"]
            .value_counts().items()
        },
        "xtb_qc_status_counts": {
            str(k): int(v)
            for k, v in master["xtb_qc_status"]
            .value_counts().items()
        },
        "cycle_type_counts": {
            str(k): int(v)
            for k, v in master["cycle_types"]
            .value_counts().items()
        },
        "source_sha256": {
            str(path): sha256(path)
            for path in [
                MODEL_DATA,
                XTB_MANIFEST,
                XTB_RELEASE_MANIFEST,
                AF3_MANIFEST,
            ]
        },
        "output_sha256": {
            str(path): sha256(path)
            for path in [
                MASTER_OUTPUT,
                OBSERVATIONS_OUTPUT,
            ]
        },
        "status": "PASS",
    }

    SUMMARY_OUTPUT.write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print("\n===== MASTER POPULATION SUMMARY =====")
    print(json.dumps(summary, indent=2))

    print("\nMASTER_POPULATION_BUILD: PASS")


if __name__ == "__main__":
    main()
