#!/usr/bin/env python3

"""Integrate the validated homology split into the central dataset."""

import hashlib
import json
import shutil
from pathlib import Path


ROOT = Path("artifacts/homology_split/v1")
PARTITION = ROOT / "partition_identity60"
PAIRWISE = ROOT / "pairwise_identity"
CLUSTERS = ROOT / "cluster_analysis"
STATS = PARTITION / "descriptive_statistics"

MODEL = Path(
    "data/processed/mic_gram_canonical_homology_v1_split60.csv"
)

DEST = Path("dataset/split/homology_split")

TEMP = DEST.with_name(
    "homology_split.incomplete"
)

EVIDENCE = ROOT / "dataset_integration_manifest.json"


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):

    digest = hashlib.sha256()

    with path.open("rb") as f:
        for block in iter(
            lambda: f.read(1024 * 1024), b""
        ):
            digest.update(block)

    return digest.hexdigest()


def load_json(path):
    return json.loads(path.read_text())


def main():

    for path in (DEST, TEMP, EVIDENCE):

        require(
            not path.exists(),
            f"Output already exists: {path}",
        )

    master_summary_path = (
        ROOT / "master_population_summary.json"
    )

    split_summary_path = PARTITION / "split_summary.json"

    validation_path = (
        PARTITION / "validation/validation_summary.json"
    )

    merge_path = PAIRWISE / "pairwise_merge_summary.json"

    cluster_summary_path = (
        CLUSTERS / "cluster_analysis_summary.json"
    )

    stats_summary_path = STATS / "summary.json"

    master = load_json(master_summary_path)
    split = load_json(split_summary_path)
    validation = load_json(validation_path)
    merge = load_json(merge_path)
    cluster = load_json(cluster_summary_path)
    stats = load_json(stats_summary_path)

    # ----------------------------------------------
    # Validate upstream release status
    # ----------------------------------------------

    for record in (
        master, split, validation, merge, cluster, stats
    ):

        require(
            record["status"] == "PASS",
            "Upstream QC failure",
        )

    require(
        validation["identity_threshold_pct"] == 60
        and validation["identity_violations"] == 0
        and validation["peptides"] == 8982
        and validation["mic_observations"] == 34746
        and validation["training_species_count"] == 301
        and validation["total_species_count"] == 301
        and validation["total_pairs_audited"] == 40333671,
        "Unexpected validated split",
    )

    require(
        sha256(split_summary_path)
        == validation["split_summary_sha256"],
        "Split summary checksum mismatch",
    )

    require(
        sha256(merge_path)
        == validation["pairwise_merge_summary_sha256"],
        "Pairwise summary checksum mismatch",
    )

    require(
        sha256(merge_path)
        == cluster["pairwise_merge_summary_sha256"],
        "Cluster provenance mismatch",
    )

    require(
        sha256(MODEL)
        == split["model_output_sha256"]
        == validation["model_dataset_sha256"],
        "Experimental model dataset checksum mismatch",
    )

    for path, expected in split["source_sha256"].items():

        require(
            sha256(Path(path)) == expected,
            f"Split source checksum mismatch: {path}",
        )

    # ----------------------------------------------
    # Explicit copy plan
    # ----------------------------------------------

    plan = {}

    def register(source, target, expected=None):

        source = Path(source)
        target = Path(target)

        require(source.is_file(), f"Missing: {source}")

        require(
            target not in plan,
            f"Duplicate destination: {target}",
        )

        actual = sha256(source)

        if expected is not None:

            require(
                actual == expected,
                f"Source checksum mismatch: {source}",
            )

        plan[target] = {
            "source": source,
            "sha256": actual,
            "bytes": source.stat().st_size,
        }

    # Master population

    master_path = ROOT / "master_population.csv"

    register(
        master_path,
        master_path.name,
        master["output_sha256"][str(master_path)],
    )

    register(
        master_summary_path,
        master_summary_path.name,
    )

    # Original partition manifests

    for path, digest in split["output_sha256"].items():

        source = Path(path)

        register(
            source,
            source.name,
            digest,
        )

    register(
        split_summary_path,
        split_summary_path.name,
    )

    register(
        MODEL,
        "mic_observations.csv",
        validation["model_dataset_sha256"],
    )

    # Pairwise identity metadata

    register(
        PAIRWISE / "sequence_table.csv",
        "pairwise_identity/sequence_table.csv",
        merge["sequence_table_sha256"],
    )

    register(
        PAIRWISE / "chunks/chunk_manifest.csv",
        "pairwise_identity/chunks/chunk_manifest.csv",
        merge["chunk_manifest_sha256"],
    )

    for name in (
        "pair_index.csv",
        "pairwise_prepare_summary.json",
        "pairwise_merge_summary.json",
    ):

        register(
            PAIRWISE / name,
            f"pairwise_identity/{name}",
        )

    # All 202 pairwise result chunks

    require(
        len(merge["chunk_sha256"]) == 202,
        "Unexpected chunk count",
    )

    for name, digest in merge["chunk_sha256"].items():

        register(
            PAIRWISE / "results" / name,
            f"pairwise_identity/results/{name}",
            digest,
        )

    # Complete cluster analysis

    for name, digest in cluster["output_sha256"].items():

        register(
            CLUSTERS / name,
            f"cluster_analysis/{name}",
            digest,
        )

    register(
        cluster_summary_path,
        "cluster_analysis/cluster_analysis_summary.json",
    )

    # Independent validation

    register(
        PARTITION / "validation/cross_partition_identity_audit.csv",
        "validation/cross_partition_identity_audit.csv",
        validation["leakage_audit_sha256"],
    )

    register(
        validation_path,
        "validation/validation_summary.json",
    )

    # Descriptive statistics

    for name, digest in stats["output_sha256"].items():

        register(
            STATS / name,
            f"descriptive_statistics/{name}",
            digest,
        )

    for name in (
        "summary.json",
        "R_session_info.txt",
        "R_plotting_session_info.txt",
    ):

        register(
            STATS / name,
            f"descriptive_statistics/{name}",
        )

    print("SOURCE_INTEGRITY: PASS")
    print("Files to integrate:", len(plan))

    # ----------------------------------------------
    # Copy and validate without overwriting
    # ----------------------------------------------

    TEMP.mkdir(parents=True, exist_ok=False)

    for relative, record in sorted(plan.items()):

        target = TEMP / relative

        target.parent.mkdir(
            parents=True, exist_ok=True
        )

        shutil.copy2(record["source"], target)

        require(
            sha256(target) == record["sha256"],
            f"Copied file checksum mismatch: {target}",
        )

    print("DESTINATION_INTEGRITY: PASS")

    # ----------------------------------------------
    # Central release manifest
    # ----------------------------------------------

    manifest = {
        "status": "PASS",
        "dataset_path": str(DEST),
        "population_status": "XTB_QC_APPROVED",
        "homology_split_validation": "PASS",
        "dft_final_qc": "PENDING",
        "identity_threshold_pct": 60,
        "peptide_count": 8982,
        "mic_observation_count": 34746,
        "training_species_count": 301,
        "total_species_count": 301,
        "homology_clusters": 1540,
        "cross_partition_identity_violations": 0,
        "pairwise_alignment_count": 40333671,
        "file_count": len(plan),
        "total_bytes": sum(
            r["bytes"] for r in plan.values()
        ),
        "files": {
            str(relative): {
                "source": str(record["source"]),
                "sha256": record["sha256"],
                "bytes": record["bytes"],
            }
            for relative, record in sorted(plan.items())
        },
    }

    manifest_path = TEMP / "release_manifest.json"

    manifest_path.write_text(
        json.dumps(manifest, indent=2) + "\n"
    )

    files = sorted(
        p for p in TEMP.rglob("*")
        if p.is_file()
    )

    (TEMP / "SHA256SUMS").write_text(
        "".join(
            f"{sha256(p)}  {p.relative_to(TEMP)}\n"
            for p in files
        )
    )

    # Publish only after successful verification.

    TEMP.rename(DEST)

    shutil.copy2(
        DEST / "release_manifest.json",
        EVIDENCE,
    )

    print("\n===== DATASET INTEGRATION =====")
    print("Destination:", DEST)
    print("Peptides: 8982")
    print("MIC observations: 34746")
    print("Identity threshold: 60%")
    print("Training species: 301/301")
    print("Integrated files:", len(plan))
    print("Integrated bytes:", manifest["total_bytes"])
    print("HOMOLOGY_DATASET_INTEGRATION: PASS")


if __name__ == "__main__":
    main()
