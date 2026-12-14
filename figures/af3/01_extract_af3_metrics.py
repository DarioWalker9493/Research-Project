#!/usr/bin/env python3

"""Structural assessment of the final AMP master population v1."""

import argparse
import csv
import hashlib
import json

from collections import Counter
from pathlib import Path

import numpy as np

from Bio.PDB import MMCIFParser
from Bio.PDB.vectors import calc_dihedral
from Bio.SeqUtils import seq1


# ============================================================
# Configuration
# ============================================================

ROOT = Path(__file__).resolve().parents[2]

MASTER = (
    ROOT / "artifacts/homology_split/v1/master_population.csv"
)

RELEASE = (
    ROOT / "artifacts/homology_split/v1/master_population_summary.json"
)

QUALITY = (
    ROOT / "artifacts/alphafold3/af3_quality_report.csv"
)

AF3_MANIFEST = (
    ROOT / "artifacts/alphafold3/af3_final_qc_manifest.csv"
)

OUTPUT = ROOT / "figures/af3/data"

EXPECTED = 8982

EXPECTED_CLASSES = {
    "simple_backbone_unmodified": 3427,
    "simple_backbone_terminal_modified": 4567,
    "disulfide": 988,
}

CLASS_LABELS = {
    "simple_backbone_unmodified": "Unmodified",
    "simple_backbone_terminal_modified": "Terminally modified",
    "disulfide": "Disulfide-containing",
}


# ============================================================
# Helpers
# ============================================================

def read_csv(path):

    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def read_json(path):

    return json.loads(path.read_text())


def sha256(path):

    return hashlib.sha256(path.read_bytes()).hexdigest()


def index_rows(rows):

    index = {r["dbaasp_id"]: r for r in rows}

    assert len(index) == len(rows), "Duplicate peptide IDs"

    return index


def write_csv(path, rows):

    if not rows:
        return

    with path.open("w", newline="", encoding="utf-8") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(rows[0])
        )

        writer.writeheader()
        writer.writerows(rows)


def dihedral(a, b, c, d):

    return float(np.degrees(calc_dihedral(
        a.get_vector(),
        b.get_vector(),
        c.get_vector(),
        d.get_vector()
    )))


# ============================================================
# Extract individual peptide metrics
# ============================================================

def assess(master, quality):

    pid = master["dbaasp_id"]
    sequence = master["sequence"]
    length = int(master["sequence_length"])

    assert quality["qc_status"] == "PASS", pid
    assert int(quality["sequence_length"]) == length, pid

    cif = Path(quality["model_cif"])
    confidence = read_json(Path(quality["confidence_json"]))
    summary = read_json(Path(quality["summary_json"]))

    # --------------------------------------------------------
    # AF3 confidence
    # --------------------------------------------------------

    atom_plddt = np.asarray(
        confidence["atom_plddts"],
        dtype=float
    )

    pae = np.asarray(
        confidence["pae"],
        dtype=float
    )

    assert pae.shape == (length, length), pid
    assert np.isfinite(pae).all(), pid
    assert (pae >= 0).all(), pid

    assert np.isfinite(atom_plddt).all(), pid
    assert ((atom_plddt >= 0) & (atom_plddt <= 100)).all(), pid

    assert len(atom_plddt) == int(quality["n_atoms"]), pid

    assert abs(
        atom_plddt.mean() -
        float(quality["mean_atom_plddt"])
    ) <= 0.001, pid

    offdiag = pae[
        ~np.eye(length, dtype=bool)
    ]

    mean_pae = (
        float(offdiag.mean())
        if offdiag.size else None
    )

    # --------------------------------------------------------
    # Parse original AF3 structure
    # --------------------------------------------------------

    parser = MMCIFParser(
        QUIET=True,
        auth_chains=False,
        auth_residues=False
    )

    structure = parser.get_structure(pid, str(cif))

    model = structure[0]

    chains = list(model.get_chains())

    assert len(chains) == 1, pid

    residues = list(chains[0].get_residues())

    observed = "".join(
        seq1(r.get_resname())
        for r in residues
    )

    assert observed == sequence, (
        pid, observed, sequence
    )

    assert len(residues) == length, pid

    assert all(
        all(name in residue for name in ("N", "CA", "C"))
        for residue in residues
    ), pid

    # AF3 stores atom confidence in the CIF B-factor field.
    # Cross-check against the original confidence JSON.

    cif_plddt = np.asarray([
        atom.get_bfactor()
        for atom in model.get_atoms()
    ])

    assert len(cif_plddt) == len(atom_plddt), pid

    assert np.allclose(
        np.sort(cif_plddt),
        np.sort(atom_plddt),
        atol=0.02,
        rtol=0
    ), f"CIF/JSON pLDDT mismatch: {pid}"

    ca_plddt = np.asarray([
        r["CA"].get_bfactor()
        for r in residues
    ])

    # --------------------------------------------------------
    # Ramachandran angles
    # --------------------------------------------------------

    angles = []

    for i in range(1, len(residues) - 1):

        previous = residues[i - 1]
        current = residues[i]
        following = residues[i + 1]

        # Only evaluate connected backbone residues.

        if previous["C"] - current["N"] > 1.8:
            continue

        if current["C"] - following["N"] > 1.8:
            continue

        phi = dihedral(
            previous["C"],
            current["N"],
            current["CA"],
            current["C"]
        )

        psi = dihedral(
            current["N"],
            current["CA"],
            current["C"],
            following["N"]
        )

        assert np.isfinite([phi, psi]).all(), pid

        angles.append({
            "dbaasp_id": pid,
            "residue_index": i + 1,
            "amino_acid": sequence[i],
            "structural_class": CLASS_LABELS[master["af3_group"]],
            "phi": phi,
            "psi": psi,
            "ca_plddt": float(ca_plddt[i]),
        })

    # --------------------------------------------------------
    # Peptide-level metrics
    # --------------------------------------------------------

    result = {
        "dbaasp_id": pid,
        "sequence": sequence,
        "sequence_length": length,
        "af3_group": master["af3_group"],
        "structural_class": CLASS_LABELS[master["af3_group"]],
        "af3_mode": quality["af3_mode"],
        "n_atoms": len(atom_plddt),
        "mean_atom_plddt": float(atom_plddt.mean()),
        "mean_ca_plddt": float(ca_plddt.mean()),
        "median_ca_plddt": float(np.median(ca_plddt)),
        "min_ca_plddt": float(ca_plddt.min()),
        "fraction_ca_plddt_below_50": float(
            np.mean(ca_plddt < 50)
        ),
        "fraction_ca_plddt_below_70": float(
            np.mean(ca_plddt < 70)
        ),
        "fraction_ca_plddt_above_90": float(
            np.mean(ca_plddt > 90)
        ),
        "mean_pae_offdiagonal": mean_pae,
        "ptm": summary["ptm"],
        "fraction_disordered": summary["fraction_disordered"],
        "has_clash": summary["has_clash"],
        "ranking_score": summary["ranking_score"],
        "n_ramachandran_pairs": len(angles),
        "model_cif": str(cif),
    }

    return result, angles


# ============================================================
# Representative PAE example
# ============================================================

def select_representative(master, quality):

    candidates = [
        r for r in master
        if 15 <= int(r["sequence_length"]) <= 25
    ]

    assert candidates

    median_pae = np.median([
        float(
            quality[r["dbaasp_id"]]["mean_pae_offdiagonal"]
        )
        for r in candidates
    ])

    return min(
        candidates,
        key=lambda r: (
            abs(
                float(
                    quality[r["dbaasp_id"]]["mean_pae_offdiagonal"]
                ) - median_pae
            ),
            r["dbaasp_id"]
        )
    )


# ============================================================
# Main
# ============================================================

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--mode",
        choices=["pilot", "full"],
        default="pilot"
    )

    args = parser.parse_args()

    release = read_json(RELEASE)

    assert release["status"] == "PASS"
    assert release["peptide_count"] == EXPECTED

    assert sha256(MASTER) == release["output_sha256"][
        str(MASTER.relative_to(ROOT))
    ]

    assert sha256(AF3_MANIFEST) == release["source_sha256"][
        str(AF3_MANIFEST.relative_to(ROOT))
    ]

    master = read_csv(MASTER)

    quality = index_rows(read_csv(QUALITY))
    manifest = index_rows(read_csv(AF3_MANIFEST))

    assert len(master) == EXPECTED

    assert len({
        r["dbaasp_id"] for r in master
    }) == EXPECTED

    assert Counter(
        r["af3_group"] for r in master
    ) == EXPECTED_CLASSES

    for row in master:

        pid = row["dbaasp_id"]

        assert row["gnn_screen_status"] == "SCREEN_PASS"
        assert row["xtb_qc_status"].startswith("QC_PASS")

        assert manifest[pid]["af3_model_cif"] == (
            quality[pid]["model_cif"]
        ), pid

    print("POPULATION_INTEGRITY: PASS", flush=True)

    representative = select_representative(
        master, quality
    )

    representative_id = representative["dbaasp_id"]

    if args.mode == "pilot":

        selected = []

        for group in EXPECTED_CLASSES:

            subset = sorted(
                [
                    r for r in master
                    if r["af3_group"] == group
                ],
                key=lambda r: (
                    int(r["sequence_length"]),
                    r["dbaasp_id"]
                )
            )

            indices = np.linspace(
                0, len(subset) - 1, 10, dtype=int
            )

            selected.extend(
                subset[i] for i in indices
            )

        if representative_id not in {
            r["dbaasp_id"] for r in selected
        }:
            selected.append(representative)

        out = OUTPUT / "pilot"

    else:

        selected = master
        out = OUTPUT

    out.mkdir(parents=True, exist_ok=True)

    metrics = []
    angles = []

    for i, row in enumerate(selected, 1):

        result, residue_angles = assess(
            row,
            quality[row["dbaasp_id"]]
        )

        metrics.append(result)
        angles.extend(residue_angles)

        if args.mode == "pilot" or i % 500 == 0:

            print(
                f"{i}/{len(selected)}",
                row["dbaasp_id"],
                "PASS",
                flush=True
            )

    assert len(metrics) == len(selected)

    # Representative PAE matrix in long format.

    confidence = read_json(Path(
        quality[representative_id]["confidence_json"]
    ))

    pae = np.asarray(confidence["pae"])

    pae_rows = [
        {
            "dbaasp_id": representative_id,
            "aligned_residue": j + 1,
            "evaluated_residue": i + 1,
            "pae": float(pae[i, j]),
        }
        for i in range(pae.shape[0])
        for j in range(pae.shape[1])
    ]

    tables = {
        "af3_structural_assessment.csv": metrics,
        "ramachandran_angles.csv": angles,
        "representative_pae.csv": pae_rows,
    }

    for filename, rows in tables.items():

        write_csv(out / filename, rows)

    summary = {
        "status": "PASS",
        "mode": args.mode,
        "dataset_version": "v1",
        "master_population": EXPECTED,
        "assessed_peptides": len(metrics),
        "ramachandran_pairs": len(angles),
        "representative_peptide": representative_id,
        "representative_selection":
            "Closest to median mean PAE among peptides of length 15-25",
        "master_sha256": sha256(MASTER),
        "af3_quality_report_sha256": sha256(QUALITY),
        "script_sha256": sha256(Path(__file__)),
        "output_sha256": {
            name: sha256(out / name)
            for name in tables
        },
    }

    (out / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print(json.dumps(summary, indent=2))

    print("AF3_STRUCTURAL_ASSESSMENT: PASS")


if __name__ == "__main__":
    main()
