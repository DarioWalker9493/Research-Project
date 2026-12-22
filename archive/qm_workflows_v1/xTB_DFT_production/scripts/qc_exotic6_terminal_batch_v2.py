#!/usr/bin/env python3
"""Independent chemistry and geometry audit for Exotic6."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem

from qc_exotic_chemistry_v1 import expected_reference


ROOT = Path(__file__).resolve().parents[4]
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

COHORT = ART / "exotic43_chemistry_cohort_v1.csv"
PREFLIGHT = ART / "exotic6_terminal_preflight_v1.json"

SCRIPTS = ROOT / "src/qm/xTB_DFT_production/scripts"

PREP_SCRIPT = SCRIPTS / "prepare_exotic6_terminal_v1.py"
RECOVERY_SCRIPT = SCRIPTS / "recover_exotic6_obzl_rotation_v1.py"
RECOVERY_PID = "dbaasps_12462"
ACETYL_HELPER = SCRIPTS / "prepare_one_terminal_n_acyl.py"

PREPARED = (
    ROOT / "data/qm/msa_free/xtb_recovery/"
    "exotic6_terminal_prep_v1"
)

REPORT = ART / "exotic6_terminal_independent_qc_v2.json"

CASES = {
    "dbaasps_12462": ("NONE", "OBzl", 3),
    "dbaasps_12464": ("NONE", "OMe", 3),
    "dbaasps_12465": ("NONE", "OMe", 2),
    "dbaasps_13733": ("NONE", "OMe", 7),
    "dbaasps_18183": ("NONE", "NME", 6),
    "dbaasps_3344": ("ACT", "NME", 3),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()

    with Path(path).open("rb") as f:
        for block in iter(
            lambda: f.read(1 << 20), b""
        ):
            h.update(block)

    return h.hexdigest()


def audit(pid, row):
    nterm, cterm, charge = CASES[pid]
    seq = row["sequence"]

    folder = PREPARED / pid

    files = {
        "xyz": folder / "input.xyz",
        "pdb": folder / "input.pdb",
        "topology": folder / "topology.json",
    }

    manifest_path = folder / "prep_report.json"

    for path in [*files.values(), manifest_path]:
        require(path.is_file(), f"Missing {path}")

    manifest = json.loads(manifest_path.read_text())

    expected_runner = (
        RECOVERY_SCRIPT if pid == RECOVERY_PID else PREP_SCRIPT
    )

    # Provenance and integrity
    for name, path in files.items():
        require(
            sha(path) == manifest[f"{name}_sha256"],
            f"{name} SHA mismatch"
        )

    require(
        manifest["peptide_id"] == pid,
        "ID mismatch"
    )

    require(
        manifest["status"] == "PREP_QC_PASS_NOT_QM",
        "Unexpected preparation status"
    )

    require(
        (
            manifest["n_terminus"],
            manifest["c_terminus"]
        ) == (nterm, cterm),
        "Manifest terminal chemistry mismatch"
    )

    require(
        (
            row["n_terminus"],
            row["c_terminus"]
        ) == (nterm, cterm),
        "Cohort terminal chemistry mismatch"
    )

    require(
        manifest["charge_provisional"] == charge,
        "Charge mismatch"
    )

    require(
        manifest["multiplicity_provisional"] == 1,
        "Multiplicity mismatch"
    )

    for field, source in (
        ("runner_sha256", expected_runner),
        ("cohort_sha256", COHORT),
        ("preflight_sha256", PREFLIGHT),
        ("acetyl_helper_sha256", ACETYL_HELPER),
        (
            "source_af3_sha256",
            Path(row["af3_model_cif"])
        ),
    ):
        require(
            source.is_file(),
            f"Missing provenance source: {source}"
        )

        require(
            manifest[field] == sha(source),
            f"Provenance mismatch: {field}"
        )

    rotation = None
    rotation_path = folder / "rotation_audit.json"

    if pid == RECOVERY_PID:
        require(
            manifest.get("preparation_method")
            == "OBZL_ROTATION_RECOVERY",
            "Incorrect recovery method"
        )

        require(
            rotation_path.is_file()
            and manifest.get("rotation_audit_sha256")
            == sha(rotation_path),
            "Rotation audit integrity failure"
        )

        rotation = json.loads(rotation_path.read_text())

        require(
            manifest.get("original_runner_sha256")
            == sha(PREP_SCRIPT)
            and rotation["original_runner_sha256"]
            == sha(PREP_SCRIPT)
            and rotation["recovery_runner_sha256"]
            == sha(RECOVERY_SCRIPT)
            and rotation["source_af3_sha256"]
            == sha(Path(row["af3_model_cif"])),
            "Recovery provenance mismatch"
        )

        original = rotation["original_geometry"]
        selected = rotation["selection"]
        scan = rotation["screen"]

        require(
            original["status"] == "CLASH_CONFIRMED"
            and original["original_qc_exception"]
            == manifest["original_qc_failure"]
            and any(
                {
                    c["atom1_index_1based"],
                    c["atom2_index_1based"]
                } == {77, 106}
                and abs(c["distance_A"] - 1.184) < 0.02
                for c in original["severe_clashes"]
            ),
            "Original OBzl clash not documented correctly"
        )

        require(
            scan["step_degrees"] == 10
            and scan["clash_threshold_A"] == 1.65
            and [
                x["angle_degrees"]
                for x in scan["evaluated_angles"]
            ] == list(range(0, 360, 10)),
            "Incomplete rotational screen"
        )

        eligible_angles = sorted(
            (
                x for x in scan["evaluated_angles"]
                if x["severe_clash_count"] == 0
                and x["angle_degrees"] not in {
                    z["angle_degrees"]
                    for z in scan["qc_rejected_candidates"]
                }
            ),
            key=lambda x: (
                -x["minimum_nonbonded_heavy_A"],
                x["angle_degrees"]
            )
        )

        require(
            eligible_angles
            and selected["angle_degrees"]
            == eligible_angles[0]["angle_degrees"]
            == manifest["rotation_degrees"]
            and selected["severe_clash_count"] == 0
            and selected["original_preparation_qc"] == "PASS",
            "Invalid OBzl rotation selection"
        )
    else:
        require(
            not rotation_path.exists(),
            "Unexpected rotation audit for standard preparation"
        )

    # Topology
    top = json.loads(files["topology"].read_text())

    atoms = top["atoms"]
    bonds = [
        tuple(pair)
        for pair in top["bonds_0_based"]
    ]

    n = len(atoms)

    require(
        n == manifest["qc"]["atoms"],
        "Atom count mismatch"
    )

    require(
        len(bonds) == manifest["qc"]["bonds"],
        "Bond count mismatch"
    )

    require(
        [a["index"] for a in atoms] == list(range(n)),
        "Atom index mismatch"
    )

    require(
        len({
            tuple(sorted(pair))
            for pair in bonds
        }) == len(bonds),
        "Duplicate bonds"
    )

    require(
        all(
            0 <= i < n and 0 <= j < n and i != j
            for i, j in bonds
        ),
        "Invalid bond indices"
    )

    require(
        all(
            0 <= a["residue_index"] < len(seq)
            for a in atoms
        ),
        "Invalid residue indices"
    )

    # XYZ
    lines = files["xyz"].read_text().splitlines()

    require(
        int(lines[0]) == n and len(lines) == n + 2,
        "XYZ count mismatch"
    )

    records = [
        line.split()
        for line in lines[2:]
    ]

    require(
        all(len(line) == 4 for line in records),
        "Malformed XYZ"
    )

    xyz = np.array([
        list(map(float, line[1:]))
        for line in records
    ])

    require(
        xyz.shape == (n, 3)
        and np.isfinite(xyz).all(),
        "Invalid coordinates"
    )

    require(
        [line[0] for line in records]
        == [a["element"] for a in atoms],
        "XYZ element mismatch"
    )

    # PDB/XYZ consistency
    pdb_lines = [
        line
        for line in files["pdb"].read_text().splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]

    require(
        len(pdb_lines) == n,
        "PDB atom count mismatch"
    )

    require(
        [line[12:16].strip() for line in pdb_lines]
        == [a["name"] for a in atoms],
        "PDB atom order mismatch"
    )

    require(
        [
            line[76:78].strip().capitalize()
            for line in pdb_lines
        ] == [a["element"] for a in atoms],
        "PDB element mismatch"
    )

    pdb_xyz = np.array([
        [
            float(line[k:k+8])
            for k in (30, 38, 46)
        ]
        for line in pdb_lines
    ])

    require(
        float(np.max(np.abs(xyz - pdb_xyz))) < 0.0011,
        "PDB/XYZ coordinate mismatch"
    )

    # Independently constructed chemical reference
    ref = expected_reference(seq, nterm, cterm)

    require(
        Chem.GetFormalCharge(ref) == charge,
        "Independent formal charge mismatch"
    )

    require(
        ref.GetNumAtoms() == n,
        "Independent total atom count mismatch"
    )

    require(
        Counter(a["element"] for a in atoms)
        == Counter(
            a.GetSymbol()
            for a in ref.GetAtoms()
        ),
        "Independent molecular formula mismatch"
    )

    # Translation of new topology names to reference names
    aliases = {
        "OX": "OXT",
        "CM": "MT",
        "BC": "BZ0",
    }

    aliases.update({
        f"R{k}": f"BZ{k}"
        for k in range(1, 7)
    })

    def atom_key(atom):
        name = atom["name"]

        if atom["residue_index"] == len(seq) - 1:
            name = aliases.get(name, name)

        return atom["residue_index"] + 1, name

    top_heavy = {
        i: (atom_key(a), a["element"])
        for i, a in enumerate(atoms)
        if a["element"] != "H"
    }

    ref_heavy = {}
    ref_h = Counter()

    for atom in ref.GetAtoms():
        if atom.GetSymbol() == "H":
            parent = atom.GetNeighbors()[0]
            info = parent.GetPDBResidueInfo()

            require(
                info is not None,
                "Unnamed reference H parent"
            )

            ref_h[(
                info.GetResidueNumber(),
                info.GetName().strip()
            )] += 1

        else:
            info = atom.GetPDBResidueInfo()

            require(
                info is not None,
                "Unnamed reference heavy atom"
            )

            ref_heavy[atom.GetIdx()] = (
                (
                    info.GetResidueNumber(),
                    info.GetName().strip()
                ),
                atom.GetSymbol()
            )

    require(
        Counter(top_heavy.values())
        == Counter(ref_heavy.values()),
        "Independent heavy-atom identity mismatch"
    )

    ref_bonds = {
        frozenset((
            ref_heavy[b.GetBeginAtomIdx()],
            ref_heavy[b.GetEndAtomIdx()]
        ))
        for b in ref.GetBonds()
        if (
            b.GetBeginAtomIdx() in ref_heavy
            and b.GetEndAtomIdx() in ref_heavy
        )
    }

    actual_bonds = {
        frozenset((
            top_heavy[i],
            top_heavy[j]
        ))
        for i, j in bonds
        if i in top_heavy and j in top_heavy
    }

    require(
        actual_bonds == ref_bonds,
        "Independent heavy-atom graph mismatch"
    )

    # All bonded distances
    adj = [set() for _ in atoms]

    for i, j in bonds:
        adj[i].add(j)
        adj[j].add(i)

        d = float(np.linalg.norm(
            xyz[i] - xyz[j]
        ))

        if "H" in (
            atoms[i]["element"],
            atoms[j]["element"]
        ):
            low, high = 0.70, 1.35
        else:
            low, high = 1.05, 2.15

        require(
            low <= d <= high,
            f"Bond geometry {i}-{j}: {d:.3f} A"
        )

    # Hydrogen-parent connectivity
    actual_h = Counter()

    for i, atom in enumerate(atoms):
        if atom["element"] != "H":
            continue

        require(
            len(adj[i]) == 1,
            f"Hydrogen {i} has invalid degree"
        )

        parent = next(iter(adj[i]))

        require(
            atoms[parent]["element"] != "H",
            "H-H bond detected"
        )

        actual_h[atom_key(atoms[parent])] += 1

    require(
        actual_h == ref_h,
        "Independent hydrogen connectivity mismatch"
    )

    # Alpha-carbon chirality
    by_res = {
        (
            a["residue_index"] + 1,
            a["name"]
        ): a["index"]
        for a in atoms
    }

    stereo_checked = 0

    for res in range(1, len(seq) + 1):
        if (res, "CB") not in by_res:
            require(
                seq[res - 1] == "G",
                f"Unexpected missing CB at {res}"
            )
            continue

        ids = {
            name: by_res[(res, name)]
            for name in ("N", "CA", "C", "CB")
        }

        ca = xyz[ids["CA"]]

        determinant = float(np.linalg.det(
            np.stack([
                xyz[ids[name]] - ca
                for name in ("N", "C", "CB")
            ])
        ))

        require(
            determinant > 0.40,
            f"Non-L/degenerate CA at {res}: "
            f"{determinant:.3f}"
        )

        stereo_checked += 1

    # Nonbonded heavy-atom clashes
    heavy = sorted(top_heavy)
    minimum = float("inf")
    geometry_reviews = []

    for k, i in enumerate(heavy):
        near = {i} | adj[i]

        for neighbor in adj[i]:
            near.update(adj[neighbor])

        for j in heavy[k + 1:]:
            if j in near:
                continue

            d = float(np.linalg.norm(
                xyz[i] - xyz[j]
            ))

            minimum = min(minimum, d)

            if d < 1.65:
                if (
                    pid == "dbaasps_3344"
                    and (i, j) == (2, 17)
                    and 1.55 <= d < 1.65
                ):
                    geometry_reviews.append({
                        "atom_indices_0based": [i, j],
                        "atom_names": [
                            atoms[i]["name"],
                            atoms[j]["name"]
                        ],
                        "distance_A": round(d, 6),
                        "classification":
                            "PREOPTIMIZATION_GEOMETRY_REVIEW"
                    })
                else:
                    raise ValueError(
                        f"Severe heavy clash {i}-{j}: "
                        f"{d:.3f} A"
                    )

    recovered_cap_min = None

    if rotation is not None:
        cap_names = (
            {"OX", "BC"}
            | {f"R{k}" for k in range(1, 7)}
        )
        cap_ids = {
            a["index"] for a in atoms
            if a["residue_index"] == len(seq) - 1
            and a["name"] in cap_names
        }

        require(
            len(cap_ids) == 8,
            "OBzl cap atom inventory mismatch"
        )

        recovered_cap_min = float("inf")

        for k, i in enumerate(heavy):
            excluded = {i} | adj[i]
            for nb in adj[i]:
                excluded.update(adj[nb])

            for j in heavy[k + 1:]:
                if i not in cap_ids and j not in cap_ids:
                    continue
                if j in excluded:
                    continue

                d = float(np.linalg.norm(xyz[i] - xyz[j]))
                recovered_cap_min = min(
                    recovered_cap_min, d
                )

        require(
            np.isfinite(recovered_cap_min)
            and recovered_cap_min >= 1.65
            and abs(
                recovered_cap_min
                - rotation["selection"][
                    "minimum_nonbonded_heavy_A"
                ]
            ) < 0.002,
            "Saved OBzl geometry differs from rotation audit"
        )

    # OBzl aromatic ring geometry
    aromatic_rms = None

    if cterm == "OBzl":
        ring = np.array([
            xyz[by_res[(len(seq), f"R{k}")]]
            for k in range(1, 7)
        ])

        centered = ring - ring.mean(axis=0)

        _, _, vh = np.linalg.svd(
            centered,
            full_matrices=False
        )

        aromatic_rms = float(np.sqrt(
            np.mean((centered @ vh[-1]) ** 2)
        ))

        require(
            aromatic_rms < 0.10,
            f"Benzyl ring nonplanar: "
            f"RMS={aromatic_rms:.3f} A"
        )

    return {
        "peptide_id": pid,
        "status": (
            "PREOPTIMIZATION_GEOMETRY_REVIEW_ALLOWED"
            if geometry_reviews
            else "INDEPENDENT_PREP_QC_PASS_NOT_QM"
        ),
        "sequence": seq,
        "n_terminus": nterm,
        "c_terminus": cterm,
        "formal_charge": charge,
        "atom_count": n,
        "heavy_bond_count": len(actual_bonds),
        "hydrogen_count": sum(
            a["element"] == "H"
            for a in atoms
        ),
        "ca_stereocenters_checked": stereo_checked,
        "minimum_nonbonded_heavy_A": (
            None if minimum == float("inf")
            else round(minimum, 3)
        ),
        "benzyl_ring_plane_rms_A": (
            None if aromatic_rms is None
            else round(aromatic_rms, 4)
        ),
        "prep_report_sha256": sha(manifest_path),
        "geometry_reviews": geometry_reviews,
        "recovery": (
            {
                "rotation_degrees":
                    rotation["selection"]["angle_degrees"],
                "original_clash_count": len(
                    rotation["original_geometry"]["severe_clashes"]
                ),
                "final_min_cap_heavy_A":
                    round(recovered_cap_min, 4),
                "rotation_audit_sha256": sha(rotation_path)
            }
            if rotation is not None else None
        ),
    }


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--write",
        action="store_true"
    )

    args = parser.parse_args()

    with COHORT.open(
        newline="", encoding="utf-8"
    ) as f:
        rows = {
            r["peptide_id"]: r
            for r in csv.DictReader(f)
        }

    require(
        len(rows) == 43
        and all(pid in rows for pid in CASES),
        "Frozen cohort mismatch"
    )

    results = []

    for pid in CASES:
        try:
            result = audit(pid, rows[pid])

            label = (
                "REVIEW_OPT_ALLOWED"
                if result["status"]
                == "PREOPTIMIZATION_GEOMETRY_REVIEW_ALLOWED"
                else "PASS"
            )
            print(
                f"{label} {pid:17s} "
                f"atoms={result['atom_count']:4d} "
                f"q={result['formal_charge']:+d} "
                f"minHeavy="
                f"{result['minimum_nonbonded_heavy_A']} A",
                flush=True
            )

        except Exception as e:
            result = {
                "peptide_id": pid,
                "status": "REVIEW",
                "reason": (
                    f"{type(e).__name__}: {e}"
                )
            }

            print(
                f"REVIEW {pid:17s} "
                f"{result['reason']}",
                flush=True
            )

        results.append(result)

    passed = sum(
        r["status"] == "INDEPENDENT_PREP_QC_PASS_NOT_QM"
        for r in results
    )

    reviewed = sum(
        r["status"] == "PREOPTIMIZATION_GEOMETRY_REVIEW_ALLOWED"
        for r in results
    )
    eligible = passed + reviewed

    status = (
        "INDEPENDENT_EXOTIC6_QC_PASS_NOT_QM"
        if passed == 6
        else "EXOTIC6_PREOPTIMIZATION_ALLOWED_WITH_REVIEW_NOT_QM"
        if eligible == 6 and reviewed == 1
        else "REVIEW_REQUIRED"
    )

    report = {
        "version": 2,
        "status": status,
        "passed": passed,
        "preoptimization_reviewed": reviewed,
        "preoptimization_eligible": eligible,
        "total": 6,
        "preparation_script_sha256": sha(PREP_SCRIPT),
        "qc_script_sha256": sha(Path(__file__)),
        "results": results,
        "limitations": [
            "Starting geometries only",
            "No xTB or DFT",
            "Topology does not encode bond orders",
            "Formal protonation is provisional",
            "No conformer search or minimization",
            "dbaasps_3344 contact is accepted only "
            "for preoptimization, not final chemistry release"
        ]
    }

    if args.write:
        require(
            eligible == 6,
            "Cannot write report: candidates not eligible"
        )
        with REPORT.open(
            "x", encoding="utf-8"
        ) as f:
            json.dump(report, f, indent=2)
            f.write("\n")

        print("REPORT:", REPORT)

    print()
    print(f"INDEPENDENT_QC_PASS: {passed}/6")
    print(f"GEOMETRY_REVIEW_OPT_ALLOWED: {reviewed}/6")
    print(f"PREOPTIMIZATION_ELIGIBLE: {eligible}/6")
    print(status)
    print("NO_XTB_OR_DFT")

    if eligible != 6:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
