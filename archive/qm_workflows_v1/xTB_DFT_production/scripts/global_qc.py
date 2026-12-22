#!/usr/bin/env python3
"""Global chemistry QC of the frozen xTB production population.

Uses existing chemistry-specific topology validators.
Does not modify original QM data or release structures for DFT.
Default execution: stratified, read-only QC pilot.
"""

import argparse
import csv
import hashlib
import json
import re
import multiprocessing as mp

from pathlib import Path
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from scipy.spatial import cKDTree
from openmm import unit
from openmm.app import PDBFile

import build_remaining_recovery_manifest_v1 as old
import run_full_msa_xtb_gfn2_v1 as full
import qc_full_msa_geometry_v7_2 as full_qc
import run_msa_free_supported_fallback_v1 as msa_qc

from audit_amd28_restart_topology_v2 import (
    build_topology,
    read_xyz,
)


# ============================================================
# Configuration
# ============================================================

ROOT = Path(__file__).resolve().parents[4]

QM = ROOT / "data/qm"

ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

GLOBAL = ROOT / "artifacts/qm_global/global_audit_v1"

CYCLES = ROOT / "artifacts/qm_global/opened_cycle_audit_v1"

OUT = ROOT / "artifacts/qm_global/global_qc_v1"

PREP = QM / "msa_free/prepared"

ORIGINAL = QM / "msa_free/xtb/gfn2_alpb_water"

THREE = QM / "msa_free/three_unmodified_repair_v1"

HEAVY_CLASH = 1.65
ALL_ATOM_CLASH = 0.55
STEREO_MIN_VOLUME = 0.20

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N",
    "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H",
    "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


# ============================================================
# Helpers
# ============================================================

def need(condition, message):

    if not condition:
        raise ValueError(message)


def sha(path):

    h = hashlib.sha256()

    with Path(path).open("rb") as f:

        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)

    return h.hexdigest()


def table(path):

    with Path(path).open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def read_json(path):

    return json.loads(Path(path).read_text())


def verify_checksums(folder):

    for line in (folder / "SHA256SUMS").read_text().splitlines():

        expected, name = line.split(maxsplit=1)

        path = folder / name.strip()

        need(
            path.is_file() and sha(path) == expected,
            f"Checksum mismatch: {path}",
        )


def write_csv(path, rows):

    fields = sorted({
        key for row in rows for key in row
    })

    with path.open("x", newline="", encoding="utf-8") as f:

        writer = csv.DictWriter(f, fieldnames=fields)

        writer.writeheader()
        writer.writerows(rows)


def truth(value):

    return str(value).strip().lower() == "true"


# ============================================================
# 1. Load frozen QC population and production evidence
# ============================================================

def load_context():

    verify_checksums(GLOBAL)
    verify_checksums(CYCLES)

    cycle_summary = read_json(CYCLES / "summary.json")

    need(
        cycle_summary["global_peptide_manifest_sha256"]
        == sha(GLOBAL / "peptide_manifest.csv"),
        "Opened-cycle audit refers to another production inventory",
    )

    need(
        cycle_summary["global_production_evidence_sha256"]
        == sha(GLOBAL / "production_evidence.csv"),
        "Opened-cycle audit refers to different production evidence",
    )

    population = {
        row["peptide_id"].lower(): row
        for row in table(CYCLES / "qc_population.csv")
    }

    excluded = {
        row["peptide_id"].lower()
        for row in table(CYCLES / "exclusions.csv")
    }

    inventory = {
        row["peptide_id"].lower(): row
        for row in table(GLOBAL / "peptide_manifest.csv")
    }

    need(len(population) == 9512, "Unexpected QC population")
    need(len(excluded) == 106, "Unexpected exclusion count")
    need(not excluded & population.keys(), "Excluded IDs in QC")

    metadata = old.get_metadata()

    full_rows = {
        row["xtb_case_id"]: row
        for row in full.read_manifest()
    }

    # Group identical evidence paths without dropping
    # alternative conformers or distinct recovery geometries.

    grouped = defaultdict(lambda: defaultdict(list))

    for row in table(GLOBAL / "production_evidence.csv"):

        pid = row["peptide_id"].lower()

        if pid not in population:
            continue

        if not truth(row["counted_as_production_success"]):
            continue

        if not row["geometry_path"]:
            continue

        key = (
            row["case_id"],
            row["geometry_path"],
        )

        grouped[pid][key].append(row)

    exotic = defaultdict(list)

    for row in table(ART / "exotic41_xtb_final_qc_v1.csv"):

        if (
            row["status"] == "CHEMISTRY_QC_PASS"
            and truth(row["feature_eligible"])
        ):

            exotic[row["peptide_id"].lower()].append(row)

    return (
        population,
        inventory,
        metadata,
        full_rows,
        grouped,
        exotic,
    )


# ============================================================
# 2. Optimization evidence
# ============================================================

from functools import lru_cache


@lru_cache(maxsize=1)
def completed_trajectory_records():

    report = ART / "completed_frames_19516671.csv"

    rows = table(report)

    need(
        len(rows) == 603,
        "Unexpected historical completed-frame count",
    )

    records = {
        r["peptide_id"].lower(): r
        for r in rows
    }

    need(
        len(records) == len(rows),
        "Duplicate historical trajectory records",
    )

    return records, report, sha(report)


def resolve_completed_trajectory(pid, source, meta):

    records, report, report_sha = completed_trajectory_records()

    need(pid in records, "No historical completed-frame record")

    row = records[pid]

    need(
        row["original_slurm_state"] == "COMPLETED",
        "Original ORCA calculation not COMPLETED",
    )

    need(
        row["classification"]
        == "ORCA_MARKER_CONVERGED_LAST_TRAJ_FRAME",
        "Historical trajectory not classified as converged",
    )

    need(
        row["partial_trailing_frame"].lower() == "false",
        "Incomplete historical trajectory",
    )

    need(
        not row["error"]
        and row["write_status"] in {
            "created", "previous_output_identical"
        },
        "Historical frame extraction error",
    )

    need(
        int(row["n_complete_frames"]) > 0,
        "No complete trajectory frames",
    )

    need(
        Path(row["source_trajectory"]).resolve()
        == source.resolve(),
        "Historical trajectory source mismatch",
    )

    need(
        (source.parent / "_ORCA_XTB_COMPLETE").is_file(),
        "Historical ORCA completion marker missing",
    )

    need(
        not (source.parent / "_ORCA_XTB_FAILED").exists(),
        "Conflicting ORCA failure marker",
    )

    need(
        int(row["charge"]) == int(meta["charge"]),
        "Historical ORCA charge mismatch",
    )

    target = ROOT / row["output_xyz"]

    expected_target = (
        QM / "msa_free/xtb_orca_native"
        / "crash_recovery_retries_20261017"
        / "recovered_complete"
        / pid / "final_from_traj.xyz"
    )

    need(
        target.resolve() == expected_target.resolve(),
        "Unexpected extracted frame location",
    )

    need(
        target.is_file(),
        "Extracted final trajectory frame missing",
    )

    digest = sha(target)

    need(
        digest == row["last_frame_sha256"],
        "Historical final-frame checksum mismatch",
    )

    elements, coords = read_xyz(target)

    need(
        len(elements) == int(row["natoms"]),
        "Historical final-frame atom count mismatch",
    )

    # Check the original ORCA log again where retained.

    log = source.parent / "orca.out"
    inp = source.parent / "orca.inp"

    if log.is_file():

        text = log.read_text(errors="replace")

        need(
            "ORCA TERMINATED NORMALLY" in text,
            "Historical ORCA normal termination missing",
        )

        need(
            re.search(
                r"OPTIMIZATION HAS CONVERGED",
                text, re.I
            ),
            "Historical ORCA optimization convergence missing",
        )

    if inp.is_file():

        need(
            "NATIVE-GFN2-XTB" in inp.read_text().upper(),
            "Historical ORCA GFN2 method mismatch",
        )

    return target, {
        "convergence_evidence":
            "VERIFIED_HISTORICAL_CONVERGED_FINAL_FRAME",
        "geometry_sha256": digest,
        "source_trajectory": str(source),
        "trajectory_frame_count": row["n_complete_frames"],
        "trajectory_recovery_report": str(report),
        "trajectory_recovery_report_sha256": report_sha,
        "optimization_log": str(log) if log.is_file() else "",
        "optimization_log_sha256": sha(log) if log.is_file() else "",
    }


def convergence_evidence(rows, target):

    expected = {
        row["recorded_sha256"]
        for row in rows
        if row["recorded_sha256"]
    }

    actual = sha(target)

    if expected:

        need(
            expected == {actual},
            "Recorded optimized geometry checksum mismatch",
        )

        return {
            "convergence_evidence": "HASH_LINKED_PRODUCTION_REPORT",
            "geometry_sha256": actual,
            "optimization_log": "",
        }

    sources = {row["source"] for row in rows}

    # The old completion markers alone are insufficient.
    # Inspect the original optimization output.

    folder = target.parent

    if "HISTORICAL_ORCA" in sources:

        need(
            target.name == "orca.xyz",
            "Trajectory requires independent final-frame reconciliation",
        )

        log = folder / "orca.out"
        inp = folder / "orca.inp"

        need(log.is_file(), "ORCA optimization log missing")
        need(inp.is_file(), "ORCA input missing")

        text = log.read_text(errors="replace")

        need(
            "NATIVE-GFN2-XTB" in inp.read_text().upper(),
            "ORCA GFN2 method not established",
        )

        need(
            "ORCA TERMINATED NORMALLY" in text,
            "ORCA normal termination not established",
        )

        need(
            re.search(
                r"OPTIMIZATION HAS CONVERGED",
                text,
                re.I,
            ) is not None,
            "ORCA geometry convergence not established",
        )

    elif "ORIGINAL_XTB" in sources:

        need(
            target.name == "xtbopt.xyz",
            "Unexpected standalone xTB geometry",
        )

        log = folder / "xtb_opt.out"

        need(log.is_file(), "xTB optimization log missing")

        text = log.read_text(errors="replace")

        stderr = folder / "xtb_opt.err"

        if stderr.is_file():
            text += "\n" + stderr.read_text(errors="replace")

        need(
            re.search(r"GFN2[-\s]+xTB", text, re.I),
            "Standalone GFN2 method not established",
        )

        need(
            re.search(r"normal termination of xtb", text, re.I),
            "xTB normal termination not established",
        )

        need(
            re.search(
                r"GEOMETRY OPTIMIZATION CONVERGED",
                text,
                re.I,
            ),
            "xTB geometry convergence not established",
        )

        need(
            not re.search(
                r"geometry optimization did not converge"
                r"|abnormal termination of xtb",
                text,
                re.I,
            ),
            "Conflicting xTB failure signal",
        )

    else:

        raise ValueError(
            "No hash-linked report or supported historical log"
        )

    return {
        "convergence_evidence": "ORIGINAL_OPTIMIZATION_LOG",
        "geometry_sha256": actual,
        "optimization_log": str(log),
        "optimization_log_sha256": sha(log),
    }


# ============================================================
# 3. Reference topology: MSA-free
# ============================================================

def restore_terminal_backbone_nh(topology, elements, original, pdb_path):

    atoms = list(topology.atoms())
    residues = list(topology.residues())

    adjacency = [set() for _ in atoms]

    for a, b in topology.bonds():
        adjacency[a.index].add(b.index)
        adjacency[b.index].add(a.index)

    disconnected = [
        a for a in atoms
        if not adjacency[a.index]
    ]

    if not disconnected:
        return ""

    # Only the experimentally observed parser issue is corrected:
    # one isolated backbone H on the final amidated residue.

    need(
        len(disconnected) == 1,
        "Unexpected number of disconnected reference atoms",
    )

    h = disconnected[0]

    need(
        len(residues) >= 2,
        "Terminal backbone repair requires two or more residues",
    )

    last = residues[-1]
    previous = residues[-2]

    names = {
        a.name: a
        for a in last.atoms()
    }

    prev_names = {
        a.name: a
        for a in previous.atoms()
    }

    need(
        all(k in names for k in (
            "N", "CA", "C", "H", "NT", "HT1", "HT2"
        )),
        "Expected amidated terminal atom identities missing",
    )

    need(
        h.residue == last
        and h.name == "H"
        and h.element.symbol == "H",
        "Disconnected atom is not terminal backbone H",
    )

    raw = [
        line for line in pdb_path.read_text().splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]

    need(len(raw) == len(atoms), "Raw PDB atom count mismatch")

    n = names["N"]

    need(
        raw[h.index][12:16].strip() == "H"
        and raw[n.index][12:16].strip() == "N",
        "Raw backbone N-H atom identity mismatch",
    )

    need(
        "C" in prev_names
        and adjacency[n.index] == {
            prev_names["C"].index,
            names["CA"].index,
        },
        "Unexpected backbone N connectivity",
    )

    # Confirm that the terminal amide itself is already correct.

    need(
        adjacency[names["NT"].index] == {
            names["C"].index,
            names["HT1"].index,
            names["HT2"].index,
        },
        "Terminal amide connectivity mismatch",
    )

    distance = float(np.linalg.norm(
        original[h.index] - original[n.index]
    ))

    need(
        0.90 <= distance <= 1.25,
        f"Original backbone N-H distance unexpected: {distance:.4f} A",
    )

    # Restore the chemically identified bond in memory only.
    # Never infer connectivity from the optimized geometry.

    topology.addBond(n, h)

    return (
        f"RESTORED_BACKBONE_NH:"
        f"{n.index+1}-{h.index+1}"
        f":original_distance={distance:.4f}A"
    )


def msa_reference(pid, meta, target):

    group = meta["_group"]

    row = {
        **meta,
        "peptide_id": pid,
        "group": group,
    }

    pdb_path = PREP / pid / f"{pid}_pH7.4.pdb"

    original_path = ORIGINAL / pid / "input.xyz"

    topology_source = ""

    if group == "amd_only":

        topology, elements, original = build_topology(
            pid, meta["sequence"]
        )

        topology_source = "CORRECTED_AMD_TOPOLOGY"

    elif group in {"act_amd", "n_acyl"}:

        topology, elements, original = msa_qc.capped_topology(
            pid, group, meta["sequence"]
        )

        topology_source = "CORRECTED_CAP_TOPOLOGY"

    elif group == "unmodified":

        # The three separately repaired peptides have
        # candidate-specific preparation references.

        if "three_unmodified_selected_v1" in str(target):

            candidate = target.parent.name

            pdb_path = (
                THREE / pid / "relaxed_v1"
                / candidate / "linear_relaxed.pdb"
            )

            original_path = target.parent / "input.xyz"

        pdb = PDBFile(str(pdb_path))

        topology = pdb.topology

        elements, original = read_xyz(original_path)

        pdb_elements = [
            atom.element.symbol
            for atom in topology.atoms()
        ]

        need(
            pdb_elements == elements,
            "Reference PDB/XYZ atom order mismatch",
        )

        coords = np.asarray(
            pdb.positions.value_in_unit(unit.angstrom)
        )

        need(
            np.linalg.norm(coords - original, axis=1).max()
            <= 0.025,
            "Reference PDB/XYZ coordinate mismatch",
        )

        topology_source = "STANDARD_UNMODIFIED_PDB"

    else:

        raise ValueError(f"Unsupported reference family: {group}")

    sequence = "".join(
        AA3.get(residue.name, "?")
        for residue in topology.residues()
    )

    need(
        sequence == meta["sequence"],
        "Reference sequence mismatch",
    )

    need(
        len(list(topology.chains())) == 1,
        "Unexpected chain count",
    )

    if group in {"amd_only", "act_amd", "n_acyl"}:

        restored = restore_terminal_backbone_nh(
            topology, elements, original, pdb_path
        )

        if restored:
            topology_source += ";" + restored

        # Reuse previously developed modification-specific QC.

        msa_qc.chemistry_qc(
            row,
            topology,
            elements,
            original,
            target,
        )

    return (
        topology,
        list(topology.bonds()),
        elements,
        original,
        0,
        topology_source,
        pdb_path,
        original_path,
    )


# ============================================================
# 4. Reference topology: Full-MSA
# ============================================================

def full_reference(row):

    original_path, elements = full.verify_case(row)

    pdb_path = full.file_under_root(
        row["pdb"],
        row["pdb_sha256"],
    )

    pdb = PDBFile(str(pdb_path))

    topology = pdb.topology

    atoms = list(topology.atoms())

    need(
        [atom.element.symbol for atom in atoms] == elements,
        "Full-MSA reference atom order mismatch",
    )

    original_elements, original = full_qc.xyz(original_path)

    need(
        original_elements == elements,
        "Full-MSA reference XYZ mismatch",
    )

    pdb_coords = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom)
    )

    need(
        np.linalg.norm(pdb_coords - original, axis=1).max()
        < 0.003,
        "Full-MSA reference coordinate mismatch",
    )

    bonds = full_qc.reference_bonds(
        row,
        original_path,
        pdb_path,
        pdb,
        atoms,
        elements,
    )

    source = (
        "EXPLICIT_TOPOLOGY_JSON"
        if (original_path.parent / "topology.json").is_file()
        else "FULL_MSA_UNMODIFIED_PDB"
    )

    return (
        topology,
        bonds,
        elements,
        original,
        int(row["disulfide_count"]),
        source,
        pdb_path,
        original_path,
    )


# ============================================================
# 5. Common chemistry and geometry QC
# ============================================================

def signed_volume(coords, center, neighbours):

    return float(np.linalg.det(np.stack([
        coords[i] - coords[center]
        for i in neighbours
    ])))


def validate_geometry(
    topology,
    bonds,
    elements,
    original,
    final,
    expected_disulfides,
):

    atoms = list(topology.atoms())

    need(
        len(atoms) == len(elements) == len(final),
        "Atom count mismatch",
    )

    edges = np.asarray([
        (a.index, b.index)
        for a, b in bonds
    ], dtype=int)

    need(len(edges) > 0, "Empty reference bond graph")

    adjacency = [set() for _ in atoms]

    disulfides = set()

    for i, j in edges:

        adjacency[i].add(j)
        adjacency[j].add(i)

        if atoms[i].name == atoms[j].name == "SG":

            disulfides.add(tuple(sorted((
                atoms[i].residue.index,
                atoms[j].residue.index,
            ))))

    need(
        len(disulfides) == expected_disulfides,
        "Reference disulfide count mismatch",
    )

    need(
        all(adjacency),
        "Disconnected reference atom",
    )

    need(
        all(
            len(adjacency[i]) == 1
            for i, e in enumerate(elements)
            if e == "H"
        ),
        "Invalid reference hydrogen valence",
    )

    # Vectorized covalent-bond checks.

    distances = np.linalg.norm(
        final[edges[:, 0]] - final[edges[:, 1]],
        axis=1,
    )

    before = np.linalg.norm(
        original[edges[:, 0]] - original[edges[:, 1]],
        axis=1,
    )

    for k, (i, j) in enumerate(edges):

        pair = {elements[i], elements[j]}

        if "H" in pair:
            low, high = 0.65, 1.45

        elif pair == {"S"}:
            low, high = 1.70, 2.50

        else:
            low, high = 0.85, 2.25

        need(
            low <= distances[k] <= high,
            f"Covalent bond {atoms[i].name}:{i+1}-"
            f"{atoms[j].name}:{j+1} "
            f"{distances[k]:.4f} A",
        )

    # Backbone and side-chain stereochemistry.

    stereo_ca = 0
    stereo_sidechain = 0

    for residue in topology.residues():

        names = {
            atom.name: atom.index
            for atom in residue.atoms()
        }

        centers = []

        if all(
            k in names for k in ("CA", "N", "C", "CB")
        ):

            centers.append((
                "CA",
                ("N", "C", "CB"),
            ))

        if residue.name == "ILE":

            centers.append((
                "CB",
                ("CA", "CG1", "CG2"),
            ))

        elif residue.name == "THR":

            centers.append((
                "CB",
                ("CA", "OG1", "CG2"),
            ))

        for center, neighbours in centers:

            need(
                center in names
                and all(k in names for k in neighbours),
                "Missing stereocenter atoms",
            )

            c = names[center]

            ids = [names[k] for k in neighbours]

            v0 = signed_volume(original, c, ids)
            v1 = signed_volume(final, c, ids)

            need(
                abs(v0) > STEREO_MIN_VOLUME
                and abs(v1) > STEREO_MIN_VOLUME
                and v0 * v1 > 0,
                f"Stereochemistry review: "
                f"residue {residue.index+1} {center}",
            )

            if center == "CA":
                stereo_ca += 1
            else:
                stereo_sidechain += 1

    # Fast steric checks using KD trees.

    need(
        not cKDTree(final).query_pairs(ALL_ATOM_CLASH),
        "Severe all-atom overlap",
    )

    heavy = [
        i for i, e in enumerate(elements)
        if e != "H"
    ]

    heavy_tree = cKDTree(final[heavy])

    for a, b in heavy_tree.query_pairs(HEAVY_CLASH):

        i, j = heavy[a], heavy[b]

        excluded = {i} | adjacency[i]

        for neighbour in adjacency[i]:

            excluded.update(adjacency[neighbour])

        need(
            j in excluded,
            f"Nonlocal heavy clash "
            f"{atoms[i].name}:{i+1}-"
            f"{atoms[j].name}:{j+1}: "
            f"{np.linalg.norm(final[i]-final[j]):.4f} A",
        )

    # Screen for possible transfer of a hydrogen to another
    # heavy atom. This is a review criterion, not proof of
    # altered protonation.

    for i, element in enumerate(elements):

        if element != "H":
            continue

        parent = next(iter(adjacency[i]))

        parent_distance = np.linalg.norm(
            final[i] - final[parent]
        )

        for local in heavy_tree.query_ball_point(
            final[i], 1.20
        ):

            j = heavy[local]

            if j == parent:
                continue

            other_distance = np.linalg.norm(
                final[i] - final[j]
            )

            need(
                other_distance + 0.15 >= parent_distance,
                f"Possible proton transfer: H {i+1} "
                f"from {parent+1} towards {j+1}",
            )

    return {
        "atom_count": len(atoms),
        "reference_bond_count": len(edges),
        "disulfide_count": len(disulfides),
        "ca_stereocenters_checked": stereo_ca,
        "sidechain_stereocenters_checked": stereo_sidechain,
        "maximum_bond_delta_angstrom": round(
            float(np.max(np.abs(distances - before))),
            6,
        ),
    }


# ============================================================
# 6. Previously independently validated exotic chemistry
# ============================================================

def validate_exotic(pid, target, exotic):

    matches = [
        row for row in exotic[pid]
        if ROOT / row["output_dir"] / "xtbopt.xyz" == target
    ]

    need(
        len(matches) == 1,
        "No matching independent exotic chemistry report",
    )

    row = matches[0]

    need(
        sha(target) == row["optimized_sha256"],
        "Exotic optimized geometry checksum mismatch",
    )

    original_path = ROOT / row["input_xyz"]

    need(
        sha(original_path) == row["input_sha256"],
        "Exotic reference input checksum mismatch",
    )

    original_elements, original = read_xyz(original_path)
    elements, coords = read_xyz(target)

    need(
        original_elements == elements,
        "Exotic atom order/composition mismatch",
    )

    need(
        int(row["issue_count"]) == 0,
        "Independent exotic chemistry issues",
    )

    need(
        not cKDTree(coords).query_pairs(ALL_ATOM_CLASH),
        "Exotic all-atom overlap",
    )

    return {
        "topology_source": row["reference_family"],
        "geometry_validation": "REVERIFIED_INDEPENDENT_EXOTIC_QC",
        "atom_count": len(elements),
        "reference_xyz": str(original_path),
        "reference_xyz_sha256": sha(original_path),
        "previous_qc_report": str(
            ART / "exotic41_xtb_final_qc_v1.csv"
        ),
        "previous_qc_report_sha256": sha(
            ART / "exotic41_xtb_final_qc_v1.csv"
        ),
    }


# ============================================================
# 7. Validate each candidate
# ============================================================

def validate_candidate(pid, key, rows):

    (
        population,
        inventory,
        metadata,
        full_rows,
        grouped,
        exotic,
    ) = CONTEXT

    case, geometry = key

    target = ROOT / geometry

    sources = sorted({
        row["source"] for row in rows
    })

    cohort = population[pid]["qm_production_cohort"]

    result = {
        "peptide_id": pid.upper(),
        "cohort": cohort,
        "case_id": case,
        "geometry_path": str(target),
        "sources": ";".join(sources),
        "production_references": ";".join(sorted({
            row["reference"]
            for row in rows
        })),
        "status": "REVIEW",
        "reason": "",
        "final_geometry_selected": False,
        "dft_release": "NO",
    }

    try:

        need(
            target.is_file() and target.stat().st_size > 0,
            "Missing candidate geometry",
        )

        if target.name == "orca_trj.xyz":

            need(
                cohort == "MSA_FREE"
                and "HISTORICAL_ORCA" in sources,
                "Unsupported trajectory source",
            )

            target, convergence = resolve_completed_trajectory(
                pid, target, metadata[pid]
            )

            result["geometry_path"] = str(target)

            result.update(convergence)

        else:

            result.update(
                convergence_evidence(rows, target)
            )

        if cohort == "FULL_MSA":

            row = full_rows[case]

            need(
                row["peptide_id"].lower() == pid,
                "Full-MSA candidate identity mismatch",
            )

            reference = full_reference(row)

            result["charge"] = row["charge"]
            result["multiplicity"] = row["multiplicity"]

        else:

            meta = metadata[pid]

            result["charge"] = meta["charge"]
            result["multiplicity"] = meta["multiplicity"]

            if meta["_group"] == "exotic":

                result.update(
                    validate_exotic(pid, target, exotic)
                )

                result["status"] = "QC_PASS_INHERITED"

                return result

            reference = msa_reference(pid, meta, target)

        (
            topology,
            bonds,
            elements,
            original,
            disulfides,
            source,
            pdb_path,
            original_path,
        ) = reference

        final_elements, final = read_xyz(target)

        need(
            final_elements == elements,
            "Final atom order/composition mismatch",
        )

        result.update({
            "topology_source": source,
            "reference_pdb": str(pdb_path),
            "reference_pdb_sha256": sha(pdb_path),
            "reference_xyz": str(original_path),
            "reference_xyz_sha256": sha(original_path),
        })

        topology_json = original_path.parent / "topology.json"

        if source == "EXPLICIT_TOPOLOGY_JSON":

            result["topology_json"] = str(topology_json)

            result["topology_json_sha256"] = sha(topology_json)

        result.update(
            validate_geometry(
                topology,
                bonds,
                elements,
                original,
                final,
                disulfides,
            )
        )

        result["status"] = "QC_PASS"

    except Exception as exc:

        result["reason"] = f"{type(exc).__name__}: {exc}"

    return result


# ============================================================
# 8. Peptide-level QC
# ============================================================

def process_peptide(pid):

    population, inventory, metadata, full_rows, grouped, exotic = (
        CONTEXT
    )

    records = []

    for key, rows in sorted(grouped.get(pid, {}).items()):

        records.append(
            validate_candidate(pid, key, rows)
        )

    passed = [
        row for row in records
        if row["status"] in {
            "QC_PASS",
            "QC_PASS_INHERITED",
        }
    ]

    review = [
        row for row in records
        if row["status"] == "REVIEW"
    ]

    result = {
        "peptide_id": pid.upper(),
        "cohort": population[pid]["qm_production_cohort"],
        "af3_group": inventory[pid]["af3_group"],
        "af3_screen_status": inventory[pid]["af3_screen_status"],
        "borderline_nc_review":
            population[pid]["borderline_nc_review"],
        "candidate_count": len(records),
        "passing_candidates": len(passed),
        "review_candidates": len(review),
        "status": (
            "HAS_QC_PASS_CANDIDATE"
            if passed
            else "REVIEW_NO_PASSING_CANDIDATE"
        ),
        "final_geometry_selected": False,
        "dft_release": "NO",
    }

    if not records:

        result["reason"] = "NO_LOCATED_GEOMETRY_CANDIDATE"

    return result, records


# ============================================================
# 9. Stratified pilot selection
# ============================================================

def select_pilot(context):

    population, inventory, metadata, full_rows, grouped, exotic = (
        context
    )

    strata = defaultdict(set)

    for pid in sorted(population):

        if population[pid]["qm_production_cohort"] == "MSA_FREE":

            group = metadata[pid]["_group"]

        else:

            group = (
                "FULL_MSA/"
                + inventory[pid]["af3_group"]
            )

        strata[group].add(pid)

        for rows in grouped.get(pid, {}).values():

            for row in rows:

                strata["SOURCE/" + row["source"]].add(pid)

    selected = set()

    for name, pids in sorted(strata.items()):

        ordered = sorted(pids)

        selected.update(ordered[:2])

        selected.add(ordered[-1])

    # Include the automatically identified borderline cases.

    selected.update(
        pid
        for pid, row in population.items()
        if truth(row["borderline_nc_review"])
    )

    return sorted(selected)


# ============================================================
# 10. Execution and reporting
# ============================================================

def main():

    global CONTEXT

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--all",
        action="store_true",
        help="Run the complete frozen QC population.",
    )

    parser.add_argument(
        "--workers",
        type=int,
        default=1,
    )

    args = parser.parse_args()

    need(args.workers >= 1, "Invalid worker count")

    if args.all:

        need(
            not OUT.exists(),
            f"Refusing to overwrite existing QC: {OUT}",
        )

    CONTEXT = load_context()

    population = CONTEXT[0]

    selected = (
        sorted(population)
        if args.all
        else select_pilot(CONTEXT)
    )

    print("FROZEN_QC_POPULATION:", len(population))

    print("MODE:", "FULL" if args.all else "PILOT")

    print("SELECTED_PEPTIDES:", len(selected))

    peptide_results = []
    candidate_results = []

    def consume(results):

        for index, (peptide, candidates) in enumerate(
            results, 1
        ):

            peptide_results.append(peptide)

            candidate_results.extend(candidates)

            if not args.all or index % 100 == 0:

                print(
                    f"{index}/{len(selected)}",
                    peptide["peptide_id"],
                    peptide["status"],
                    f"PASS={peptide['passing_candidates']}",
                    f"REVIEW={peptide['review_candidates']}",
                    flush=True,
                )

            if not args.all:

                for row in candidates:

                    print(
                        "   ",
                        row["status"],
                        row["sources"],
                        row["reason"],
                        flush=True,
                    )

    if args.workers == 1:

        consume(map(process_peptide, selected))

    else:

        with ProcessPoolExecutor(
            max_workers=args.workers,
            mp_context=mp.get_context("fork"),
        ) as pool:

            consume(
                pool.map(
                    process_peptide,
                    selected,
                    chunksize=5,
                )
            )

    need(
        len(peptide_results) == len(selected),
        "Peptide QC accounting mismatch",
    )

    summary = {
        "mode": "FULL" if args.all else "PILOT",
        "frozen_qc_population": len(population),
        "checked_peptides": len(peptide_results),
        "checked_candidates": len(candidate_results),

        "peptide_status": dict(Counter(
            row["status"]
            for row in peptide_results
        )),

        "candidate_status": dict(Counter(
            row["status"]
            for row in candidate_results
        )),

        "review_reasons": dict(Counter(
            row["reason"]
            for row in candidate_results
            if row["status"] == "REVIEW"
        ).most_common()),

        "qc_population_sha256": sha(
            CYCLES / "qc_population.csv"
        ),

        "production_evidence_sha256": sha(
            GLOBAL / "production_evidence.csv"
        ),

        "global_qc_script_sha256": sha(Path(__file__)),

        "heavy_clash_threshold_angstrom": HEAVY_CLASH,

        "all_atom_clash_threshold_angstrom": ALL_ATOM_CLASH,

        "final_geometry_selection": False,
        "final_chemistry_release": False,
        "dft_release": False,
    }

    print("\n===== GLOBAL CHEMISTRY QC =====")

    print(json.dumps(summary, indent=2))

    if not args.all:

        print("\nPILOT_COMPLETE")
        print("NO_FILES_MODIFIED")
        return

    OUT.mkdir(parents=True, exist_ok=False)

    write_csv(
        OUT / "candidate_qc.csv",
        candidate_results,
    )

    write_csv(
        OUT / "peptide_qc.csv",
        peptide_results,
    )

    with (OUT / "summary.json").open("x") as f:

        json.dump(summary, f, indent=2)
        f.write("\n")

    with (OUT / "SHA256SUMS").open("x") as f:

        for path in sorted(OUT.iterdir()):

            if path.name != "SHA256SUMS":

                f.write(f"{sha(path)}  {path.name}\n")

    print("\nGLOBAL_QC_COMPLETE")
    print("OUTPUT:", OUT)
    print("NO_ORIGINAL_QM_FILES_MODIFIED")
    print("NO_FINAL_GEOMETRY_SELECTION")
    print("NO_DFT_RELEASE")


if __name__ == "__main__":
    main()
