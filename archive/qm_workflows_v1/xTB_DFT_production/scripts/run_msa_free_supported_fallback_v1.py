#!/usr/bin/env python3
"""Chemistry-gated recovery for remaining supported MSA-free peptides.

Supported groups: amd_only, act_amd, n_acyl.
No original or previous recovery results are modified.
"""
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile, Topology
from scipy.spatial import cKDTree

from audit_amd28_restart_topology_v2 import (
    build_topology, check_candidate, read_xyz, sha
)

ROOT = Path("/data/users/dwalker/Research-Project")
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"
MANIFEST = ART / "msa_free_remaining_recovery_v1.csv"
AF3 = ROOT / "artifacts/alphafold3/af3_final_qc_manifest.csv"
PREP = ROOT / "data/qm/msa_free/prepared"
ORIG = ROOT / "data/qm/msa_free/xtb/gfn2_alpb_water"
BASE = ROOT / "data/qm/msa_free/xtb_recovery"
DEST = BASE / "msa_free_supported_fallback_v1"
PLAN = ART / "msa_free_supported_fallback_plan_v1.json"
AUDIT = ART / "msa_free_supported_fallback_inventory_v1.csv"
XTB = Path("/data/users/dwalker/conda-envs/research-project/bin/xtb")

PENDING = {
    "dbaasps_18704", "dbaasps_10646", "dbaasps_10647",
    "dbaasps_10648", "dbaasps_5852", "dbaasps_5970"
}

REVIEW = {
    "dbaasps_10727", "dbaasps_22678",
    "dbaasps_22685", "dbaasps_6852", "dbaasps_23079"
}

ORCA_RUNNING = {"dbaaspr_11074"}

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
    "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"
}

NORMAL = re.compile(
    r"^\s*normal termination of xtb\s*$", re.I | re.M
)
CONV = re.compile(
    r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED", re.I
)
BAD = re.compile(
    r"abnormal termination of xtb|"
    r"SCF (?:is )?not converged|"
    r"self consistent charge iterator did not converge|"
    r"geometry optimization did not converge|"
    r"optimizer_relax: internal rational function error",
    re.I
)


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def previous_success_ids():
    ids = set()
    exact = table(
        ART / "exact_terminal_overlap_batch_v1_manifest.csv"
    )
    if len(exact) != 14:
        raise ValueError("Expected 14 exact-linear recoveries")

    for row in exact:
        pid = row["peptide_id"]
        folder = BASE / "exact_linear_selected_v1" / pid
        marker = folder / "SELECTED_XTB_COMPLETE"
        selection_path = folder / "selection.json"

        if not marker.is_file() or not selection_path.is_file():
            raise ValueError(f"Missing exact-linear success: {pid}")

        selection = json.loads(selection_path.read_text())
        chosen = selection.get("selected_candidate")
        matches = [
            x for x in selection.get("attempts", [])
            if x.get("candidate") == chosen
            and x.get("status") == "PASS"
        ]
        final = folder / str(chosen) / "xtbopt.xyz"

        if (
            selection.get("peptide_id") != pid
            or len(matches) != 1
            or not final.is_file()
            or sha(final) != matches[0]["xtbopt_sha256"]
        ):
            raise ValueError(f"Exact-linear QC mismatch: {pid}")

        ids.add(pid)

    for filename, expected in (
        ("unmodified_completed_15_accepted_v1.csv", 15),
        ("msa_free_new10_accepted_v1.csv", 10),
    ):
        rows = table(ART / filename)
        new_ids = {r["peptide_id"] for r in rows}

        if (
            len(rows) != expected
            or len(new_ids) != expected
            or new_ids & ids
            or any(
                r.get("status")
                != "INDEPENDENT_CHEMISTRY_QC_PASS"
                for r in rows
            )
        ):
            raise ValueError(f"QC manifest mismatch: {filename}")

        ids.update(new_ids)

    if len(ids) != 39:
        raise ValueError("Expected 39 distinct prior successes")

    return ids


def capped_topology(pid, group, sequence):
    """Reconstruct and verify terminal-cap bonds from named PDB atoms."""
    pdb_path = PREP / pid / f"{pid}_pH7.4.pdb"
    prep_xyz = PREP / pid / f"{pid}_pH7.4.xyz"
    original_xyz = ORIG / pid / "input.xyz"

    pdb = PDBFile(str(pdb_path))
    old = pdb.topology
    atoms = list(old.atoms())
    residues = list(old.residues())

    if (
        len(list(old.chains())) != 1
        or "".join(AA3[r.name] for r in residues) != sequence
    ):
        raise ValueError("Chain/sequence mismatch")

    lines = [
        line for line in pdb_path.read_text().splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]

    if len(lines) != len(atoms):
        raise ValueError("PDB atom count mismatch")

    names = [line[12:16].strip() for line in lines]
    elements = [
        line[76:78].strip().capitalize() for line in lines
    ]

    if any(
        not e or e != atom.element.symbol
        for e, atom in zip(elements, atoms)
    ):
        raise ValueError("PDB element mismatch")

    el0, x0 = read_xyz(original_xyz)
    elp, xp = read_xyz(prep_xyz)

    pdb_xyz = np.asarray(
        pdb.positions.value_in_unit(unit.angstrom),
        dtype=float
    )

    if (
        elements != el0
        or elements != elp
        or np.linalg.norm(x0 - xp, axis=1).max() > 0.025
        or np.linalg.norm(pdb_xyz - xp, axis=1).max() > 0.025
    ):
        raise ValueError("PDB/XYZ mapping or geometry mismatch")

    first = list(residues[0].atoms())
    last = list(residues[-1].atoms())

    def find(atoms_subset, name, required=True):
        hits = [
            a.index for a in atoms_subset
            if names[a.index] == name
        ]

        if len(hits) > 1 or (required and len(hits) != 1):
            raise ValueError(f"Missing/duplicate atom {name}")

        return hits[0] if hits else None

    n = find(first, "N")
    ac = find(first, "AC")
    ao = find(first, "AO")

    cap_atoms = {ac, ao}
    new_edges = [(n, ac), (ac, ao)]

    if group == "act_amd":
        am = find(first, "AM")
        cap_atoms.add(am)
        new_edges.append((ac, am))

        for name in ("AH1", "AH2", "AH3"):
            h = find(first, name)
            cap_atoms.add(h)
            new_edges.append((am, h))

        expected_amd = True

    elif group == "n_acyl":
        n_acyl = table(
            ROOT / "src/qm/xTB_DFT_production/manifests/"
            "terminal_n_acyl_manifest.csv"
        )
        matches = [
            r for r in n_acyl if r["peptide_id"] == pid
        ]

        if len(matches) != 1:
            raise ValueError("Missing N-acyl metadata")

        metadata = matches[0]

        if metadata["sequence"] != sequence:
            raise ValueError("N-acyl sequence mismatch")

        chain_length = int(metadata["acyl_carbons"]) - 1

        if chain_length < 0:
            raise ValueError("Invalid acyl length")

        if chain_length == 0:
            h = find(first, "AFH")
            cap_atoms.add(h)
            new_edges.append((ac, h))
        else:
            previous = ac

            for i in range(1, chain_length + 1):
                carbon = find(first, f"C{i}")
                cap_atoms.add(carbon)
                new_edges.append((previous, carbon))
                previous = carbon

                for letter in "ABC":
                    h = find(first, f"H{i}{letter}", False)
                    if h is not None:
                        cap_atoms.add(h)
                        new_edges.append((carbon, h))

        expected_amd = (
            metadata["c_terminus"].strip() == "AMD"
        )

    else:
        raise ValueError("Unsupported chemical group")

    hn = find(first, "HN", False)

    if hn is not None:
        if (
            atoms[hn].element.symbol != "H"
            or atoms[hn].name not in ("HN", "H")
        ):
            raise ValueError("Unexpected HN atom identity")

        attached = {
            b.index if a.index == hn else a.index
            for a, b in old.bonds()
            if a.index == hn or b.index == hn
        }

        if attached != {n}:
            raise ValueError(
                f"HN connectivity invalid: {attached}; expected N={n}"
            )

        cap_atoms.add(hn)
        new_edges.append((n, hn))

    special = set()

    if expected_amd:
        c = find(last, "C")
        nt = find(last, "NT")
        h1 = find(last, "HT1")
        h2 = find(last, "HT2")

        if any(names[a.index] == "OXT" for a in last):
            raise ValueError("OXT remains on amidated terminus")

        special = {nt, h1, h2}
        new_edges.extend([
            (c, nt), (nt, h1), (nt, h2)
        ])
    else:
        c = find(last, "C")
        oxt = find(last, "OXT")

        if any(names[a.index] == "NT" for a in last):
            raise ValueError("Unexpected C-terminal amide")

    for atom in atoms:
        if (
            names[atom.index] != atom.name
            and atom.index not in special
            and not (
                names[atom.index] == "HN"
                and atom.name == "H"
                and atom.index == hn
            )
        ):
            raise ValueError(
                f"Unexpected atom renaming "
                f"{names[atom.index]}->{atom.name}"
            )

    new_top = Topology()
    mapped = {}

    for chain in old.chains():
        new_chain = new_top.addChain(chain.id)

        for residue in chain.residues():
            nr = new_top.addResidue(
                residue.name,
                new_chain,
                id=residue.id,
                insertionCode=residue.insertionCode
            )

            for atom in residue.atoms():
                na = new_top.addAtom(
                    names[atom.index],
                    atom.element,
                    nr,
                    id=atom.id
                )

                if na.index != atom.index:
                    raise ValueError("Atom order changed")

                mapped[atom.index] = na

    def edge(i, j):
        return tuple(sorted((i, j)))

    modified = cap_atoms | special

    edges = {
        edge(a.index, b.index)
        for a, b in old.bonds()
        if a.index not in modified
        and b.index not in modified
    }

    edges.update(edge(i, j) for i, j in new_edges)

    for i, j in sorted(edges):
        new_top.addBond(mapped[i], mapped[j])

    if len(edges) != len(list(new_top.bonds())):
        raise ValueError("Unexpected duplicate bonds")

    for r1, r2 in zip(residues[:-1], residues[1:]):
        ci = find(list(r1.atoms()), "C")
        ni = find(list(r2.atoms()), "N")

        if edge(ci, ni) not in edges:
            raise ValueError("Missing backbone peptide bond")

    if any(
        names[i] == "SG" and names[j] == "SG"
        for i, j in edges
    ):
        raise ValueError("Unexpected SG-SG topology")

    if expected_amd:
        if edge(nt, n) in edges:
            raise ValueError("Unexpected terminal N-NT bond")
    elif edge(c, oxt) not in edges:
        raise ValueError("Missing C-OXT bond")

    return new_top, elements, x0


def context(row):
    pid = row["peptide_id"]
    group = row["group"]

    if (
        row["qm_eligible"] != "True"
        or int(row["multiplicity"]) != 1
    ):
        raise ValueError("Unsupported chemistry or spin")

    if group == "amd_only":
        top, elements, original = build_topology(
            pid, row["sequence"]
        )
    elif group in ("act_amd", "n_acyl"):
        top, elements, original = capped_topology(
            pid, group, row["sequence"]
        )
    else:
        raise ValueError("Unsupported chemical group")

    original_xyz = ORIG / pid / "input.xyz"

    if (
        sha(original_xyz)
        != row["original_xtb_input_sha256"]
    ):
        raise ValueError("Original xTB SHA256 mismatch")

    return top, elements, original


def chemistry_qc(row, top, elements, original, xyz_path):
    actual, coords = read_xyz(xyz_path)

    if actual != elements:
        raise ValueError("XYZ composition/order mismatch")

    if row["group"] == "amd_only":
        return check_candidate(
            top, elements, original, coords,
            len(row["sequence"])
        )

    max_change = 0.0
    adjacency = [set() for _ in elements]

    for a, b in top.bonds():
        i, j = a.index, b.index

        adjacency[i].add(j)
        adjacency[j].add(i)

        before = float(np.linalg.norm(
            original[i] - original[j]
        ))
        after = float(np.linalg.norm(
            coords[i] - coords[j]
        ))

        max_change = max(
            max_change, abs(after - before)
        )

        if "H" in (elements[i], elements[j]):
            low, high = 0.68, 1.35
        else:
            low, high = 0.92, 1.95

        if not low <= after <= high:
            raise ValueError(
                f"Broken bond {i+1}-{j+1}: {after:.4f} A"
            )

    if max_change > 0.45:
        raise ValueError(
            f"Bond-length change {max_change:.4f} A"
        )

    if cKDTree(coords).query_pairs(0.55):
        raise ValueError("All-atom overlap below 0.55 A")

    heavy = [
        i for i, element in enumerate(elements)
        if element != "H"
    ]

    pairs = cKDTree(
        coords[heavy]
    ).query_pairs(1.35)

    for a, b in pairs:
        i, j = heavy[a], heavy[b]
        nearby = {i} | adjacency[i]

        for k in adjacency[i]:
            nearby.update(adjacency[k])

        if j not in nearby:
            raise ValueError(
                f"Nonlocal heavy-atom clash {i+1}-{j+1}"
            )

    residues = list(top.residues())
    first = residues[0]
    last = residues[-1]

    def atom(residue, name):
        return next(
            a for a in residue.atoms()
            if a.name == name
        )

    n = atom(first, "N")
    ac = atom(first, "AC")
    ao = atom(first, "AO")

    nac = float(np.linalg.norm(
        coords[n.index] - coords[ac.index]
    ))
    cao = float(np.linalg.norm(
        coords[ac.index] - coords[ao.index]
    ))

    if not (
        1.20 <= nac <= 1.55
        and 1.15 <= cao <= 1.38
    ):
        raise ValueError(
            f"N-acyl geometry: N-AC={nac:.3f}, "
            f"AC-AO={cao:.3f}"
        )

    nt = next(
        (a for a in last.atoms() if a.name == "NT"),
        None
    )

    if nt is not None:
        c = atom(last, "C")
        h1 = atom(last, "HT1")
        h2 = atom(last, "HT2")

        cn = np.linalg.norm(
            coords[c.index] - coords[nt.index]
        )
        nh1 = np.linalg.norm(
            coords[nt.index] - coords[h1.index]
        )
        nh2 = np.linalg.norm(
            coords[nt.index] - coords[h2.index]
        )

        if not (
            1.20 <= cn <= 1.45
            and 0.90 <= nh1 <= 1.15
            and 0.90 <= nh2 <= 1.15
        ):
            raise ValueError("C-terminal amide QC failed")

    return {
        "max_bond_change_angstrom": round(max_change, 6),
        "n_acyl_n_ac_angstrom": round(nac, 6),
        "n_acyl_ac_ao_angstrom": round(cao, 6),
    }


def candidate_sources(pid):
    native = ORIG / pid

    paths = [
        native / "xtblast.xyz",
        native / "xtbopt.xyz",
        native / "input.xyz",
    ]

    # Include QC-validated terminal clash repair candidates.
    repaired = (
        BASE / "msa_free_terminal_clash_repair_v1" / pid
    )

    paths.extend(
        sorted(
            repaired.glob("candidate_*/repaired_input.xyz")
        )
    )

    for folder in sorted(BASE.glob(f"*/{pid}")):
        if DEST in folder.parents:
            continue

        paths.extend(
            sorted(folder.glob("**/xtblast.xyz"))
        )
        paths.extend(
            sorted(folder.glob("**/xtbopt.xyz"))
        )

    return list(dict.fromkeys(
        p for p in paths if p.is_file()
    ))


def select_source(row, top, elements, original):
    errors = []

    for path in candidate_sources(row["peptide_id"]):
        try:
            metrics = chemistry_qc(
                row, top, elements, original, path
            )
            return path, metrics
        except Exception as exc:
            if len(errors) < 4:
                errors.append(
                    f"{path.name}: {str(exc)[:110]}"
                )

    raise ValueError(
        "No QC-valid original/recovery XYZ: "
        + " | ".join(errors)
    )


def prepare():
    if PLAN.exists() or AUDIT.exists():
        raise FileExistsError(
            "Recovery plan v1 already exists"
        )

    rows = table(MANIFEST)

    if (
        len(rows) != 141
        or len({r["peptide_id"] for r in rows}) != 141
    ):
        raise ValueError("Unexpected historical inventory")

    prior = previous_success_ids()

    screens_raw = table(AF3)
    screens = {
        r["dbaasp_id"].lower(): r["gnn_screen_status"]
        for r in screens_raw
    }

    if (
        len(screens) != len(screens_raw)
        or len(screens) != 10354
    ):
        raise ValueError("AF3 screen inventory mismatch")

    available = [
        r for r in rows
        if r["peptide_id"] not in (
            prior | PENDING | REVIEW | ORCA_RUNNING
        )
        and r["group"] != "exotic"
    ]

    expected = Counter({
        "amd_only": 19,
        "act_amd": 6,
        "n_acyl": 8,
    })

    if Counter(
        r["group"] for r in available
    ) != expected:
        raise ValueError("Unexpected remaining chemistry cohort")

    screened = [
        r for r in available
        if screens.get(r["peptide_id"]) == "SCREEN_PASS"
    ]

    expected_screened = Counter({
        "amd_only": 14,
        "act_amd": 6,
        "n_acyl": 4,
    })

    if Counter(
        r["group"] for r in screened
    ) != expected_screened:
        raise ValueError("GNN-screened cohort differs")

    ready = []
    decisions = []

    for row in rows:
        pid = row["peptide_id"]
        group = row["group"]
        reason = ""

        if pid in prior:
            status = "ALREADY_RECOVERED"
        elif pid in PENDING:
            status = "JOB_SUBMITTED"
        elif pid in ORCA_RUNNING:
            status = "ORCA_SUBMITTED"
        elif pid in REVIEW:
            status = "CHEMISTRY_OR_AF3_REVIEW"
        elif group == "exotic":
            status = "EXOTIC_CHEMISTRY_HOLD"
        elif screens.get(pid) != "SCREEN_PASS":
            status = "GNN_SCREEN_REVIEW"
        else:
            try:
                top, elements, original = context(row)

                source, _ = select_source(
                    row, top, elements, original
                )

                if (DEST / pid).exists():
                    raise FileExistsError(
                        "Existing recovery output"
                    )

                status = "READY"

                ready.append({
                    "peptide_id": pid,
                    "group": group,
                    "charge": int(row["charge"]),
                    "atoms": len(elements),
                    "source": str(source),
                    "source_sha256": sha(source),
                    "original_sha256":
                        sha(ORIG / pid / "input.xyz"),
                })

                reason = f"{source}; source chemistry QC PASS"

            except Exception as exc:
                status = "SOURCE_QC_REVIEW"
                reason = (
                    f"{type(exc).__name__}: {exc}"
                )[:700]

        decisions.append({
            "peptide_id": pid,
            "group": group,
            "status": status,
            "reason": reason,
        })

        if status in ("READY", "SOURCE_QC_REVIEW"):
            print(
                f"{status:18s} {pid:22s} {reason[:120]}",
                flush=True
            )

    if not XTB.is_file():
        raise FileNotFoundError(XTB)

    frozen = {
        "version": 1,
        "manifest_sha256": sha(MANIFEST),
        "af3_sha256": sha(AF3),
        "tasks": ready,
    }

    ART.mkdir(parents=True, exist_ok=True)

    with PLAN.open("x") as f:
        json.dump(frozen, f, indent=2)
        f.write("\n")

    with AUDIT.open("x", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "peptide_id", "group", "status", "reason"
            ]
        )
        writer.writeheader()
        writer.writerows(decisions)

    print("\n========== RECOVERY READINESS ==========")
    print(dict(Counter(
        r["status"] for r in decisions
    )))
    print("READY ARRAY TASKS:", len(ready))
    print("PLAN:", PLAN)
    print("INVENTORY:", AUDIT)

    return 0 if ready else 3


def run_step(
    folder, source, charge, method, deadline,
    *, cycles=0, temp=300, restart=None, limit=3600
):
    folder.mkdir(exist_ok=False)
    shutil.copyfile(source, folder / "input.xyz")

    if restart is not None:
        if (
            not restart.is_file()
            or restart.stat().st_size == 0
        ):
            raise FileNotFoundError("Missing xTB restart")

        shutil.copyfile(restart, folder / "xtbrestart")

    (folder / "xcontrol").write_text(
        "$scc\n"
        " maxiterations=2000\n"
        " broydamp=0.2\n"
        "$end\n"
    )

    cmd = [
        str(XTB),
        "input.xyz",
        "--chrg", str(charge),
        "--uhf", "0",
        "--parallel", str(
            int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
        ),
        "--restart" if restart else "--norestart",
    ]

    if method == "gfnff":
        cmd += ["--gfnff", "--alpb", "water"]
    else:
        cmd += [
            "--gfn", str(method),
            "--alpb", "water",
            "--etemp", str(temp),
            "--iterations", "2000",
            "--input", "xcontrol",
        ]

    if cycles:
        cmd += [
            "--opt", "loose",
            "--cycles", str(cycles)
        ]
    else:
        cmd += ["--sp"]

    (folder / "command.json").write_text(
        json.dumps(cmd, indent=2) + "\n"
    )

    remaining = int(deadline - time.monotonic())

    if remaining < 180:
        return {"status": "NO_TIME"}

    rc = None
    timed_out = False

    with (
        (folder / "xtb.out").open("x") as stdout,
        (folder / "xtb.err").open("x") as stderr,
    ):
        try:
            process = subprocess.run(
                cmd,
                cwd=folder,
                stdout=stdout,
                stderr=stderr,
                timeout=min(limit, remaining),
                check=False,
            )
            rc = process.returncode
        except subprocess.TimeoutExpired:
            timed_out = True

    log = (
        (folder / "xtb.out").read_text(errors="replace")
        + "\n"
        + (folder / "xtb.err").read_text(errors="replace")
    )

    normal = bool(NORMAL.search(log))
    converged = bool(CONV.search(log)) if cycles else None

    successful = (
        rc == 0
        and not timed_out
        and normal
        and not BAD.search(log)
        and not (folder / "NOT_CONVERGED").exists()
        and (not cycles or converged)
    )

    record = {
        "status": (
            "PASS" if successful
            else "TIMEOUT" if timed_out
            else "FAILED"
        ),
        "return_code": rc,
        "timed_out": timed_out,
        "geometry_converged": converged,
        "method": method,
        "temperature_K": temp,
        "optimization": "loose" if cycles else "SP",
        "input_sha256": sha(folder / "input.xyz"),
    }

    optimized = folder / "xtbopt.xyz"
    if optimized.is_file():
        record["optimized_sha256"] = sha(optimized)

    restart_file = folder / "xtbrestart"
    if restart_file.is_file():
        record["restart_sha256"] = sha(restart_file)

    return record


def run_task(index):
    plan = json.loads(PLAN.read_text())

    if (
        plan["version"] != 1
        or sha(MANIFEST) != plan["manifest_sha256"]
        or sha(AF3) != plan["af3_sha256"]
    ):
        raise ValueError("Frozen plan SHA256 mismatch")

    job = plan["tasks"][index]
    pid = job["peptide_id"]

    rows = [
        r for r in table(MANIFEST)
        if r["peptide_id"] == pid
    ]

    if (
        len(rows) != 1
        or rows[0]["group"] != job["group"]
        or pid in (
            PENDING | REVIEW | ORCA_RUNNING
            | previous_success_ids()
        )
    ):
        raise ValueError("Unsafe recovery task membership")

    row = rows[0]
    top, elements, original = context(row)

    source = Path(job["source"])

    if (
        sha(source) != job["source_sha256"]
        or len(elements) != job["atoms"]
        or int(row["charge"]) != job["charge"]
        or sha(ORIG / pid / "input.xyz")
            != job["original_sha256"]
    ):
        raise ValueError("Source provenance mismatch")

    chemistry_qc(row, top, elements, original, source)

    folder = DEST / pid
    folder.parent.mkdir(parents=True, exist_ok=True)
    folder.mkdir(exist_ok=False)

    report = {
        "peptide_id": pid,
        "group": job["group"],
        "charge": job["charge"],
        "source": str(source),
        "source_sha256": sha(source),
        "status": "STARTED",
        "stages": {},
        "independent_qc_required": True,
    }

    report_path = folder / "result.json"

    def save():
        tmp = folder / "result.tmp"
        tmp.write_text(
            json.dumps(report, indent=2) + "\n"
        )
        tmp.replace(report_path)

    save()

    deadline = time.monotonic() + 11.25 * 3600
    charge = job["charge"]

    def attempt(name, xyz, method, **kwargs):
        print(f"RUN {pid}: {name}", flush=True)

        stage = folder / name

        result = run_step(
            stage, xyz, charge, method,
            deadline, **kwargs
        )

        result["chemistry_qc"] = "NOT_CHECKED"
        optimized = stage / "xtbopt.xyz"

        if (
            result["status"] == "PASS"
            and kwargs.get("cycles")
            and optimized.is_file()
        ):
            try:
                result["chemistry_metrics"] = chemistry_qc(
                    row, top, elements, original, optimized
                )
                result["chemistry_qc"] = "PASS"
            except Exception as exc:
                result["chemistry_qc"] = "REVIEW"
                result["chemistry_reason"] = str(exc)

        report["stages"][name] = result
        save()

        print(
            f"STAGE {pid}: {name} "
            f"{result['status']} "
            f"QC={result['chemistry_qc']}",
            flush=True
        )

        final_pass = (
            kwargs.get("cycles")
            and result["status"] == "PASS"
            and result["chemistry_qc"] == "PASS"
            and method == 2
            and kwargs.get("temp", 300) == 300
        )

        if final_pass:
            report["status"] = "XTB_CONVERGED_QC_PASS"
            report["selected_arm"] = name
            report["selected_final"] = str(optimized)
            report["selected_final_sha256"] = sha(optimized)
            save()

            print(
                f"FINAL_RESULT={pid} "
                "XTB_CONVERGED_QC_PASS",
                flush=True
            )

        return bool(final_pass)

    # Step 1: Direct GFN2 LooseOpt
    if attempt(
        "direct_gfn2", source, 2,
        cycles=2000, limit=2 * 3600
    ):
        return 0

    # Step 2: GFN1 LooseOpt -> GFN2 LooseOpt
    attempt(
        "gfn1_preopt", source, 1,
        cycles=700, limit=2 * 3600
    )

    pre1 = report["stages"]["gfn1_preopt"]

    if (
        pre1["status"] == "PASS"
        and pre1["chemistry_qc"] == "PASS"
    ):
        if attempt(
            "gfn2_after_gfn1",
            folder / "gfn1_preopt" / "xtbopt.xyz",
            2, cycles=3000, limit=5 * 3600
        ):
            return 0

    # Step 3: GFN-FF LooseOpt -> GFN2 LooseOpt
    attempt(
        "gfnff_preopt", source, "gfnff",
        cycles=700, limit=2 * 3600
    )

    preff = report["stages"]["gfnff_preopt"]

    if (
        preff["status"] == "PASS"
        and preff["chemistry_qc"] == "PASS"
    ):
        if attempt(
            "gfn2_after_gfnff",
            folder / "gfnff_preopt" / "xtbopt.xyz",
            2, cycles=3000, limit=5 * 3600
        ):
            return 0

    # Step 4: Electronic warmstart, then 300 K LooseOpt
    attempt(
        "gfn2_1000K_sp", source, 2,
        temp=1000, limit=40 * 60
    )

    warm = report["stages"]["gfn2_1000K_sp"]
    warm_restart = (
        folder / "gfn2_1000K_sp" / "xtbrestart"
    )

    if warm["status"] == "PASS" and warm_restart.is_file():
        attempt(
            "gfn2_300K_sp", source, 2,
            restart=warm_restart, limit=40 * 60
        )

        cool = report["stages"]["gfn2_300K_sp"]
        cool_restart = (
            folder / "gfn2_300K_sp" / "xtbrestart"
        )

        if (
            cool["status"] == "PASS"
            and cool_restart.is_file()
        ):
            if attempt(
                "gfn2_after_warmstart", source, 2,
                cycles=3000,
                restart=cool_restart,
                limit=5 * 3600
            ):
                return 0

    report["status"] = "NOT_FINAL_QM_RESULT"
    save()

    print(
        f"FINAL_RESULT={pid} NOT_FINAL_QM_RESULT",
        flush=True
    )

    return 3


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(
            "Usage: script.py --prepare | --task-index-N"
        )

    try:
        if sys.argv[1] == "--prepare":
            sys.exit(prepare())

        match = re.fullmatch(
            r"--task-index-(\d+)", sys.argv[1]
        )

        if match:
            sys.exit(run_task(int(match.group(1))))

        raise ValueError("Unknown argument")

    except Exception as exc:
        print(
            f"FATAL {type(exc).__name__}: {exc}",
            file=sys.stderr,
            flush=True
        )
        sys.exit(2)
