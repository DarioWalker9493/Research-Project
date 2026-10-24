#!/usr/bin/env python3
"""Relax five AF3-derived linear conformers before C-terminal amidation.

Read-only with respect to AF3, original QM inputs, and source conformers.
Creates a new `linear_relaxed_v1` directory and refuses to overwrite it.
This is molecular-mechanics minimization, NOT xTB/DFT.
"""

import argparse
import csv
import hashlib
import math
from pathlib import Path

import numpy as np
from openmm import Context, LocalEnergyMinimizer, Platform, VerletIntegrator, unit
from openmm.app import ForceField, NoCutoff, PDBFile

PROJECT = Path("/data/users/dwalker/Research-Project")
MANIFEST = PROJECT / "src/qm/xTB_DFT_production/manifests/terminal_amd_only_manifest.csv"
DATA_ROOT = PROJECT / "data/qm/msa_free/conformer_recovery"

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def get_metadata(pid):
    with MANIFEST.open(newline="") as fh:
        rows = [r for r in csv.DictReader(fh) if r["peptide_id"] == pid]
    if len(rows) != 1:
        raise ValueError(f"Expected one AMD-only manifest row for {pid}; found {len(rows)}")
    return rows[0]


def topology_signature(pdb):
    atoms = [(a.index, a.name, a.element.symbol, a.residue.index)
             for a in pdb.topology.atoms()]
    bonds = {tuple(sorted((a.index, b.index))) for a, b in pdb.topology.bonds()}
    residues = [(r.index, r.name) for r in pdb.topology.residues()]
    return atoms, bonds, residues


def make_geometry_checker(top):
    atoms = list(top.atoms())
    residues = list(top.residues())
    nres = len(residues)

    def index(res, name):
        hits = [a.index for a in residues[res].atoms() if a.name == name]
        if len(hits) != 1:
            raise ValueError(f"Expected one {name} in residue {res + 1}; got {len(hits)}")
        return hits[0]

    first_n = index(0, "N")
    last_c = index(nres - 1, "C")
    last_oxt = index(nres - 1, "OXT")

    adj = {a.index: set() for a in atoms}
    for a, b in top.bonds():
        adj[a.index].add(b.index)
        adj[b.index].add(a.index)

    if first_n in adj[last_c]:
        raise RuntimeError("Head-to-tail covalent bond detected; do not linearize")

    heavy = [a.index for a in atoms if a.element.symbol != "H"]
    pair_i, pair_j = [], []
    for k, i in enumerate(heavy):
        excluded = {i} | adj[i]
        for neigh in adj[i]:
            excluded.update(adj[neigh])
        for j in heavy[k + 1:]:
            if j not in excluded:
                pair_i.append(i)
                pair_j.append(j)

    if not pair_i:
        raise RuntimeError("No nonlocal heavy-atom pairs available for geometry check")

    pi = np.array(pair_i, dtype=int)
    pj = np.array(pair_j, dtype=int)
    # This is a provisional *geometric* placement; amidation is validated later.
    other_heavy = np.array([i for i in heavy if i not in (last_c, last_oxt)], dtype=int)

    def check(x):
        nc = float(np.linalg.norm(x[first_n] - x[last_c]) * 10)
        v = x[last_oxt] - x[last_c]
        length = float(np.linalg.norm(v))
        if not math.isfinite(length) or length < 1e-8:
            raise RuntimeError("Invalid C-terminal OXT direction")
        proposed_amd_n = x[last_c] + 0.133 * v / length
        clearance = float(np.linalg.norm(x[other_heavy] - proposed_amd_n, axis=1).min() * 10)
        min_nonlocal = float(np.linalg.norm(x[pi] - x[pj], axis=1).min() * 10)
        return nc, clearance, min_nonlocal

    return check


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--peptide-id", required=True)
    args = parser.parse_args()
    pid = args.peptide_id
    if not pid.startswith(("dbaaspr_", "dbaasps_", "dbaaspn_")):
        parser.error("Unexpected peptide ID")

    metadata = get_metadata(pid)
    expected_seq = metadata["sequence"]
    base = DATA_ROOT / pid
    source = base / "linear_v1"
    output = base / "linear_relaxed_v1"

    if output.exists():
        raise FileExistsError(f"Refusing to overwrite existing output: {output}")
    source_manifest = source / "manifest.csv"
    if not source_manifest.is_file():
        raise FileNotFoundError(source_manifest)

    with source_manifest.open(newline="") as fh:
        entries = list(csv.DictReader(fh))
    names = [f"candidate_{i:02d}" for i in range(1, 6)]
    if len(entries) != 5 or [r["candidate"] for r in entries] != names:
        raise ValueError(f"Expected five candidate rows 01..05, got {[r.get('candidate') for r in entries]}")
    if any(r.get("peptide_id") != pid for r in entries):
        raise ValueError("Manifest peptide IDs inconsistent")
    if len({r["source_af3_sha256"] for r in entries}) != 1:
        raise ValueError("Inconsistent AF3 source checksums")

    af3 = Path(metadata["af3_model_cif"])
    if not af3.is_absolute():
        af3 = PROJECT / af3
    if not af3.is_file():
        raise FileNotFoundError(f"Original AF3 CIF not found: {af3}")
    if digest(af3) != entries[0]["source_af3_sha256"]:
        raise ValueError("Original AF3 source checksum mismatch")

    inputs = []
    for row in entries:
        name = row["candidate"]
        path = source / name / "linear.pdb"
        if not path.is_file():
            raise FileNotFoundError(path)
        if digest(path) != row["candidate_pdb_sha256"]:
            raise ValueError(f"PDB checksum mismatch: {name}")
        inputs.append((name, path, PDBFile(str(path))))

    reference = inputs[0][2]
    ref_sig = topology_signature(reference)
    for name, _, pdb in inputs[1:]:
        if topology_signature(pdb) != ref_sig:
            raise ValueError(f"Inconsistent chemical topology in {name}")

    top = reference.topology
    atoms = list(top.atoms())
    residues = list(top.residues())
    try:
        actual_seq = "".join(AA3[r.name] for r in residues)
    except KeyError as exc:
        raise ValueError(f"Nonstandard residue not supported: {exc}") from exc
    if actual_seq != expected_seq:
        raise ValueError(f"Sequence mismatch: PDB={actual_seq}, manifest={expected_seq}")
    if len(residues) != int(metadata["length"]):
        raise ValueError("Residue count differs from manifest length")

    check_geometry = make_geometry_checker(top)
    ff = ForceField("amber14-all.xml", "implicit/gbn2.xml")
    system = ff.createSystem(top, nonbondedMethod=NoCutoff, constraints=None)
    platform = Platform.getPlatformByName("CPU")
    integrator = VerletIntegrator(0.001 * unit.picoseconds)
    context = Context(system, integrator, platform, {"Threads": "2"})

    print(f"Peptide: {pid}; sequence: {expected_seq}", flush=True)
    print(f"Atoms: {len(atoms)}; residues: {len(residues)}; platform: CPU", flush=True)
    print("Model: amber14-all.xml + implicit/gbn2.xml; 3000 minimization steps max", flush=True)

    output.mkdir(parents=True, exist_ok=False)
    results = []

    for name, source_pdb, pdb in inputs:
        print(f"\n===== {name} =====", flush=True)
        context.setPositions(pdb.positions)
        initial = context.getState(getEnergy=True)
        e0 = float(initial.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))

        LocalEnergyMinimizer.minimize(context, tolerance=10.0, maxIterations=3000)
        state = context.getState(getPositions=True, getEnergy=True, getForces=True)
        e1 = float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        x = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
        forces = np.asarray(state.getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole / unit.nanometer))
        rms_force = float(np.sqrt(np.mean(np.sum(forces * forces, axis=1))))
        if not np.isfinite(x).all() or not all(math.isfinite(v) for v in (e0, e1, rms_force)):
            raise RuntimeError(f"Non-finite energy, force, or geometry for {name}")

        nc, clearance, min_heavy = check_geometry(x)
        geometry_pass = (nc >= 3.0 and clearance >= 1.6 and min_heavy >= 1.35)
        force_pass = rms_force <= 10.0
        accepted = geometry_pass and force_pass

        folder = output / name
        folder.mkdir(exist_ok=False)
        with (folder / "linear_relaxed.pdb").open("x") as fh:
            PDBFile.writeFile(top, state.getPositions(), fh, keepIds=True)
        with (folder / "linear_relaxed.xyz").open("x") as fh:
            fh.write(f"{len(atoms)}\n{pid} {name} OpenMM-relaxed linear precursor\n")
            for atom, point in zip(atoms, x * 10):
                fh.write(f"{atom.element.symbol} {point[0]:.8f} {point[1]:.8f} {point[2]:.8f}\n")

        results.append({
            "peptide_id": pid,
            "candidate": name,
            "source_pdb_sha256": digest(source_pdb),
            "relaxed_pdb_sha256": digest(folder / "linear_relaxed.pdb"),
            "initial_energy_kjmol": f"{e0:.6f}",
            "final_energy_kjmol": f"{e1:.6f}",
            "rms_force_kjmol_nm": f"{rms_force:.4f}",
            "terminal_nc_angstrom": f"{nc:.4f}",
            "proposed_amide_n_clearance_angstrom": f"{clearance:.4f}",
            "min_nonbonded_heavy_angstrom": f"{min_heavy:.4f}",
            "geometry_pass": str(geometry_pass),
            "force_pass": str(force_pass),
            "accepted": str(accepted),
        })
        print(f"Energy: {e0:.2f} -> {e1:.2f} kJ/mol", flush=True)
        print(f"RMS force: {rms_force:.3f} kJ/mol/nm", flush=True)
        print(f"N-C={nc:.3f} Å; AMD-N proxy={clearance:.3f} Å; min-heavy={min_heavy:.3f} Å", flush=True)
        print(f"ACCEPTED: {accepted}", flush=True)

    with (output / "relaxation_manifest.csv").open("x", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)

    print("\n===== RELAXATION FINISHED =====", flush=True)
    print(f"Accepted: {sum(r['accepted'] == 'True' for r in results)}/5", flush=True)
    print(f"Output: {output}", flush=True)


if __name__ == "__main__":
    main()
