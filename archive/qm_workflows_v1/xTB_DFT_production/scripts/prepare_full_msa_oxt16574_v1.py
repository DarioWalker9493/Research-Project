#!/usr/bin/env python3
"""Targeted OXT correction for DBAASPS_16574.

Preserve all original AF3 heavy-atom coordinates except OXT.
Complete hydrogenation and preliminary geometry checks.
Originals remain immutable. No OpenMM minimization or xTB.
"""

import argparse
import hashlib
import json
import os
import tempfile
from pathlib import Path

import numpy as np
from openmm import Vec3, unit, NonbondedForce
from openmm.app import PDBFile, PDBxFile, ForceField, NoCutoff
from pdbfixer import PDBFixer

import prepare_full_msa_unmodified_v1 as prep
import qc_full_msa_severe_relaxed_pilot_v2 as chemistry


ROOT = Path(__file__).resolve().parents[4]
TASK = 657
PID = "DBAASPS_16574"

DEST = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_oxt16574_v1"
)
TARGET = DEST / PID.lower()


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def idx(residue, name):
    matches = [
        a.index for a in residue.atoms()
        if a.name == name
    ]
    need(len(matches) == 1, f"Invalid atom {name}")
    return matches[0]


def unit_vector(v):
    length = float(np.linalg.norm(v))
    need(length > 1e-8, "Degenerate terminal geometry")
    return v / length


def distance(x, i, j):
    return float(np.linalg.norm(x[i] - x[j]))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    row = prep.read_manifest()[TASK]
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    need(pid == PID, "Unexpected manifest identity")

    cif = Path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"

    raw = json.loads(raw_path.read_text())

    need(
        str(raw.get("sequence", "")).strip().upper()
        == sequence,
        "DBAASP sequence mismatch",
    )

    expected = prep.disulfide_pairs(
        raw, sequence, int(row["disulfide_bond_count"])
    )

    model = PDBxFile(str(cif))
    top = model.topology
    residues = prep.residues(top, sequence)
    atoms = list(top.atoms())

    need(
        all(a.element.symbol != "H" for a in atoms),
        "AF3 source contains unexpected hydrogens",
    )

    original = np.asarray(
        model.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )

    need(np.isfinite(original).all(), "Nonfinite AF3 coordinates")

    x = original.copy()

    last = residues[-1]
    ca = idx(last, "CA")
    c = idx(last, "C")
    o = idx(last, "O")
    oxt = idx(last, "OXT")
    n_first = idx(residues[0], "N")

    original_coxt = distance(x, c, oxt)
    need(
        0.70 <= original_coxt <= 0.85,
        "Original OXT defect differs from audited case",
    )

    need(
        1.30 <= distance(x, ca, c) <= 1.70
        and 1.10 <= distance(x, c, o) <= 1.55,
        "Neighbouring terminal backbone geometry invalid",
    )

    u_ca = unit_vector(x[ca] - x[c])
    u_o = unit_vector(x[o] - x[c])

    direction = unit_vector(-(u_ca + u_o))

    x[oxt] = x[c] + 1.25 * direction

    coxt = distance(x, c, oxt)
    ooxt = distance(x, o, oxt)
    noxt = distance(x, n_first, oxt)

    other_heavy = [
        a.index for a in atoms
        if a.index not in (ca, c, o, oxt)
    ]

    closest = min(
        float(np.linalg.norm(x[i] - x[oxt]))
        for i in other_heavy
    )

    need(
        1.15 <= coxt <= 1.60
        and 1.80 <= ooxt <= 2.80
        and noxt >= 2.30
        and closest >= 2.0,
        "Reconstructed OXT geometry failed",
    )

    # Preserve the annotated covalent disulfide graph.
    observed = prep.topology_ss_pairs(top, sequence)
    need(
        observed <= expected,
        "Unexpected AF3 disulfide topology",
    )

    sulfur = prep.sulfur_atoms(top, sequence)

    for i, j in sorted(expected):
        need(
            1.70 <= distance(
                x, sulfur[i].index, sulfur[j].index
            ) <= 2.50,
            "Original disulfide geometry invalid",
        )

    for i, j in sorted(expected - observed):
        top.addBond(sulfur[i], sulfur[j])

    need(
        prep.topology_ss_pairs(top, sequence) == expected,
        "Disulfide topology incomplete",
    )

    print("=== OXT16574 PREPARATION ===")
    print("TASK:", TASK)
    print("PEPTIDE:", pid)
    print("SOURCE_SHA256:", sha(cif))
    print("ORIGINAL_C_OXT:", round(original_coxt, 4))
    print("CORRECTED_C_OXT:", round(coxt, 4))
    print("CORRECTED_O_OXT:", round(ooxt, 4))
    print("MIN_OTHER_HEAVY:", round(closest, 4))
    print("DISULFIDES:", len(expected))

    if not args.write:
        print("OXT_PREFLIGHT_PASS")
        print("NO_FILES_WRITTEN")
        print("NO_XTB_EXECUTED")
        return

    need(not TARGET.exists(), "Output already exists")

    DEST.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        dir=DEST, prefix=".oxt16574_"
    ) as temp:
        staging = Path(temp)

        heavy_pdb = staging / "input_heavy.pdb"

        positions = [
            Vec3(*map(float, point))
            for point in x
        ] * unit.angstrom

        with heavy_pdb.open("x") as f:
            PDBFile.writeFile(
                top, positions, f, keepIds=True
            )

        fixer = PDBFixer(filename=str(heavy_pdb))

        prep.residues(fixer.topology, sequence)

        fixer.findMissingResidues()
        fixer.missingResidues = {}

        fixer.findNonstandardResidues()
        need(
            not fixer.nonstandardResidues,
            "Unexpected nonstandard residues",
        )

        fixer.removeHeterogens(False)

        fixer.findMissingAtoms()
        need(
            not fixer.missingAtoms
            and not fixer.missingTerminals,
            "Additional missing heavy atoms require review",
        )

        fixer.addMissingAtoms()
        prep.ensure_disulfides(
            fixer, sequence, expected
        )
        fixer.addMissingHydrogens(prep.PH)

        final_top = fixer.topology
        final_atoms = list(final_top.atoms())
        final_xyz = np.asarray(
            prep.positions_angstrom(fixer), dtype=float
        )

        prep.validate_hydrogens(
            final_top, sequence, expected
        )

        original_signature = [
            (a.residue.index, a.name, a.element.symbol)
            for a in atoms
        ]

        final_heavy = [
            a for a in final_atoms
            if a.element.symbol != "H"
        ]

        final_signature = [
            (a.residue.index, a.name, a.element.symbol)
            for a in final_heavy
        ]

        need(
            original_signature == final_signature,
            "Heavy atom order or identity changed",
        )

        heavy_xyz = final_xyz[
            [a.index for a in final_heavy]
        ]

        need(
            np.max(np.linalg.norm(
                heavy_xyz - x, axis=1
            )) < 0.005,
            "Unexpected heavy atom movement",
        )

        terminal = prep.check_terminal(
            final_top, final_xyz, sequence
        )

        preliminary = chemistry.geometry(
            final_top, final_xyz, sequence, expected
        )

        ff = ForceField(
            "amber14-all.xml", "implicit/gbn2.xml"
        )
        system = ff.createSystem(
            final_top,
            nonbondedMethod=NoCutoff,
            constraints=None,
        )

        nb = [
            f for f in system.getForces()
            if isinstance(f, NonbondedForce)
        ]
        need(len(nb) == 1, "NonbondedForce missing")

        charge = sum(
            nb[0].getParticleParameters(i)[0].value_in_unit(
                unit.elementary_charge
            )
            for i in range(len(final_atoms))
        )

        nominal_charge = prep.nominal_charge(sequence)

        need(
            abs(charge - nominal_charge) < 0.01,
            "Force field charge mismatch",
        )

        pdb_path = staging / "input.pdb"
        xyz_path = staging / "input.xyz"

        with pdb_path.open("x") as f:
            PDBFile.writeFile(
                final_top, fixer.positions, f, keepIds=True
            )

        prep.write_xyz(
            xyz_path,
            final_top,
            final_xyz,
            f"{pid} targeted OXT recovery provisional",
        )

        reread = PDBFile(str(pdb_path))
        rt = np.asarray(
            reread.positions.value_in_unit(unit.angstrom),
            dtype=float,
        )

        need(
            chemistry.topology_signature(reread.topology)
            == chemistry.topology_signature(final_top)
            and rt.shape == final_xyz.shape
            and np.max(np.linalg.norm(
                rt - final_xyz, axis=1
            )) < 0.003,
            "PDB roundtrip mismatch",
        )

        (staging / "charge.txt").write_text(
            f"{nominal_charge}\n"
        )
        (staging / "multiplicity.txt").write_text(
            "1\n"
        )

        meta = {
            "peptide_id": pid,
            "task_id": TASK,
            "sequence": sequence,
            "method": "targeted_terminal_oxt_rebuild_v1",
            "source_cif_sha256": sha(cif),
            "raw_json_sha256": sha(raw_path),
            "original_c_oxt_A": original_coxt,
            "reconstructed_c_oxt_A": coxt,
            "reconstructed_o_oxt_A": ooxt,
            "reconstructed_n_oxt_A": noxt,
            "other_heavy_min_A": closest,
            "disulfide_pairs_1based": sorted(expected),
            "atom_count": len(final_atoms),
            "charge": nominal_charge,
            "multiplicity": 1,
            "pH": prep.PH,
            "terminal_qc": terminal,
            "preliminary_geometry": preliminary,
            "input_heavy_pdb_sha256": sha(heavy_pdb),
            "input_pdb_sha256": sha(pdb_path),
            "input_xyz_sha256": sha(xyz_path),
            "status": "PROVISIONAL_AWAITING_OPENMM_QC",
            "independent_chemistry_qc": "PENDING",
            "xtb_release": False,
        }

        (staging / "metadata.json").write_text(
            json.dumps(meta, indent=2) + "\n"
        )

        os.rename(staging, TARGET)

    print("PREPARATION_PROVISIONAL_PASS")
    print("ATOMS:", len(final_atoms))
    print("CHARGE:", nominal_charge)
    print("OUTPUT:", TARGET)
    print("ORIGINAL_AF3_UNCHANGED")
    print("INDEPENDENT_CHEMISTRY_QC_PENDING")
    print("XTB_RELEASE_NO")


if __name__ == "__main__":
    main()
