#!/usr/bin/env python3
"""Independent chemistry and provenance QC for OXT16574 recovery v1.

Read-only validation, except immutable CSV/SHA256 report with --write.
Original AF3 and recovery inputs remain unchanged. No xTB.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from openmm import CustomExternalForce, NonbondedForce, unit
from openmm.app import ForceField, NoCutoff, PDBFile, PDBxFile

import prepare_full_msa_unmodified_v1 as prep
import qc_full_msa_unmodified_prepared_v1 as xyzqc
import qc_full_msa_severe_relaxed_pilot_v2 as qc

ROOT = Path(__file__).resolve().parents[4]
TASK = 657
PID = "DBAASPS_16574"

SOURCE = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_oxt16574_v1/"
    "dbaasps_16574"
)
RELAXED = ROOT / (
    "data/qm/full_msa/"
    "unmodified_disulfide_recovery_oxt16574_relaxed_v1/"
    "dbaasps_16574"
)
REPORT = ROOT / (
    "artifacts/qm_full_msa/"
    "full_msa_oxt16574_independent_qc_v1.csv"
)
AF3_SHA = (
    "210c6d4edfdec4d52f647ef03beda4ab4bfcdbde"
    "ff1497b0bf2afa350bbb4c98"
)


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def index(residue, name):
    hits = [a.index for a in residue.atoms() if a.name == name]
    need(len(hits) == 1, f"Invalid atom: {name}")
    return hits[0]


def coords(model):
    return np.asarray(
        model.positions.value_in_unit(unit.angstrom),
        dtype=float,
    )


def distance(x, a, b):
    return float(np.linalg.norm(x[a] - x[b]))


def unit_vector(v):
    length = float(np.linalg.norm(v))
    need(length > 1e-8, "Degenerate OXT direction")
    return v / length


def verify_file(path, expected):
    need(path.is_file(), f"Missing file: {path}")
    need(sha(path) == expected, f"SHA256 mismatch: {path}")


def check():
    row = prep.read_manifest()[TASK]
    pid = row["peptide_id"].upper()
    sequence = row["sequence"].upper()

    need(pid == PID, "Manifest identity mismatch")

    cif = Path(row["canonical_ibu_cif"])
    raw_path = prep.RAW / f"{pid}.json"

    sm = json.loads((SOURCE / "metadata.json").read_text())
    rm = json.loads((RELAXED / "metadata.json").read_text())

    need(
        sm["peptide_id"] == rm["peptide_id"] == pid
        and int(sm["task_id"]) == int(rm["task_id"]) == TASK
        and sm["sequence"] == sequence
        and sm["method"] == "targeted_terminal_oxt_rebuild_v1"
        and rm["method"] == "restrained_openmm_oxt16574_v1",
        "Metadata identity or method mismatch",
    )

    need(
        sm["status"] == "PROVISIONAL_AWAITING_OPENMM_QC"
        and sm["xtb_release"] is False
        and rm["xtb_release"] is False
        and rm["independent_chemistry_qc"] == "PENDING",
        "Unexpected QC or release status",
    )

    verify_file(cif, AF3_SHA)
    verify_file(raw_path, sm["raw_json_sha256"])

    need(
        rm["source_af3_sha256"] == sm["source_cif_sha256"] == AF3_SHA
        and rm["source_raw_sha256"] == sha(raw_path),
        "Source provenance mismatch",
    )

    heavy_path = SOURCE / "input_heavy.pdb"
    source_pdb = SOURCE / "input.pdb"
    source_xyz = SOURCE / "input.xyz"
    final_pdb = RELAXED / "relaxed.pdb"
    final_xyz = RELAXED / "relaxed.xyz"

    for path, digest in [
        (heavy_path, sm["input_heavy_pdb_sha256"]),
        (source_pdb, sm["input_pdb_sha256"]),
        (source_xyz, sm["input_xyz_sha256"]),
        (final_pdb, rm["relaxed_pdb_sha256"]),
        (final_xyz, rm["relaxed_xyz_sha256"]),
    ]:
        verify_file(path, digest)

    need(
        rm["source_pdb_sha256"] == sha(source_pdb)
        and rm["source_xyz_sha256"] == sha(source_xyz),
        "OpenMM input provenance mismatch",
    )

    raw = json.loads(raw_path.read_text())
    need(
        raw["sequence"].strip().upper() == sequence,
        "DBAASP sequence mismatch",
    )

    expected = prep.disulfide_pairs(
        raw, sequence, int(row["disulfide_bond_count"])
    )

    need(
        len(expected) == 2
        and set(map(tuple, sm["disulfide_pairs_1based"])) == expected
        and set(map(tuple, rm["disulfide_pairs_1based"])) == expected,
        "Disulfide annotations mismatch",
    )

    # Independently verify the targeted AF3 OXT repair.
    af3 = PDBxFile(str(cif))
    heavy = PDBFile(str(heavy_path))

    af3_res = prep.residues(af3.topology, sequence)
    heavy_res = prep.residues(heavy.topology, sequence)

    af3_atoms = list(af3.topology.atoms())
    heavy_atoms = list(heavy.topology.atoms())

    signature = lambda atoms: [
        (a.residue.index, a.name, a.element.symbol)
        for a in atoms
    ]

    need(
        signature(af3_atoms) == signature(heavy_atoms),
        "AF3 and corrected heavy-atom mapping differ",
    )

    original_x = coords(af3)
    corrected_x = coords(heavy)

    original_last = af3_res[-1]
    last_ca = index(original_last, "CA")
    last_c = index(original_last, "C")
    last_o = index(original_last, "O")
    last_oxt = index(original_last, "OXT")

    need(
        0.70 <= distance(original_x, last_c, last_oxt) <= 0.85,
        "Original AF3 OXT defect not reproduced",
    )

    unchanged = [
        a.index for a in af3_atoms
        if a.index != last_oxt
    ]
    other_move = max(
        float(np.linalg.norm(
            corrected_x[i] - original_x[i]
        ))
        for i in unchanged
    )

    need(
        other_move < 0.005,
        "Non-OXT AF3 heavy atoms were modified",
    )

    u_ca = unit_vector(original_x[last_ca]-original_x[last_c])
    u_o = unit_vector(original_x[last_o]-original_x[last_c])
    direction = unit_vector(-(u_ca+u_o))
    expected_oxt = original_x[last_c] + 1.25*direction

    rebuild_error = float(np.linalg.norm(
        corrected_x[last_oxt] - expected_oxt
    ))

    need(
        rebuild_error < 0.005,
        "OXT reconstruction does not match method",
    )

    # Check the original hydrogenated and relaxed topology.
    source = PDBFile(str(source_pdb))
    final = PDBFile(str(final_pdb))

    top = final.topology
    residues = prep.residues(top, sequence)
    atoms = list(top.atoms())

    need(
        qc.topology_signature(source.topology)
        == qc.topology_signature(top),
        "Topology or atom order changed during relaxation",
    )

    need(
        prep.topology_ss_pairs(top, sequence) == expected,
        "Disulfide graph changed",
    )

    elems0, x0 = xyzqc.read_xyz(source_xyz)
    elems1, x = xyzqc.read_xyz(final_xyz)

    need(
        elems0 == elems1
        == [a.element.symbol.upper() for a in atoms],
        "XYZ atom order mismatch",
    )

    pdb0 = coords(source)
    pdb1 = coords(final)

    need(
        np.max(np.linalg.norm(x0-pdb0, axis=1)) < 0.003
        and np.max(np.linalg.norm(x-pdb1, axis=1)) < 0.003,
        "PDB/XYZ mismatch",
    )

    need(
        len(atoms) == 580
        and len(x) == 580,
        "Atom count mismatch",
    )

    # Independently re-evaluate chemistry and stereochemistry.
    geometry = qc.geometry(
        top, x, sequence, expected
    )
    ca_count, side_count = qc.stereochemistry(
        x0, x, top, sequence, cif
    )

    last = residues[-1]
    c = index(last, "C")
    o = index(last, "O")
    oxt = index(last, "OXT")

    coxt = distance(x, c, oxt)
    ooxt = distance(x, o, oxt)

    need(
        1.15 <= coxt <= 1.60
        and 1.80 <= ooxt <= 2.80,
        "Terminal OXT geometry invalid",
    )

    sulfur = prep.sulfur_atoms(top, sequence)
    sg_indices = {
        sulfur[i].index
        for pair in expected
        for i in pair
    }

    ca_indices = {
        index(r, "CA") for r in residues
    }

    backbone_indices = {
        a.index
        for r in residues
        for a in r.atoms()
        if a.name in ("N", "CA", "C", "O")
    }

    ca_move = max(
        float(np.linalg.norm(x[i]-x0[i]))
        for i in ca_indices
    )

    sg_move = max(
        float(np.linalg.norm(x[i]-x0[i]))
        for i in sg_indices
    )

    core_move = max(
        float(np.linalg.norm(x[index(r, "CA")] -
                             x0[index(r, "CA")]))
        for r in residues[:-3]
    )

    recorded = rm["geometry"]
    flags = recorded["checks"]

    need(
        all(flags.values())
        and rm["relaxation_status"] == "RELAXATION_SCREEN_PASS"
        and ca_move <= 1.5
        and core_move <= 1.5
        and sg_move <= 1.0,
        "Relaxation preparation checks failed",
    )

    need(
        abs(ca_move-recorded["max_all_ca_displacement_A"]) < 0.01
        and abs(core_move-recorded["max_core_ca_displacement_A"]) < 0.01
        and abs(sg_move-recorded["max_sg_displacement_A"]) < 0.01
        and abs(coxt-recorded["terminal_coxt_A"]) < 0.01
        and abs(ooxt-recorded["terminal_ooxt_A"]) < 0.01
        and abs(
            min(geometry["min_heavy_A_capped_at_3"], 2.5)
            - recorded["min_nonbonded_heavy_A_capped_at_2_5"]
        ) < 0.01,
        "Relaxation geometry not reproduced",
    )

    ff = ForceField(
        "amber14-all.xml",
        "implicit/gbn2.xml",
    )
    system = ff.createSystem(
        top, nonbondedMethod=NoCutoff, constraints=None
    )

    nb = [
        f for f in system.getForces()
        if isinstance(f, NonbondedForce)
    ]

    need(len(nb) == 1, "NonbondedForce mismatch")

    charge = sum(
        nb[0].getParticleParameters(i)[0].value_in_unit(
            unit.elementary_charge
        )
        for i in range(len(atoms))
    )

    need(
        abs(charge-12.0) < 0.01
        and abs(charge-int(sm["charge"])) < 0.01
        and abs(charge-float(rm["total_charge"])) < 0.01,
        "Charge mismatch",
    )

    unrestrained_energy, unrestrained_rms = (
        qc.evaluate_forces(
            system, x * unit.angstrom
        )
    )

    # Independently reconstruct the final-stage restraints.
    need(
        rm["restraint_stages_kjmol_nm2"] == [2000.0, 300.0]
        and rm["restraint_anchor_type"]
        == "all_backbone_N_CA_C_O_and_disulfide_SG",
        "Unexpected restraint protocol",
    )

    restraint = CustomExternalForce(
        "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)"
    )
    restraint.addGlobalParameter("k", 300.0)

    for name in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(name)

    for i in sorted(backbone_indices | sg_indices):
        restraint.addParticle(
            i, [float(v) for v in pdb0[i]/10.0]
        )

    system.addForce(restraint)

    energy, rms = qc.evaluate_forces(
        system, x * unit.angstrom
    )

    recorded_energy = float(
        rm["restraint_energies"][-1]["energy_after_kjmol"]
    )
    recorded_rms = float(
        rm["rms_force_kjmol_nm"]
    )

    energy_error = abs(energy-recorded_energy)
    rms_error = abs(rms-recorded_rms)

    need(
        rms <= 15.5
        and energy_error <= 0.1
        and rms_error <= 0.1,
        "OpenMM energy/force reproduction failed: "
        f"E_ERROR={energy_error:.6f} "
        f"RMS_ERROR={rms_error:.6f}",
    )

    return {
        "task_id": TASK,
        "peptide_id": pid,
        "independent_chemistry_qc": "PASS",
        "preparation_qc_status": "PASS",
        "atom_count": len(atoms),
        "charge": round(charge, 4),
        "ss_count": len(expected),
        "ss_distances_A": json.dumps([
            round(v, 5)
            for v in geometry["ss_distances_A"]
        ]),
        "ca_stereocenters_checked": ca_count,
        "sidechain_stereocenters_checked": side_count,
        "original_c_oxt_A": round(
            distance(original_x, last_c, last_oxt), 4
        ),
        "final_c_oxt_A": round(coxt, 4),
        "final_o_oxt_A": round(ooxt, 4),
        "oxt_rebuild_error_A": round(rebuild_error, 6),
        "max_other_af3_heavy_move_A": round(
            other_move, 6
        ),
        "min_heavy_A_capped_at_3": round(
            geometry["min_heavy_A_capped_at_3"], 4
        ),
        "max_ca_displacement_A": round(ca_move, 4),
        "max_sg_displacement_A": round(sg_move, 4),
        "unrestrained_energy_kjmol": round(
            unrestrained_energy, 5
        ),
        "unrestrained_rms_force_kjmol_nm": round(
            unrestrained_rms, 5
        ),
        "restrained_energy_kjmol": round(energy, 5),
        "restrained_rms_force_kjmol_nm": round(rms, 5),
        "energy_reproduction_error_kjmol": round(
            energy_error, 6
        ),
        "rms_reproduction_error_kjmol_nm": round(
            rms_error, 6
        ),
        "af3_sha256": sha(cif),
        "relaxed_pdb_sha256": sha(final_pdb),
        "relaxed_xyz_sha256": sha(final_xyz),
        "qc_detail": "",
        "xtb_release": "NO",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    try:
        result = check()
    except Exception as exc:
        result = {
            "task_id": TASK,
            "peptide_id": PID,
            "independent_chemistry_qc": "REVIEW",
            "preparation_qc_status": "REVIEW",
            "qc_detail": f"{type(exc).__name__}: {exc}",
            "xtb_release": "NO",
        }

    print("=== OXT16574 INDEPENDENT QC ===")
    print("PEPTIDE:", PID)
    print(
        "CHEMISTRY:", result["independent_chemistry_qc"]
    )
    print(
        "PREPARATION:", result["preparation_qc_status"]
    )
    print("DETAIL:", result["qc_detail"])

    if result["independent_chemistry_qc"] == "PASS":
        for key in (
            "final_c_oxt_A",
            "final_o_oxt_A",
            "min_heavy_A_capped_at_3",
            "max_ca_displacement_A",
            "max_sg_displacement_A",
            "energy_reproduction_error_kjmol",
            "rms_reproduction_error_kjmol_nm",
        ):
            print(key.upper() + ":", result[key])

    if args.write:
        REPORT.parent.mkdir(parents=True, exist_ok=True)
        checksum = REPORT.with_suffix(".sha256")

        need(
            not REPORT.exists() and not checksum.exists(),
            "QC report already exists; refusing overwrite",
        )

        with REPORT.open(
            "x", newline="", encoding="utf-8"
        ) as f:
            writer = csv.DictWriter(
                f,
                fieldnames=list(result),
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerow(result)

        with checksum.open("x", encoding="utf-8") as f:
            f.write(f"{sha(REPORT)}  {REPORT.name}\n")

        print("REPORT:", REPORT)
        print("SHA256:", sha(REPORT))
    else:
        print("PREVIEW_ONLY")

    print("ORIGINAL_STRUCTURES_UNCHANGED")
    print("NO_XTB_EXECUTED")
    print("XTB_RELEASE_NO")

    if result["independent_chemistry_qc"] != "PASS":
        raise SystemExit("INDEPENDENT_CHEMISTRY_QC_REVIEW")

    print("OXT16574_INDEPENDENT_QC_PASS")


if __name__ == "__main__":
    main()
