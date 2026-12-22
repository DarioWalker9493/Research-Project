#!/usr/bin/env python3
"""Prepare six exotic terminal geometries without running xTB."""

import argparse
import csv
import hashlib
import json
import math
import os
import tempfile
from pathlib import Path

import numpy as np
from openmm import Vec3, unit
from openmm.app import PDBFile, Topology, element
from pdbfixer import PDBFixer

from prepare_one_terminal_n_acyl import modify_structure

ROOT = Path(__file__).resolve().parents[4]
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

COHORT = ART / "exotic43_chemistry_cohort_v1.csv"
PREFLIGHT = ART / "exotic6_terminal_preflight_v1.json"

DEST = (
    ROOT / "data/qm/msa_free/xtb_recovery/"
    "exotic6_terminal_prep_v1"
)

CASES = {
    "dbaasps_12462": ("NONE", "OBzl", 3),
    "dbaasps_12464": ("NONE", "OMe", 3),
    "dbaasps_12465": ("NONE", "OMe", 2),
    "dbaasps_13733": ("NONE", "OMe", 7),
    "dbaasps_18183": ("NONE", "NME", 6),
    "dbaasps_3344": ("ACT", "NME", 3),
}

AA3 = dict(zip(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS "
    "MET PHE PRO SER THR TRP TYR VAL".split(),
    "ARNDCQEGHILKMFPSTWYV"
))


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def norm(v):
    n = np.linalg.norm(v)
    if n < 1e-8:
        raise ValueError("Degenerate geometry vector")
    return np.asarray(v, dtype=float) / n


def perp(a, ref):
    v = np.asarray(ref) - np.dot(ref, a) * a
    if np.linalg.norm(v) < 1e-6:
        v = np.cross(a, (1., 0., 0.))
        if np.linalg.norm(v) < 1e-6:
            v = np.cross(a, (0., 1., 0.))
    return norm(v)


def methyl_h(c, attached, phase=0.):
    outward = norm(c - attached)
    p = perp(outward, np.array([0., 0., 1.]))
    q = norm(np.cross(outward, p))

    return [
        c + 1.09 * (
            outward / 3
            + math.sqrt(8 / 9) * (
                math.cos(phase + k * 2 * math.pi / 3) * p
                + math.sin(phase + k * 2 * math.pi / 3) * q
            )
        )
        for k in range(3)
    ]


def methylene_h(c, heavy1, heavy2):
    u = norm(heavy1 - c)
    v = norm(heavy2 - c)
    axis = norm(u + v)
    normal = norm(np.cross(u, v))
    a = (1 / 3) / np.dot(axis, u)

    if not 0 < a < 1:
        raise ValueError("Bad CH2 angle")

    b = math.sqrt(1 - a * a)

    return [
        c + 1.09 * (-a * axis + sign * b * normal)
        for sign in (-1, 1)
    ]


def prepare_standard(path, sequence):
    fixer = PDBFixer(filename=str(path))

    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()

    if fixer.nonstandardResidues:
        raise ValueError("Unexpected noncanonical residue")

    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    top, pos = fixer.topology, fixer.positions
    residues = list(top.residues())

    if len(list(top.chains())) != 1:
        raise ValueError("Expected one chain")

    if len(residues) != len(sequence):
        raise ValueError("Unexpected residue count")

    actual = "".join(
        AA3.get(r.name, "?") for r in residues
    )

    if actual != sequence:
        raise ValueError(
            f"Sequence mismatch: {actual} != {sequence}"
        )

    return top, pos


def decorate_c(top, positions, kind):
    """Replace terminal OXT by the specified chemical cap."""

    coords = np.asarray(
        positions.value_in_unit(unit.angstrom),
        dtype=float
    )

    old_atoms = list(top.atoms())
    old_pos = dict(zip(old_atoms, coords))

    last = list(top.residues())[-1]
    named = {a.name: a for a in last.atoms()}

    if not {"C", "O", "OXT"} <= set(named):
        raise ValueError("Terminal C/O/OXT missing")

    c, o, oxt = (
        named[x] for x in ("C", "O", "OXT")
    )

    remove = {oxt}

    for a, b in top.bonds():
        if a == oxt and b.element.symbol == "H":
            remove.add(b)
        if b == oxt and a.element.symbol == "H":
            remove.add(a)

    C, O, OXT = (
        old_pos[x] for x in (c, o, oxt)
    )

    u = norm(OXT - C)
    p = perp(u, O - C)

    newtop = Topology()
    mapping = {}
    added = {}
    newpos = []

    def put(res, name, elem, xyz):
        a = newtop.addAtom(name, elem, res)
        newpos.append(
            Vec3(*(np.asarray(xyz) / 10))
        )
        added[name] = a
        return a

    for chain in top.chains():
        nc = newtop.addChain(chain.id)

        for residue in chain.residues():
            nr = newtop.addResidue(
                residue.name,
                nc,
                id=residue.id,
                insertionCode=residue.insertionCode
            )

            for atom in residue.atoms():

                if atom in remove:
                    if atom == oxt:

                        if kind in {"OMe", "OBzl"}:
                            tail = C + 1.33 * u

                            put(
                                nr, "OX",
                                element.oxygen, tail
                            )

                            outgoing = norm(
                                math.cos(math.radians(116)) * (-u)
                                - math.sin(math.radians(116)) * p
                            )

                            first = tail + 1.43 * outgoing

                            name = (
                                "CM" if kind == "OMe"
                                else "BC"
                            )

                            put(
                                nr, name,
                                element.carbon, first
                            )

                            if kind == "OMe":
                                for k, h in enumerate(
                                    methyl_h(first, tail), 1
                                ):
                                    put(
                                        nr, f"MH{k}",
                                        element.hydrogen, h
                                    )

                            else:
                                to_o = norm(tail - first)
                                around = perp(to_o, O - first)

                                forward = norm(
                                    math.cos(math.radians(112)) * to_o
                                    + math.sin(math.radians(112)) * around
                                )

                                phenyl1 = first + 1.51 * forward
                                center = phenyl1 + 1.40 * forward
                                ring_p = perp(forward, p)

                                ring = []

                                for k in range(6):
                                    theta = (
                                        math.pi + k * math.pi / 3
                                    )

                                    ri = center + 1.40 * (
                                        math.cos(theta) * forward
                                        + math.sin(theta) * ring_p
                                    )

                                    ring.append(ri)
                                    put(
                                        nr, f"R{k+1}",
                                        element.carbon, ri
                                    )

                                for k in range(1, 6):
                                    h = (
                                        ring[k]
                                        + 1.08 * norm(
                                            ring[k] - center
                                        )
                                    )
                                    put(
                                        nr, f"RH{k+1}",
                                        element.hydrogen, h
                                    )

                                for k, h in enumerate(
                                    methylene_h(
                                        first, tail, phenyl1
                                    ), 1
                                ):
                                    put(
                                        nr, f"BH{k}",
                                        element.hydrogen, h
                                    )

                        elif kind == "NME":
                            nxyz = C + 1.33 * u

                            put(
                                nr, "NT",
                                element.nitrogen, nxyz
                            )

                            toward_c = -u

                            methyl_dir = norm(
                                -0.5 * toward_c
                                - math.sqrt(3) / 2 * p
                            )
                            h_dir = norm(
                                -0.5 * toward_c
                                + math.sqrt(3) / 2 * p
                            )

                            me = nxyz + 1.46 * methyl_dir

                            put(
                                nr, "MHN",
                                element.hydrogen,
                                nxyz + 1.01 * h_dir
                            )
                            put(
                                nr, "CM",
                                element.carbon, me
                            )

                            for k, h in enumerate(
                                methyl_h(me, nxyz), 1
                            ):
                                put(
                                    nr, f"MH{k}",
                                    element.hydrogen, h
                                )

                        else:
                            raise ValueError(kind)

                    continue

                newatom = newtop.addAtom(
                    atom.name, atom.element, nr
                )
                mapping[atom] = newatom
                newpos.append(
                    Vec3(*(old_pos[atom] / 10))
                )

    for a, b in top.bonds():
        if a not in remove and b not in remove:
            newtop.addBond(
                mapping[a], mapping[b]
            )

    def bond(a, b):
        newtop.addBond(a, b)

    terminal_name = (
        "OX" if kind in {"OMe", "OBzl"}
        else "NT"
    )

    bond(mapping[c], added[terminal_name])

    if kind in {"OMe", "OBzl"}:
        name = "CM" if kind == "OMe" else "BC"
        bond(added["OX"], added[name])

        if kind == "OMe":
            for k in range(1, 4):
                bond(
                    added["CM"], added[f"MH{k}"]
                )

        else:
            bond(added["BC"], added["R1"])

            for k in range(1, 7):
                bond(
                    added[f"R{k}"],
                    added[f"R{(k % 6) + 1}"]
                )

            for k in range(2, 7):
                bond(
                    added[f"R{k}"],
                    added[f"RH{k}"]
                )

            for k in range(1, 3):
                bond(
                    added["BC"],
                    added[f"BH{k}"]
                )

    else:
        bond(added["NT"], added["MHN"])
        bond(added["NT"], added["CM"])

        for k in range(1, 4):
            bond(
                added["CM"], added[f"MH{k}"]
            )

    return (
        newtop,
        unit.Quantity(newpos, unit.nanometer),
        added
    )


def qc(top, positions, added, kind, expected_charge):
    atoms = list(top.atoms())

    xyz = np.asarray(
        positions.value_in_unit(unit.angstrom)
    )

    if (
        xyz.shape != (len(atoms), 3)
        or not np.isfinite(xyz).all()
    ):
        raise ValueError("Invalid XYZ")

    edges = set()
    adj = [set() for _ in atoms]

    for a, b in top.bonds():
        i, j = a.index, b.index

        edges.add(tuple(sorted((i, j))))
        adj[i].add(j)
        adj[j].add(i)

        d = float(np.linalg.norm(
            xyz[i] - xyz[j]
        ))

        if "H" in (
            a.element.symbol,
            b.element.symbol
        ):
            low, high = 0.75, 1.38
        else:
            low, high = 1.10, 1.85

        if not low <= d <= high:
            raise ValueError(
                f"Bond out of initial range "
                f"{a.name}-{b.name}: {d:.3f} A"
            )

    added_ids = {
        a.index for a in added.values()
    }

    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):

            if (
                i not in added_ids
                and j not in added_ids
            ):
                continue

            if j in adj[i] or adj[i] & adj[j]:
                continue

            d = float(np.linalg.norm(
                xyz[i] - xyz[j]
            ))

            if d < 0.55:
                raise ValueError(
                    f"Added-atom overlap: "
                    f"{i+1}-{j+1} = {d:.3f} A"
                )

            if (
                atoms[i].element.symbol != "H"
                and atoms[j].element.symbol != "H"
                and d < 1.35
            ):
                raise ValueError(
                    f"Added heavy-atom clash: "
                    f"{i+1}-{j+1} = {d:.3f} A"
                )

    def degree(name):
        return len(adj[added[name].index])

    if kind == "NME":
        assert degree("NT") == 3
        assert degree("CM") == 4

    elif kind == "OMe":
        assert degree("OX") == 2
        assert degree("CM") == 4

    else:
        assert degree("OX") == 2
        assert degree("BC") == 4

        for k in range(1, 7):
            assert degree(f"R{k}") == 3

    return {
        "atoms": len(atoms),
        "bonds": len(edges),
        "charge_provisional": expected_charge,
        "terminal_kind": kind,
        "new_atoms": len(added_ids),
    }


def topology_record(top):
    return {
        "atoms": [
            {
                "index": a.index,
                "name": a.name,
                "element": a.element.symbol,
                "residue": a.residue.name,
                "residue_index": a.residue.index,
            }
            for a in top.atoms()
        ],
        "bonds_0_based": sorted(
            sorted((a.index, b.index))
            for a, b in top.bonds()
        ),
        "bond_orders_not_encoded": True,
    }


def write_xyz(path, top, pos, comment):
    coords = pos.value_in_unit(unit.angstrom)

    with path.open("x") as out:
        out.write(
            f"{len(list(top.atoms()))}\n"
            f"{comment}\n"
        )

        for a, v in zip(top.atoms(), coords):
            out.write(
                f"{a.element.symbol} "
                f"{v[0]:.8f} "
                f"{v[1]:.8f} "
                f"{v[2]:.8f}\n"
            )


def one(pid):
    if pid not in CASES:
        raise ValueError(f"Unsupported peptide: {pid}")

    report = json.loads(PREFLIGHT.read_text())

    preflight_script = (
        ROOT / "src/qm/xTB_DFT_production/scripts/"
        "preflight_exotic6_terminal_v1.py"
    )

    if (
        report.get("version") != 1
        or report.get("cohort_sha256") != sha(COHORT)
        or report.get("runner_sha256")
        != sha(preflight_script)
    ):
        raise ValueError("Preflight provenance mismatch")

    item = next(
        (
            r for r in report["peptides"]
            if r["peptide_id"] == pid
        ),
        None
    )

    if (
        not item
        or item.get("status")
        != "BACKBONE_PREFLIGHT_PASS"
    ):
        raise ValueError("Missing AF3 preflight PASS")

    with COHORT.open(newline="", encoding="utf-8") as f:
        rows = {
            r["peptide_id"]: r
            for r in csv.DictReader(f)
        }

    if len(rows) != 43:
        raise ValueError("Unexpected exotic cohort")

    row = rows[pid]
    nterm, cterm, charge = CASES[pid]

    inferred = sum(
        row["sequence"].count(aa) * val
        for aa, val in {
            "K": 1,
            "R": 1,
            "D": -1,
            "E": -1,
        }.items()
    )
    inferred += int(nterm == "NONE")

    if (
        row["n_terminus"] != nterm
        or row["c_terminus"] != cterm
        or item["n_terminus"] != nterm
        or item["c_terminus"] != cterm
        or item["sequence"] != row["sequence"]
        or int(item["provisional_charge"]) != charge
        or inferred != charge
    ):
        raise ValueError("Chemical identity mismatch")

    if (
        row["chemistry_exact"].lower() != "false"
        or row["qm_eligible"].lower() != "false"
    ):
        raise ValueError("Original review status changed")

    path = Path(row["af3_model_cif"])

    if (
        not path.is_file()
        or sha(path) != item["af3_sha256"]
    ):
        raise ValueError("AF3 SHA mismatch")

    target = DEST / pid

    if target.exists():
        raise FileExistsError(
            f"Refusing overwrite: {target}"
        )

    top, pos = prepare_standard(
        path, row["sequence"]
    )

    if nterm == "ACT":
        top, pos = modify_structure(
            top,
            pos,
            acyl_carbons=2,
            c_terminal_amd=False
        )

    top, pos, added = decorate_c(
        top, pos, cterm
    )

    metrics = qc(
        top, pos, added, cterm, charge
    )

    DEST.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        dir=DEST,
        prefix=f".{pid}_staging_"
    ) as tmp:
        staging = Path(tmp) / pid
        staging.mkdir()

        xyz = staging / "input.xyz"
        pdb = staging / "input.pdb"
        bonds = staging / "topology.json"

        write_xyz(
            xyz,
            top,
            pos,
            f"{pid} N={nterm} C={cterm} "
            f"q={charge:+d} | unoptimized"
        )

        with pdb.open("x") as stream:
            PDBFile.writeFile(
                top, pos, stream, keepIds=True
            )

        with bonds.open("x") as stream:
            json.dump(
                topology_record(top),
                stream,
                indent=2
            )
            stream.write("\n")

        helper = (
            ROOT / "src/qm/xTB_DFT_production/scripts/"
            "prepare_one_terminal_n_acyl.py"
        )

        manifest = {
            "peptide_id": pid,
            "status": "PREP_QC_PASS_NOT_QM",
            "source_af3_sha256": sha(path),
            "preflight_sha256": sha(PREFLIGHT),
            "cohort_sha256": sha(COHORT),
            "runner_sha256": sha(Path(__file__)),
            "acetyl_helper_sha256": sha(helper),
            "n_terminus": nterm,
            "c_terminus": cterm,
            "charge_provisional": charge,
            "multiplicity_provisional": 1,
            "qc": metrics,
            "xyz_sha256": sha(xyz),
            "pdb_sha256": sha(pdb),
            "topology_sha256": sha(bonds),
            "note": (
                "Trial starting geometry only. "
                "No xTB or final chemistry release."
            ),
        }

        with (
            staging / "prep_report.json"
        ).open("x") as out:
            json.dump(
                manifest, out, indent=2
            )
            out.write("\n")

        if target.exists():
            raise FileExistsError(
                f"Target appeared concurrently: {target}"
            )

        os.rename(staging, target)

    print(
        f"PREP_QC_PASS {pid} "
        f"N={nterm} C={cterm} "
        f"q={charge:+d} "
        f"atoms={metrics['atoms']}"
    )


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--peptide-id",
        required=True,
        choices=sorted(CASES)
    )

    args = parser.parse_args()
    one(args.peptide_id)


if __name__ == "__main__":
    main()
