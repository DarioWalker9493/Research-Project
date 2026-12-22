#!/usr/bin/env python3
"""Prepare six I3CA-capped peptides; no xTB calculations."""

import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from pdbfixer import PDBFixer
from openmm import Vec3, unit
from openmm.app import PDBFile, Topology, element
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

ROOT = Path(__file__).resolve().parents[4]
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"
COHORT = ART / "exotic41_metal_free_cohort_v1.csv"
RAW = ROOT / "data/raw/dbaasp/peptides"
OUT = ROOT / "data/qm/msa_free/exotic_i3ca6_prepared_v1"

ACID = "O=C(O)c1c[nH]c2ccccc12"
PROXY = "NC(=O)c1c[nH]c2ccccc12"

EXPECTED = {
    "dbaasps_21308": "HY",
    "dbaasps_21386": "GY",
    "dbaasps_21387": "DY",
    "dbaasps_21390": "EY",
    "dbaasps_21392": "NY",
    "dbaasps_21395": "IY",
}


def checksum(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def norm(v):
    length = np.linalg.norm(v)
    if length < 1e-9:
        raise ValueError("Degenerate vector")
    return v / length


def rotate(v, axis, angle):
    c, s = math.cos(angle), math.sin(angle)
    return (
        v*c + np.cross(axis, v)*s
        + axis*np.dot(axis, v)*(1-c)
    )


def alignment(a, b):
    a, b = norm(a), norm(b)
    cross = np.cross(a, b)
    s = np.linalg.norm(cross)
    c = float(np.dot(a, b))

    if s < 1e-10:
        if c > 0:
            return np.eye(3)
        ref = [1, 0, 0] if abs(a[0]) < 0.9 else [0, 1, 0]
        axis = norm(np.cross(a, ref))
        return -np.eye(3) + 2*np.outer(axis, axis)

    k = np.array([
        [0, -cross[2], cross[1]],
        [cross[2], 0, -cross[0]],
        [-cross[1], cross[0], 0],
    ])

    return np.eye(3) + k + k@k*((1-c)/(s*s))


def make_fragment():
    acid = Chem.MolFromSmiles(ACID)
    assert rdMolDescriptors.CalcMolFormula(acid) == "C9H7NO2"

    frag = Chem.AddHs(Chem.MolFromSmiles(PROXY))

    assert frag.GetAtomWithIdx(0).GetSymbol() == "N"
    assert frag.GetAtomWithIdx(1).GetSymbol() == "C"
    assert sorted(
        len(r) for r in frag.GetRingInfo().AtomRings()
    ) == [5, 6]
    assert sum(
        a.GetIsAromatic() for a in frag.GetAtoms()
    ) == 9

    assert AllChem.EmbedMolecule(
        frag, randomSeed=20261031
    ) == 0

    assert AllChem.MMFFOptimizeMolecule(
        frag, maxIters=1000
    ) == 0

    conf = frag.GetConformer()
    xyz = np.array([
        list(conf.GetAtomPosition(i))
        for i in range(frag.GetNumAtoms())
    ])

    # Remove the temporary amide N and its two H atoms.
    # The real peptide N will replace this proxy atom.
    discard = {0} | {
        a.GetIdx()
        for a in frag.GetAtoms()
        if a.GetAtomicNum() == 1
        and a.GetNeighbors()[0].GetIdx() == 0
    }

    assert len(discard) == 3

    keep = [
        i for i in range(frag.GetNumAtoms())
        if i not in discard
    ]
    assert len(keep) == 17

    return frag, xyz, keep


def expected_atoms(sequence):
    peptide = Chem.MolFromSequence(sequence)
    assert peptide is not None

    acid = Chem.MolFromSmiles(ACID)

    counts = Counter(
        a.GetSymbol()
        for a in Chem.AddHs(peptide).GetAtoms()
    )
    counts.update(
        a.GetSymbol()
        for a in Chem.AddHs(acid).GetAtoms()
    )

    # Condensation minus water; deprotonated C-terminal
    # carboxyl and Asp/Glu side chains.
    counts["O"] -= 1
    counts["H"] -= (
        3 + sequence.count("D") + sequence.count("E")
    )
    return +counts


def prepare(row, frag, xyz, keep):
    pid = row["peptide_id"]
    seq = row["sequence"]

    cif = Path(row["af3_model_cif"])
    raw = RAW / f"{pid.upper()}.json"
    assert cif.is_file() and raw.is_file()

    source = json.loads(raw.read_text())
    assert source["nTerminus"]["name"] == "I3CA"
    assert source.get("cTerminus") is None

    for field in (
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
    ):
        assert not source.get(field), (pid, field)

    target = OUT / pid

    if target.exists():
        if not (target / "_PREP_COMPLETE").is_file():
            raise FileExistsError(
                f"Incomplete existing output: {target}"
            )

        meta = json.loads(
            (target / "metadata.json").read_text()
        )
        assert meta["sequence"] == seq
        assert meta["source_cif_sha256"] == checksum(cif)
        assert meta["source_raw_sha256"] == checksum(raw)
        assert meta["xyz_sha256"] == checksum(
            target / f"{pid}_pH7.4.xyz"
        )

        print("SKIP verified existing", pid)
        return

    fixer = PDBFixer(filename=str(cif))
    fixer.findMissingResidues()
    fixer.missingResidues = {}

    fixer.findNonstandardResidues()
    assert not fixer.nonstandardResidues

    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    top = fixer.topology
    atoms = list(top.atoms())
    residues = list(top.residues())
    bonds = list(top.bonds())

    assert len(residues) == len(seq)

    pos = np.array([
        [v.x, v.y, v.z]
        for v in fixer.positions.value_in_unit(
            unit.angstrom
        )
    ])

    first = residues[0]
    first_atoms = {a.name: a for a in first.atoms()}
    n = first_atoms["N"]
    ca = first_atoms["CA"]

    nh = [
        b if a == n else a
        for a, b in bonds
        if (
            a == n and b.element.symbol == "H"
        ) or (
            b == n and a.element.symbol == "H"
        )
    ]

    assert len(nh) == 3, (
        f"{pid}: expected three N-terminal hydrogens"
    )

    pn = pos[n.index]
    u = norm(pos[ca.index] - pn)
    vref = norm(xyz[1] - xyz[0])

    old_heavy = np.array([
        pos[a.index]
        for a in atoms
        if a.element.symbol != "H" and a != n
    ])

    cap_heavy = [
        i for i in keep
        if frag.GetAtomWithIdx(i).GetAtomicNum() > 1
    ]

    best = None

    # Two possible carbonyl orientations for each
    # N-terminal hydrogen attachment direction.
    for h in nh:
        initial = norm(pos[h.index] - pn)
        radial = norm(
            initial - np.dot(initial, u)*u
        )

        v = (
            math.cos(2*math.pi/3)*u
            + math.sin(2*math.pi/3)*radial
        )

        matrix = alignment(vref, v)
        relative = (xyz - xyz[0]) @ matrix.T

        o_rad = relative[2] - relative[1]
        o_rad = norm(o_rad - np.dot(o_rad, v)*v)
        ca_rad = norm(u - np.dot(u, v)*v)

        for sign in (1, -1):
            wanted = sign*ca_rad
            phi = math.atan2(
                np.dot(v, np.cross(o_rad, wanted)),
                np.dot(o_rad, wanted),
            )

            placed = np.array([
                pn + rotate(point, v, phi)
                for point in relative
            ])

            distances = np.linalg.norm(
                placed[cap_heavy, None, :]
                - old_heavy[None, :, :],
                axis=2,
            )

            clearance = float(distances.min())

            if best is None or clearance > best[0]:
                best = (
                    clearance, h, placed, sign
                )

    clearance, retained_h, placed, sign = best

    if clearance < 1.65:
        raise ValueError(
            f"{pid}: cap-heavy-atom clash "
            f"{clearance:.3f} Angstrom"
        )

    # One N-H bond remains after N-terminal acylation.
    nh_dir = norm(
        -(u + norm(placed[1] - pn))
    )

    old_pos = {
        a: pos[a.index].copy() for a in atoms
    }
    old_pos[retained_h] = pn + nh_dir*1.01

    removed = set(nh) - {retained_h}

    fresh = Topology()
    mapping = {}
    cap_atoms = {}
    names = {}
    positions = []
    serial = Counter()

    prefix = {
        "C": "IC", "N": "IN",
        "O": "IO", "H": "IH",
    }

    elements = {
        "C": element.carbon,
        "N": element.nitrogen,
        "O": element.oxygen,
        "H": element.hydrogen,
    }

    for chain in top.chains():
        new_chain = fresh.addChain(chain.id)

        for residue in chain.residues():
            new_res = fresh.addResidue(
                residue.name,
                new_chain,
                id=residue.id,
                insertionCode=residue.insertionCode,
            )

            for atom in residue.atoms():
                if atom in removed:
                    continue

                new_atom = fresh.addAtom(
                    atom.name, atom.element, new_res
                )
                mapping[atom] = new_atom
                positions.append(old_pos[atom])

            if residue == first:
                for i in keep:
                    symbol = frag.GetAtomWithIdx(
                        i
                    ).GetSymbol()

                    serial[symbol] += 1
                    name = (
                        prefix[symbol]
                        + f"{serial[symbol]:02d}"
                    )

                    assert name not in {
                        a.name for a in new_res.atoms()
                    }

                    cap_atoms[i] = fresh.addAtom(
                        name, elements[symbol], new_res
                    )
                    names[i] = name
                    positions.append(placed[i])

    for a, b in bonds:
        if a in mapping and b in mapping:
            fresh.addBond(mapping[a], mapping[b])

    # Covalent link between peptide N and I3CA carbonyl C.
    fresh.addBond(mapping[n], cap_atoms[1])

    cap_bonds = []

    for bond in frag.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()

        if i in cap_atoms and j in cap_atoms:
            fresh.addBond(
                cap_atoms[i], cap_atoms[j]
            )
            cap_bonds.append({
                "atom1": names[i],
                "atom2": names[j],
                "bond_type": str(bond.GetBondType()),
            })

    output_atoms = list(fresh.atoms())
    formula = Counter(
        a.element.symbol for a in output_atoms
    )

    assert formula == expected_atoms(seq), (
        f"{pid}: atom/formula mismatch "
        f"{formula} != {expected_atoms(seq)}"
    )

    assert len(list(fresh.residues())) == len(seq)

    if seq.startswith("H"):
        hist_h = {
            a.name for a in first.atoms()
        }
        assert (
            ("HD1" in hist_h)
            != ("HE2" in hist_h)
        ), "Histidine protonation/tautomer unresolved"

        histidine_tautomer = (
            "HD1" if "HD1" in hist_h else "HE2"
        )
    else:
        histidine_tautomer = "not_applicable"

    charge = (
        seq.count("K") + seq.count("R")
        - seq.count("D") - seq.count("E")
        - 1
    )

    electrons = sum(
        a.element.atomic_number
        for a in output_atoms
    ) - charge

    assert electrons % 2 == 0
    assert np.isfinite(positions).all()

    carbonyl_c = cap_atoms[1]
    bond_length = np.linalg.norm(
        positions[carbonyl_c.index]
        - positions[mapping[n].index]
    )

    assert 1.25 <= bond_length <= 1.50

    converted = unit.Quantity(
        [Vec3(*(p/10)) for p in positions],
        unit.nanometer,
    )

    target.mkdir(parents=True, exist_ok=False)

    pdb = target / f"{pid}_pH7.4.pdb"
    xyzfile = target / f"{pid}_pH7.4.xyz"

    with pdb.open("x") as f:
        PDBFile.writeFile(
            fresh, converted, f, keepIds=True
        )

    with xyzfile.open("x") as f:
        f.write(
            f"{len(output_atoms)}\n"
            f"{pid} charge={charge} multiplicity=1\n"
        )

        for atom, point in zip(
            output_atoms, positions
        ):
            f.write(
                f"{atom.element.symbol:2s} "
                f"{point[0]:16.8f} "
                f"{point[1]:16.8f} "
                f"{point[2]:16.8f}\n"
            )

    (target / "charge.txt").write_text(
        f"{charge}\n"
    )
    (target / "multiplicity.txt").write_text(
        "1\n"
    )

    metadata = {
        "peptide_id": pid,
        "sequence": seq,
        "n_terminus": "I3CA",
        "c_terminus": "NONE",
        "source_cif": str(cif),
        "source_cif_sha256": checksum(cif),
        "source_raw_sha256": checksum(raw),
        "pH_assumption": 7.4,
        "charge": charge,
        "multiplicity": 1,
        "histidine_tautomer": histidine_tautomer,
        "i3ca_reference_smiles": ACID,
        "i3ca_amide_proxy_smiles": PROXY,
        "cap_atom_names": {
            str(i): names[i] for i in keep
        },
        "cap_bonds": cap_bonds,
        "formula_atom_counts": dict(formula),
        "min_cap_peptide_heavy_distance_A": clearance,
        "amide_CN_distance_A": float(bond_length),
        "xyz_sha256": checksum(xyzfile),
        "state": (
            "STRUCTURE_CANDIDATE_INPUT_QC_PASS_"
            "XTB_NOT_STARTED"
        ),
        "limitations": (
            "RDKit fragment fitted to AF3-based peptide; "
            "independent post-preparation QC and "
            "conformational optimization are pending. "
            "Aromatic bond orders are retained in metadata."
        ),
    }

    (target / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )

    (target / "_PREP_COMPLETE").touch()

    print(
        f"PASS {pid} {seq} "
        f"q={charge:+d} "
        f"atoms={len(output_atoms)} "
        f"clearance={clearance:.2f} A"
    )


def main():
    with COHORT.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = list(csv.DictReader(f))

    assert len(rows) == 41

    selected = {
        r["peptide_id"]: r
        for r in rows
        if r["n_terminus"] == "I3CA"
    }

    assert {
        pid: r["sequence"]
        for pid, r in selected.items()
    } == EXPECTED

    frag, xyz, keep = make_fragment()

    for pid, row in sorted(selected.items()):
        prepare(row, frag, xyz, keep)

    print(
        "EXOTIC_I3CA6_PREPARATION_COMPLETED"
        " (6/6; NO_XTB_EXECUTED)"
    )


if __name__ == "__main__":
    main()
