#!/usr/bin/env python3
"""Independent read-only QC of two protonated EN peptides."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from pdbfixer import PDBFixer
from openmm import unit
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Geometry import Point3D

ROOT = Path(__file__).resolve().parents[4]
COHORT = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)
PREP = ROOT / "data/qm/msa_free/exotic_en2_prepared_v1"

TARGETS = {
    "dbaasps_5550": "GFFALIPKIISSPLFKTLLSAV",
    "dbaasps_5551": "KGFFALIPKIISSPLFKTLLSAV",
}

FRAGMENT = "CC(=O)NCC[NH3+]"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dist(a, b):
    return float(np.linalg.norm(a - b))


def reference_molecule(seq):
    rw = Chem.RWMol(Chem.MolFromSequence(seq))

    def find(residue, name):
        matches = [
            a for a in rw.GetAtoms()
            if a.GetPDBResidueInfo()
            and a.GetPDBResidueInfo().GetResidueNumber()
                == residue
            and a.GetPDBResidueInfo().GetName().strip()
                == name
        ]
        require(
            len(matches) == 1,
            f"Reference atom {residue}:{name} ambiguous"
        )
        return matches[0]

    find(1, "N").SetFormalCharge(+1)

    for i, aa in enumerate(seq, 1):
        for letter, name, charge in (
            ("K", "NZ", +1),
            ("R", "NH1", +1),
            ("D", "OD2", -1),
            ("E", "OE2", -1),
        ):
            if aa == letter:
                find(i, name).SetFormalCharge(charge)

    rw.RemoveAtom(
        find(len(seq), "OXT").GetIdx()
    )

    carbon = find(len(seq), "C").GetIdx()

    amide_n = rw.AddAtom(Chem.Atom("N"))
    ethyl_c1 = rw.AddAtom(Chem.Atom("C"))
    ethyl_c2 = rw.AddAtom(Chem.Atom("C"))

    ammonium = Chem.Atom("N")
    ammonium.SetFormalCharge(+1)
    terminal_n = rw.AddAtom(ammonium)

    for i, j in (
        (carbon, amide_n),
        (amide_n, ethyl_c1),
        (ethyl_c1, ethyl_c2),
        (ethyl_c2, terminal_n),
    ):
        rw.AddBond(i, j, Chem.BondType.SINGLE)

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    return mol, {
        amide_n: "NT",
        ethyl_c1: "EC1",
        ethyl_c2: "EC2",
        terminal_n: "ENN",
    }


def read_saved(pid):
    folder = PREP / pid

    pdb = folder / f"{pid}_pH7.4.pdb"
    xyz = folder / f"{pid}_pH7.4.xyz"

    for path in (
        pdb, xyz,
        folder / "metadata.json",
        folder / "charge.txt",
        folder / "multiplicity.txt",
        folder / "_PREP_COMPLETE",
    ):
        require(path.is_file(), f"Missing file: {path}")

    meta = json.loads(
        (folder / "metadata.json").read_text()
    )
    require(
        sha(xyz) == meta["xyz_sha256"],
        "XYZ checksum mismatch"
    )

    lines = xyz.read_text().splitlines()
    natoms = int(lines[0])
    parts = [
        line.split()
        for line in lines[2:]
        if line.strip()
    ]

    require(
        len(parts) == natoms,
        "XYZ atom count mismatch"
    )

    symbols = [r[0].capitalize() for r in parts]
    coords = np.asarray([
        list(map(float, r[1:4]))
        for r in parts
    ])

    require(
        np.isfinite(coords).all(),
        "Invalid XYZ coordinates"
    )

    pdb_rows = []
    residue_numbers = {}

    for line in pdb.read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue

        resid = (
            line[21],
            line[22:26],
            line[26],
        )

        if resid not in residue_numbers:
            residue_numbers[resid] = len(residue_numbers)

        pdb_rows.append((
            residue_numbers[resid],
            line[12:16].strip(),
            line[76:78].strip().capitalize(),
            np.array([
                float(line[k:k+8])
                for k in (30, 38, 46)
            ]),
        ))

    require(
        len(pdb_rows) == natoms,
        "PDB/XYZ atom counts differ"
    )
    require(
        [r[2] for r in pdb_rows] == symbols,
        "PDB/XYZ element ordering differs"
    )

    require(
        max(
            dist(r[3], coords[i])
            for i, r in enumerate(pdb_rows)
        ) < 0.015,
        "PDB/XYZ coordinate mismatch"
    )

    index = {}

    for i, (res, name, _, _) in enumerate(pdb_rows):
        key = (res, name)
        require(
            key not in index,
            f"Duplicate PDB atom: {key}"
        )
        index[key] = i

    return (
        meta, symbols, coords, index,
        len(residue_numbers)
    )


def check(row):
    pid = row["peptide_id"]
    seq = TARGETS[pid]
    folder = PREP / pid
    last = len(seq) - 1

    require(
        (row["sequence"], row["n_terminus"],
         row["c_terminus"]) == (seq, "NONE", "EN"),
        "Frozen manifest mismatch"
    )

    meta, symbols, xyz, index, nres = read_saved(pid)

    require(
        nres == len(seq),
        "Residue count mismatch"
    )
    require(
        (
            meta["peptide_id"],
            meta["sequence"],
            meta["n_terminus"],
            meta["c_terminus"],
        ) == (pid, seq, "NONE", "EN"),
        "Metadata mismatch"
    )
    require(
        meta["af3_heavy_coordinates_preserved"] is True,
        "AF3 preservation not documented"
    )

    cif = Path(row["af3_model_cif"])
    raw = (
        ROOT / "data/raw/dbaasp/peptides"
        / f"{pid.upper()}.json"
    )

    require(
        sha(cif) == meta["source_cif_sha256"],
        "AF3 SHA mismatch"
    )
    require(
        sha(raw) == meta["source_raw_sha256"],
        "DBAASP SHA mismatch"
    )

    source = json.loads(raw.read_text())

    require(
        (source.get("cTerminus") or {}).get("name")
        == "EN",
        "Original C-terminal chemistry mismatch"
    )
    require(
        not source.get("nTerminus"),
        "Unexpected N-terminal modification"
    )

    for field in (
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
    ):
        require(
            not source.get(field),
            f"Unexpected {field}"
        )

    ref, cap_names = reference_molecule(seq)
    mapping = {}

    # Map an independent heavy-atom molecular graph
    # onto the saved coordinates.
    for atom in ref.GetAtoms():
        i = atom.GetIdx()

        if i in cap_names:
            key = (last, cap_names[i])
        else:
            info = atom.GetPDBResidueInfo()
            require(
                info is not None,
                f"Missing reference atom metadata: {i}"
            )

            name = info.GetName().strip()

            # Match established AF3/IRDKit
            # isoleucine nomenclature convention.
            if info.GetResidueName().strip() == "ILE":
                name = {
                    "CG1": "CG2",
                    "CG2": "CG1",
                }.get(name, name)

            key = (
                info.GetResidueNumber() - 1,
                name,
            )

        require(
            key in index,
            f"Missing heavy atom: {key}"
        )

        j = index[key]
        require(
            symbols[j] == atom.GetSymbol(),
            f"Element mismatch at {key}"
        )
        mapping[i] = j

    observed_heavy = {
        i for i, symbol in enumerate(symbols)
        if symbol != "H"
    }

    require(
        set(mapping.values()) == observed_heavy,
        "Unexpected or missing heavy atoms"
    )

    # Independent molecular formula and formal charge.
    ref_h = Chem.AddHs(ref)
    expected = Counter(
        atom.GetSymbol()
        for atom in ref_h.GetAtoms()
    )
    actual = Counter(symbols)

    require(
        actual == expected,
        f"Formula mismatch: {actual} != {expected}"
    )

    charge = (
        2 + seq.count("K") + seq.count("R")
        - seq.count("D") - seq.count("E")
    )

    require(
        Chem.GetFormalCharge(ref) == charge,
        "Reference formal charge mismatch"
    )
    require(
        int((folder / "charge.txt").read_text())
        == meta["charge"] == charge,
        "Charge mismatch"
    )
    require(
        int((folder / "multiplicity.txt").read_text())
        == meta["multiplicity"] == 1,
        "Multiplicity mismatch"
    )

    electrons = sum(
        a.GetAtomicNum() for a in ref_h.GetAtoms()
    ) - charge

    require(
        electrons % 2 == 0,
        "Invalid singlet electron parity"
    )

    require(
        (last, "OXT") not in index,
        "Original OXT was not removed"
    )

    carbon = index[(last, "C")]
    oxygen = index[(last, "O")]
    nt = index[(last, "NT")]
    ec1 = index[(last, "EC1")]
    ec2 = index[(last, "EC2")]
    enn = index[(last, "ENN")]

    measured = {
        "C=O": dist(xyz[carbon], xyz[oxygen]),
        "C-N": dist(xyz[carbon], xyz[nt]),
        "N-C1": dist(xyz[nt], xyz[ec1]),
        "C1-C2": dist(xyz[ec1], xyz[ec2]),
        "C2-N+": dist(xyz[ec2], xyz[enn]),
    }

    for name, low, high in (
        ("C=O", 1.17, 1.34),
        ("C-N", 1.25, 1.50),
        ("N-C1", 1.35, 1.60),
        ("C1-C2", 1.40, 1.65),
        ("C2-N+", 1.35, 1.60),
    ):
        require(
            low <= measured[name] <= high,
            f"{name} invalid: {measured[name]:.3f} A"
        )

    u = xyz[oxygen] - xyz[carbon]
    v = xyz[nt] - xyz[carbon]

    angle = float(np.degrees(np.arccos(
        np.clip(
            np.dot(u, v) /
            (np.linalg.norm(u) * np.linalg.norm(v)),
            -1.0, 1.0,
        )
    )))

    require(
        110 <= angle <= 135,
        f"Invalid carbonyl O-C-N angle: {angle:.2f}"
    )

    # Check every heavy covalent bond, including
    # peptide internal bonds.
    for bond in ref.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        length = dist(xyz[mapping[a]], xyz[mapping[b]])

        require(
            1.10 <= length <= 2.05,
            f"Heavy bond {a}-{b}: {length:.3f} A"
        )

    # Independently verify EN cap connectivity and
    # explicit hydrogen attachment.
    fragment = Chem.AddHs(
        Chem.MolFromSmiles(FRAGMENT)
    )

    removed = {0, 1, 2}
    removed.update(
        atom.GetIdx()
        for atom in fragment.GetAtoms()
        if atom.GetSymbol() == "H"
        and atom.GetNeighbors()[0].GetIdx() == 0
    )
    keep = set(range(fragment.GetNumAtoms())) - removed

    names = {
        int(i): name
        for i, name in meta["fragment_atom_names"].items()
    }

    require(
        set(names) == keep,
        "EN fragment atom inventory mismatch"
    )
    require(
        len(keep) == 12
        and sum(
            fragment.GetAtomWithIdx(i).GetSymbol() == "H"
            for i in keep
        ) == 8,
        "EN hydrogen inventory mismatch"
    )

    require(
        all(
            (last, name) in index
            and symbols[index[(last, name)]]
                == fragment.GetAtomWithIdx(i).GetSymbol()
            for i, name in names.items()
        ),
        "EN atom identity mismatch"
    )

    expected_bonds = {
        (
            tuple(sorted((
                names[b.GetBeginAtomIdx()],
                names[b.GetEndAtomIdx()],
            ))),
            str(b.GetBondType()),
        )
        for b in fragment.GetBonds()
        if b.GetBeginAtomIdx() in keep
        and b.GetEndAtomIdx() in keep
    }

    observed_bonds = {
        (tuple(sorted((a, b))), bond_type)
        for a, b, bond_type in meta["fragment_bonds"]
    }

    require(
        expected_bonds == observed_bonds,
        "EN fragment bond topology mismatch"
    )

    for n_index, expected_h in ((3, 1), (6, 3)):
        atom = fragment.GetAtomWithIdx(n_index)
        attached_h = [
            n.GetIdx()
            for n in atom.GetNeighbors()
            if n.GetSymbol() == "H"
        ]
        require(
            len(attached_h) == expected_h,
            f"Incorrect H count on EN N{n_index}"
        )

    require(
        fragment.GetAtomWithIdx(6).GetFormalCharge() == 1,
        "Free EN amino group is not ammonium"
    )

    for bond in fragment.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a not in keep or b not in keep:
            continue

        length = dist(
            xyz[index[(last, names[a])]],
            xyz[index[(last, names[b])]],
        )
        has_h = (
            fragment.GetAtomWithIdx(a).GetSymbol() == "H"
            or fragment.GetAtomWithIdx(b).GetSymbol() == "H"
        )
        low, high = (
            (0.70, 1.30) if has_h else (1.10, 1.75)
        )
        require(
            low <= length <= high,
            f"EN bond {a}-{b}: {length:.3f} A"
        )

    # All original AF3 heavy atoms must remain fixed,
    # except for the intentionally removed OXT.
    af3 = PDBFixer(filename=str(cif))
    source_xyz = np.asarray([
        [p.x, p.y, p.z]
        for p in af3.positions.value_in_unit(
            unit.angstrom
        )
    ])

    deviations = []
    for atom in af3.topology.atoms():
        if atom.element.symbol == "H":
            continue
        if atom.residue.index == last and atom.name == "OXT":
            continue

        key = (atom.residue.index, atom.name)
        require(
            key in index,
            f"Missing original AF3 heavy atom: {key}"
        )
        deviations.append(dist(
            source_xyz[atom.index],
            xyz[index[key]]
        ))

    require(
        max(deviations) < 0.015,
        "Original AF3 heavy atoms displaced"
    )

    # Recalculate peptide absolute stereochemistry.
    stereo = Chem.Mol(ref)
    conformer = Chem.Conformer(
        stereo.GetNumAtoms()
    )
    for i, j in mapping.items():
        conformer.SetAtomPosition(
            i, Point3D(*map(float, xyz[j]))
        )

    stereo.AddConformer(conformer)

    expected_cip = {
        a.GetIdx(): a.GetProp("_CIPCode")
        for a in ref.GetAtoms()
        if a.HasProp("_CIPCode")
    }

    for atom in stereo.GetAtoms():
        atom.SetChiralTag(
            Chem.ChiralType.CHI_UNSPECIFIED
        )

    Chem.AssignAtomChiralTagsFromStructure(
        stereo, replaceExistingTags=True
    )
    Chem.AssignStereochemistry(
        stereo, cleanIt=True, force=True
    )

    for i, expected_code in expected_cip.items():
        atom = stereo.GetAtomWithIdx(i)
        observed_code = (
            atom.GetProp("_CIPCode")
            if atom.HasProp("_CIPCode")
            else "UNASSIGNED"
        )
        require(
            observed_code == expected_code,
            f"Stereochemistry at {i}: "
            f"{observed_code} != {expected_code}"
        )

    # Screen newly added EN heavy atoms against
    # all original peptide heavy atoms.
    cap_heavy = [
        index[(last, names[i])]
        for i in keep
        if fragment.GetAtomWithIdx(i).GetSymbol() != "H"
    ]

    peptide_heavy = [
        i for i in observed_heavy
        if i not in cap_heavy
        and i not in (carbon, oxygen)
    ]

    clearance = min(
        dist(xyz[i], xyz[j])
        for i in cap_heavy
        for j in peptide_heavy
    )

    require(
        clearance >= 1.65,
        f"EN cap clash: {clearance:.3f} A"
    )
    require(
        abs(
            clearance
            - meta["min_cap_peptide_heavy_distance_A"]
        ) < 0.02,
        "Cap clearance metadata mismatch"
    )

    return (
        f"PASS {pid} "
        f"q={charge:+d} "
        f"atoms={len(xyz)} "
        f"C-N={measured['C-N']:.3f}A "
        f"N-C1={measured['N-C1']:.3f}A "
        f"C1-C2={measured['C1-C2']:.3f}A "
        f"C2-N+={measured['C2-N+']:.3f}A "
        f"stereo={len(expected_cip)}_PASS "
        f"clearance={clearance:.2f}A "
        f"formula={rdMolDescriptors.CalcMolFormula(ref)}"
    )


def main():
    with COHORT.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = list(csv.DictReader(f))

    require(
        len(rows) == 41,
        "Frozen cohort mismatch"
    )

    selected = {
        r["peptide_id"]: r
        for r in rows
        if r["c_terminus"] == "EN"
    }

    require(
        {
            pid: row["sequence"]
            for pid, row in selected.items()
        } == TARGETS,
        "EN cohort mismatch"
    )

    passed = 0
    for pid, row in sorted(selected.items()):
        try:
            print(check(row), flush=True)
            passed += 1
        except Exception as exc:
            print(
                f"FAIL {pid}: "
                f"{type(exc).__name__}: {exc}",
                flush=True,
            )

    print(
        f"\nEN2_INDEPENDENT_INPUT_QC: {passed}/2 PASS"
    )
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")

    if passed != 2:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
