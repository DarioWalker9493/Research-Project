#!/usr/bin/env python3
"""Independent, read-only input QC of C4/C16 N-alkylamides."""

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
PREP = ROOT / "data/qm/msa_free/exotic_alkylamide2_prepared_v1"

TARGETS = {
    "dbaasps_17093": ("F", "C4H9-NH2", 4),
    "dbaasps_13463": ("KKLFKKILKYLA", "C16H33-NH2", 16),
}


def require(test, why):
    if not test:
        raise ValueError(why)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def distance(a, b):
    return float(np.linalg.norm(a - b))


def reference(seq, ncarbons):
    """Independently construct protonated peptide N-alkylamide."""
    rw = Chem.RWMol(Chem.MolFromSequence(seq))

    def find(res, name):
        hits = [
            a for a in rw.GetAtoms()
            if a.GetPDBResidueInfo()
            and a.GetPDBResidueInfo().GetResidueNumber() == res
            and a.GetPDBResidueInfo().GetName().strip() == name
        ]
        require(
            len(hits) == 1,
            f"Reference atom missing: {res}:{name}"
        )
        return hits[0]

    find(1, "N").SetFormalCharge(+1)

    for res, aa in enumerate(seq, 1):
        for letter, name, charge in (
            ("K", "NZ", 1),
            ("R", "NH1", 1),
            ("D", "OD2", -1),
            ("E", "OE2", -1),
        ):
            if aa == letter:
                find(res, name).SetFormalCharge(charge)

    rw.RemoveAtom(find(len(seq), "OXT").GetIdx())

    carbon = find(len(seq), "C").GetIdx()
    cap_n = rw.AddAtom(Chem.Atom("N"))
    rw.AddBond(carbon, cap_n, Chem.BondType.SINGLE)

    carbons = []
    previous = cap_n

    for _ in range(ncarbons):
        idx = rw.AddAtom(Chem.Atom("C"))
        rw.AddBond(previous, idx, Chem.BondType.SINGLE)
        carbons.append(idx)
        previous = idx

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    return mol, cap_n, carbons


def load_saved(pid):
    folder = PREP / pid
    pdb = folder / f"{pid}_pH7.4.pdb"
    xyz = folder / f"{pid}_pH7.4.xyz"

    for path in (
        pdb,
        xyz,
        folder / "metadata.json",
        folder / "charge.txt",
        folder / "multiplicity.txt",
        folder / "_PREP_COMPLETE",
    ):
        require(path.is_file(), f"Missing: {path}")

    meta = json.loads(
        (folder / "metadata.json").read_text()
    )

    require(
        sha(xyz) == meta["xyz_sha256"],
        "XYZ checksum mismatch"
    )

    lines = xyz.read_text().splitlines()
    count = int(lines[0])
    entries = [
        line.split()
        for line in lines[2:]
        if line.strip()
    ]

    require(len(entries) == count, "XYZ atom count mismatch")

    elements = [r[0].capitalize() for r in entries]
    coords = np.array([
        list(map(float, r[1:4]))
        for r in entries
    ])

    require(
        np.isfinite(coords).all(),
        "Nonfinite XYZ coordinates"
    )

    records = []
    residues = {}

    for line in pdb.read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue

        resid = (line[21], line[22:26], line[26])

        if resid not in residues:
            residues[resid] = len(residues)

        records.append((
            residues[resid],
            line[12:16].strip(),
            line[76:78].strip().capitalize(),
            np.array([
                float(line[i:i+8])
                for i in (30, 38, 46)
            ]),
        ))

    require(
        len(records) == count,
        "PDB atom count mismatch"
    )
    require(
        [r[2] for r in records] == elements,
        "PDB/XYZ element mismatch"
    )
    require(
        max(
            distance(r[3], coords[i])
            for i, r in enumerate(records)
        ) < 0.015,
        "PDB/XYZ coordinate mismatch"
    )

    index = {}

    for i, (res, name, _, _) in enumerate(records):
        require(
            (res, name) not in index,
            f"Duplicate atom identifier: {res}:{name}"
        )
        index[(res, name)] = i

    return meta, elements, coords, index, len(residues)


def check(row):
    pid = row["peptide_id"]
    seq, terminal, ncarbons = TARGETS[pid]
    folder = PREP / pid

    require(
        (
            row["sequence"],
            row["n_terminus"],
            row["c_terminus"],
        ) == (seq, "NONE", terminal),
        "Manifest mismatch"
    )

    meta, elements, coords, index, nres = load_saved(pid)

    require(nres == len(seq), "Residue count mismatch")
    require(
        (
            meta["peptide_id"],
            meta["sequence"],
            meta["c_terminus"],
            meta["alkyl_carbon_count"],
        ) == (pid, seq, terminal, ncarbons),
        "Metadata mismatch"
    )

    cif = Path(row["af3_model_cif"])
    raw = (
        ROOT / "data/raw/dbaasp/peptides"
        / f"{pid.upper()}.json"
    )

    require(
        meta["source_cif_sha256"] == sha(cif),
        "AF3 source checksum mismatch"
    )
    require(
        meta["source_raw_sha256"] == sha(raw),
        "DBAASP source checksum mismatch"
    )

    source = json.loads(raw.read_text())

    require(
        (source.get("cTerminus") or {}).get("name") == terminal,
        "Original chemical modification mismatch"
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
            f"Unresolved {field}"
        )

    mol, cap_n, cap_c = reference(seq, ncarbons)
    last = len(seq) - 1

    # Independent heavy-atom identity and inventory.
    mapping = {}

    for atom in mol.GetAtoms():
        i = atom.GetIdx()

        if i == cap_n:
            key = (last, "NT")
        elif i in cap_c:
            key = (last, f"DC{cap_c.index(i)+1:02d}")
        else:
            info = atom.GetPDBResidueInfo()
            require(
                info is not None,
                f"Reference atom {i} lacks PDB identity"
            )

            name = info.GetName().strip()

            # AF3/PDBFixer and RDKit use opposite
            # CG1/CG2 naming for isoleucine.
            if (
                len(seq) > 1
                and info.GetResidueName().strip() == "ILE"
            ):
                name = {
                    "CG1": "CG2",
                    "CG2": "CG1",
                }.get(name, name)

            key = (
                info.GetResidueNumber() - 1,
                name,
            )

        require(key in index, f"Missing atom {key}")

        j = index[key]
        require(
            elements[j] == atom.GetSymbol(),
            f"Element mismatch at {key}"
        )
        mapping[i] = j

    heavy = {
        i for i, symbol in enumerate(elements)
        if symbol != "H"
    }

    require(
        set(mapping.values()) == heavy,
        "Missing/unexpected heavy atoms"
    )

    # Independent formula and ionization state.
    ref_h = Chem.AddHs(mol)
    expected_formula = Counter(
        atom.GetSymbol()
        for atom in ref_h.GetAtoms()
    )
    actual_formula = Counter(elements)

    require(
        actual_formula == expected_formula,
        f"Formula mismatch: {actual_formula} "
        f"!= {expected_formula}"
    )

    charge = (
        1
        + seq.count("K")
        + seq.count("R")
        - seq.count("D")
        - seq.count("E")
    )

    require(
        Chem.GetFormalCharge(mol) == charge,
        "Reference charge mismatch"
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
        "Electron parity mismatch"
    )

    require(
        (last, "OXT") not in index,
        "Terminal OXT not removed"
    )

    carbon = index[(last, "C")]
    oxygen = index[(last, "O")]
    nitrogen = index[(last, "NT")]

    co = distance(coords[carbon], coords[oxygen])
    cn = distance(coords[carbon], coords[nitrogen])

    require(
        1.17 <= co <= 1.34,
        f"Carbonyl C=O = {co:.3f} A"
    )
    require(
        1.25 <= cn <= 1.50,
        f"Amide C-N = {cn:.3f} A"
    )

    require(
        abs(meta["geometry"]["terminal_CO_A"] - co) < 0.02,
        "Carbonyl metadata mismatch"
    )
    require(
        abs(meta["geometry"]["terminal_CN_A"] - cn) < 0.02,
        "Amide metadata mismatch"
    )

    # All heavy covalent bonds.
    for bond in mol.GetBonds():
        a = bond.GetBeginAtomIdx()
        b = bond.GetEndAtomIdx()
        length = distance(
            coords[mapping[a]],
            coords[mapping[b]]
        )

        require(
            1.10 <= length <= 2.05,
            f"Heavy bond {a}-{b} = {length:.3f} A"
        )

    chain = [
        index[(last, f"DC{k:02d}")]
        for k in range(1, ncarbons + 1)
    ]

    require(
        1.35 <= distance(
            coords[nitrogen], coords[chain[0]]
        ) <= 1.60,
        "N-alkyl bond length mismatch"
    )

    require(
        all(
            1.40 <= distance(coords[a], coords[b]) <= 1.65
            for a, b in zip(chain[:-1], chain[1:])
        ),
        "Alkyl chain C-C bond mismatch"
    )

    u = coords[oxygen] - coords[carbon]
    v = coords[nitrogen] - coords[carbon]

    angle = float(np.degrees(np.arccos(
        np.clip(
            np.dot(u, v)
            / (np.linalg.norm(u) * np.linalg.norm(v)),
            -1, 1,
        )
    )))

    require(
        110 <= angle <= 135,
        f"Carbonyl O-C-N angle = {angle:.1f} deg"
    )

    # Independently recalculate chirality from XYZ.
    stereo = Chem.Mol(mol)
    conformer = Chem.Conformer(mol.GetNumAtoms())

    for i, j in mapping.items():
        conformer.SetAtomPosition(
            i, Point3D(*map(float, coords[j]))
        )

    stereo.AddConformer(conformer)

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

    expected_cip = {
        atom.GetIdx(): atom.GetProp("_CIPCode")
        for atom in mol.GetAtoms()
        if atom.HasProp("_CIPCode")
    }

    require(
        bool(expected_cip),
        "Reference has no stereocenters"
    )

    for i, expected in expected_cip.items():
        atom = stereo.GetAtomWithIdx(i)

        require(
            atom.HasProp("_CIPCode")
            and atom.GetProp("_CIPCode") == expected,
            f"Incorrect stereochemistry at atom {i}"
        )

    # Hydrogen anchoring.
    heavy_xyz = coords[sorted(heavy)]

    for i, symbol in enumerate(elements):
        if symbol != "H":
            continue

        nearest = float(np.linalg.norm(
            heavy_xyz - coords[i], axis=1
        ).min())

        require(
            0.65 <= nearest <= 1.40,
            f"Unanchored hydrogen {i}: {nearest:.3f} A"
        )

    if ncarbons == 4:
        require(
            meta["geometry"]["af3_coordinates_preserved"] is False,
            "Monomer reconstruction not documented"
        )

    else:
        # All original AF3 heavy atoms except
        # terminal OXT must remain unchanged.
        require(
            meta["geometry"]["af3_coordinates_preserved"] is True,
            "AF3 preservation not documented"
        )

        af3 = PDBFixer(filename=str(cif))
        original_coords = np.array([
            [p.x, p.y, p.z]
            for p in af3.positions.value_in_unit(
                unit.angstrom
            )
        ])

        max_delta = 0.0

        for atom in af3.topology.atoms():
            if atom.element.symbol == "H":
                continue

            if (
                atom.residue.index == last
                and atom.name == "OXT"
            ):
                continue

            key = (atom.residue.index, atom.name)
            require(
                key in index,
                f"Missing original AF3 atom {key}"
            )

            max_delta = max(
                max_delta,
                distance(
                    original_coords[atom.index],
                    coords[index[key]]
                )
            )

        require(
            max_delta < 0.015,
            f"AF3 displacement = {max_delta:.3f} A"
        )

        # Independently verify C16-cap connectivity.
        fragment = Chem.AddHs(
            Chem.MolFromSmiles(
                "CC(=O)N" + "C" * ncarbons
            )
        )

        removed = {0, 1, 2}
        removed.update(
            atom.GetIdx()
            for atom in fragment.GetAtoms()
            if atom.GetSymbol() == "H"
            and atom.GetNeighbors()[0].GetIdx() == 0
        )

        keep = (
            set(range(fragment.GetNumAtoms()))
            - removed
        )

        names = {
            int(i): name
            for i, name
            in meta["geometry"]["cap_atom_names"].items()
        }

        require(
            set(names) == keep,
            "Cap atom inventory mismatch"
        )
        require(
            all(
                (last, name) in index
                and elements[index[(last, name)]]
                == fragment.GetAtomWithIdx(i).GetSymbol()
                for i, name in names.items()
            ),
            "Cap atom identities mismatch"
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

        actual_bonds = {
            (tuple(sorted((a, b))), bond_type)
            for a, b, bond_type
            in meta["geometry"]["cap_bonds"]
        }

        require(
            actual_bonds == expected_bonds,
            "C16 cap bond connectivity mismatch"
        )

        cap_heavy = [
            index[(last, names[i])]
            for i in keep
            if fragment.GetAtomWithIdx(i).GetSymbol() != "H"
        ]

        peptide_heavy = [
            i for i in heavy
            if i not in cap_heavy
            and i not in (carbon, oxygen)
        ]

        clearance = min(
            distance(coords[i], coords[j])
            for i in cap_heavy
            for j in peptide_heavy
        )

        require(
            clearance >= 1.65,
            f"C16 cap clash = {clearance:.3f} A"
        )
        require(
            abs(
                clearance
                - meta["geometry"][
                    "minimum_cap_peptide_heavy_distance_A"
                ]
            ) < 0.02,
            "Cap clearance metadata mismatch"
        )

    return (
        f"PASS {pid} "
        f"q={charge:+d} "
        f"atoms={len(coords)} "
        f"C=O={co:.3f}A "
        f"C-N={cn:.3f}A "
        f"alkyl_C={ncarbons} "
        f"stereo={len(expected_cip)}_PASS "
        f"formula={rdMolDescriptors.CalcMolFormula(mol)}"
    )


def main():
    with COHORT.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = list(csv.DictReader(f))

    require(
        len(rows) == 41,
        "Frozen cohort is not 41"
    )

    selected = {
        row["peptide_id"]: row
        for row in rows
        if row["peptide_id"] in TARGETS
    }

    require(
        set(selected) == set(TARGETS),
        "Selected cohort mismatch"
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
                flush=True
            )

    print(
        f"\nALKYLAMIDE2_INDEPENDENT_INPUT_QC: "
        f"{passed}/2 PASS"
    )
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")

    if passed != 2:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
