#!/usr/bin/env python3
"""Independent, read-only QC of four N-dodecylamide structures."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Geometry import Point3D
from pdbfixer import PDBFixer
from openmm import unit

ROOT = Path(__file__).resolve().parents[4]
BASE = ROOT / "data/qm/msa_free/exotic_dodecyl4_prepared_v1"
MANIFEST = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)

EXPECTED = {
    "dbaasps_17100": "V",
    "dbaasps_17101": "L",
    "dbaasps_17102": "I",
    "dbaasps_19631": "RRIRPRPPRLPRPRPR",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def distance(a, b):
    return float(np.linalg.norm(a - b))


def reference_molecule(sequence):
    """Independently construct protonated peptide N-dodecylamide."""

    rw = Chem.RWMol(Chem.MolFromSequence(sequence))

    def find(residue, name):
        found = [
            atom for atom in rw.GetAtoms()
            if atom.GetPDBResidueInfo()
            and atom.GetPDBResidueInfo().GetResidueNumber() == residue
            and atom.GetPDBResidueInfo().GetName().strip() == name
        ]
        require(
            len(found) == 1,
            f"Reference atom {residue}:{name} missing/duplicated"
        )
        return found[0]

    # Approximate pH 7.4 protonation states.
    find(1, "N").SetFormalCharge(+1)

    for res, aa in enumerate(sequence, 1):
        for letter, name, charge in (
            ("R", "NH1", +1),
            ("K", "NZ", +1),
            ("D", "OD2", -1),
            ("E", "OE2", -1),
        ):
            if aa == letter:
                find(res, name).SetFormalCharge(charge)

    oxt = find(len(sequence), "OXT")
    rw.RemoveAtom(oxt.GetIdx())

    carbon = find(len(sequence), "C").GetIdx()

    cap_n = rw.AddAtom(Chem.Atom("N"))
    rw.AddBond(carbon, cap_n, Chem.BondType.SINGLE)

    cap_carbons = []
    previous = cap_n

    for _ in range(12):
        new = rw.AddAtom(Chem.Atom("C"))
        rw.AddBond(previous, new, Chem.BondType.SINGLE)
        cap_carbons.append(new)
        previous = new

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    return mol, cap_n, cap_carbons


def read_structure(pid):
    folder = BASE / pid

    xyz_path = folder / f"{pid}_pH7.4.xyz"
    pdb_path = folder / f"{pid}_pH7.4.pdb"
    metadata_path = folder / "metadata.json"

    for path in (
        xyz_path, pdb_path, metadata_path,
        folder / "charge.txt",
        folder / "multiplicity.txt",
        folder / "_PREP_COMPLETE",
    ):
        require(path.is_file(), f"Missing file: {path}")

    meta = json.loads(metadata_path.read_text())

    require(
        sha(xyz_path) == meta["xyz_sha256"],
        "XYZ checksum mismatch"
    )

    lines = xyz_path.read_text().splitlines()
    n = int(lines[0])

    parsed = [
        line.split()
        for line in lines[2:]
        if line.strip()
    ]

    require(len(parsed) == n, "XYZ atom count mismatch")

    elements = [row[0].capitalize() for row in parsed]

    coords = np.array([
        list(map(float, row[1:4]))
        for row in parsed
    ])

    require(
        np.isfinite(coords).all(),
        "Nonfinite XYZ coordinates"
    )

    pdb_atoms = []
    residue_lookup = {}

    for line in pdb_path.read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue

        residue = (
            line[21],
            line[22:26],
            line[26],
        )

        if residue not in residue_lookup:
            residue_lookup[residue] = len(residue_lookup)

        pdb_atoms.append((
            residue_lookup[residue],
            line[12:16].strip(),
            line[76:78].strip().capitalize(),
            np.array([
                float(line[i:i+8])
                for i in (30, 38, 46)
            ])
        ))

    require(
        len(pdb_atoms) == n,
        "PDB/XYZ atom count mismatch"
    )

    require(
        [a[2] for a in pdb_atoms] == elements,
        "PDB/XYZ element mismatch"
    )

    delta = max(
        distance(a[3], p)
        for a, p in zip(pdb_atoms, coords)
    )

    require(
        delta < 0.015,
        f"PDB/XYZ coordinate mismatch: {delta:.4f} A"
    )

    atom_index = {}

    for i, (res, name, symbol, _) in enumerate(pdb_atoms):
        key = (res, name)

        require(
            key not in atom_index,
            f"Duplicate atom identifier: {key}"
        )

        atom_index[key] = i

    return (
        meta, elements, coords,
        pdb_atoms, atom_index, len(residue_lookup)
    )


def validate(row):
    pid = row["peptide_id"]
    seq = row["sequence"]
    folder = BASE / pid

    (
        meta, elements, coords,
        pdb_atoms, index, n_residues
    ) = read_structure(pid)

    require(
        meta["peptide_id"] == pid
        and meta["sequence"] == seq
        and meta["c_terminus"] == "C12H25-NH2",
        "Metadata mismatch"
    )

    require(
        n_residues == len(seq),
        "Peptide residue count mismatch"
    )

    cif = Path(row["af3_model_cif"])
    raw = ROOT / (
        "data/raw/dbaasp/peptides/"
        f"{pid.upper()}.json"
    )

    require(
        sha(cif) == meta["source_cif_sha256"],
        "AF3 provenance mismatch"
    )
    require(
        sha(raw) == meta["source_raw_sha256"],
        "DBAASP provenance mismatch"
    )

    source = json.loads(raw.read_text())

    require(
        (source.get("cTerminus") or {}).get("name")
        == "C12H25-NH2",
        "DBAASP terminal modification mismatch"
    )

    require(
        not source.get("nTerminus"),
        "Unexpected N-terminal modification"
    )

    for key in (
        "intrachainBonds",
        "interchainBonds",
        "coordinationBonds",
    ):
        require(
            not source.get(key),
            f"Unexpected {key}"
        )

    reference, cap_n, cap_carbons = reference_molecule(seq)
    last = len(seq) - 1

    # Map every independent reference heavy atom
    # to the saved PDB coordinates.
    mapping = {}

    for atom in reference.GetAtoms():
        i = atom.GetIdx()
        info = atom.GetPDBResidueInfo()

        if i == cap_n:
            key = (last, "NT")

        elif i in cap_carbons:
            number = cap_carbons.index(i) + 1
            key = (last, f"DC{number:02d}")

        else:
            require(
                info is not None,
                f"Reference atom {i} has no PDB identity"
            )

            name = info.GetName().strip()
            res = info.GetResidueNumber() - 1

            # PDBFixer/OpenMM and RDKit label the two
            # isoleucine branches differently.
            # The RDKit-built monomers retain RDKit labels.
            if len(seq) > 1 and info.GetResidueName().strip() == "ILE":
                if name == "CG1":
                    name = "CG2"
                elif name == "CG2":
                    name = "CG1"

            key = (res, name)

        require(
            key in index,
            f"Missing reference heavy atom: {key}"
        )

        j = index[key]

        require(
            elements[j] == atom.GetSymbol(),
            f"Element mismatch at {key}"
        )

        mapping[i] = j

    observed_heavy = {
        i for i, element in enumerate(elements)
        if element != "H"
    }

    require(
        set(mapping.values()) == observed_heavy,
        "Unexpected/missing heavy atoms"
    )

    # Molecular formula and formal charge.
    reference_h = Chem.AddHs(reference)

    expected_formula = Counter(
        atom.GetSymbol()
        for atom in reference_h.GetAtoms()
    )

    actual_formula = Counter(elements)

    require(
        actual_formula == expected_formula,
        "Formula mismatch: "
        f"{actual_formula} != {expected_formula}"
    )

    q = (
        1 + seq.count("K") + seq.count("R")
        - seq.count("D") - seq.count("E")
    )

    require(
        Chem.GetFormalCharge(reference) == q,
        "Reference formal charge mismatch"
    )

    require(
        int((folder / "charge.txt").read_text()) == q
        and meta["charge"] == q,
        "Charge mismatch"
    )

    require(
        int((folder / "multiplicity.txt").read_text()) == 1
        and meta["multiplicity"] == 1,
        "Multiplicity mismatch"
    )

    # One terminal amide N and exactly 12 alkyl carbons.
    require(
        sum(
            (last, f"DC{k:02d}") in index
            for k in range(1, 13)
        ) == 12,
        "Incomplete C12 alkyl chain"
    )

    require(
        (last, "OXT") not in index,
        "Unmodified terminal OXT still present"
    )

    carbon = index[(last, "C")]
    oxygen = index[(last, "O")]
    nt = index[(last, "NT")]

    co = distance(coords[carbon], coords[oxygen])
    cn = distance(coords[carbon], coords[nt])

    require(
        1.17 <= co <= 1.34,
        f"Invalid carbonyl C=O: {co:.3f} A"
    )

    require(
        1.25 <= cn <= 1.50,
        f"Invalid amide C-N: {cn:.3f} A"
    )

    # Validate every heavy-atom bond defined by
    # the independent RDKit molecular graph.
    invalid_bonds = []

    for bond in reference.GetBonds():
        a, b = (
            bond.GetBeginAtomIdx(),
            bond.GetEndAtomIdx(),
        )

        d = distance(
            coords[mapping[a]],
            coords[mapping[b]]
        )

        if not 1.10 <= d <= 2.05:
            invalid_bonds.append(
                f"{a}-{b}: {d:.3f} A"
            )

    require(
        not invalid_bonds,
        f"Invalid heavy bonds: {invalid_bonds[:8]}"
    )

    chain = [
        index[(last, f"DC{k:02d}")]
        for k in range(1, 13)
    ]

    nc_chain = distance(
        coords[nt], coords[chain[0]]
    )

    cc_distances = [
        distance(coords[a], coords[b])
        for a, b in zip(chain[:-1], chain[1:])
    ]

    require(
        1.35 <= nc_chain <= 1.60,
        f"Invalid N-alkyl bond: {nc_chain:.3f} A"
    )

    require(
        all(1.40 <= d <= 1.65 for d in cc_distances),
        f"Invalid alkyl-chain C-C lengths: {cc_distances}"
    )

    # Check absolute chirality from the stored
    # Cartesian coordinates, not from SMILES labels.
    stereo = Chem.Mol(reference)

    expected_cip = {
        atom.GetIdx(): atom.GetProp("_CIPCode")
        for atom in reference.GetAtoms()
        if atom.HasProp("_CIPCode")
    }

    conformer = Chem.Conformer(
        stereo.GetNumAtoms()
    )

    for i in range(stereo.GetNumAtoms()):
        p = coords[mapping[i]]
        conformer.SetAtomPosition(
            i, Point3D(*map(float, p))
        )

    stereo.RemoveAllConformers()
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

    mismatches = []

    for i, expected in expected_cip.items():
        atom = stereo.GetAtomWithIdx(i)

        observed = (
            atom.GetProp("_CIPCode")
            if atom.HasProp("_CIPCode")
            else "UNASSIGNED"
        )

        if observed != expected:
            mismatches.append(
                f"atom {i}: {observed} != {expected}"
            )

    require(
        not mismatches,
        f"Stereochemistry mismatch: {mismatches[:8]}"
    )

    # All H atoms should be close to a heavy atom.
    heavy_xyz = coords[list(observed_heavy)]

    unanchored_h = []

    for i, symbol in enumerate(elements):
        if symbol != "H":
            continue

        d = float(np.min(np.linalg.norm(
            heavy_xyz - coords[i],
            axis=1
        )))

        if not 0.65 <= d <= 1.40:
            unanchored_h.append((i, round(d, 3)))

    require(
        not unanchored_h,
        f"Unanchored H atoms: {unanchored_h[:8]}"
    )

    # Source-coordinate policy:
    # three monomers are fully rebuilt;
    # the 16-mer should retain its AF3 heavy atoms.
    if len(seq) == 1:
        require(
            meta["geometry"]["af3_coordinates_preserved"] is False,
            "Monomer reconstruction not documented"
        )

    else:
        require(
            meta["geometry"]["af3_coordinates_preserved"] is True,
            "AF3 preservation not documented"
        )

        fixer = PDBFixer(filename=str(cif))

        source_xyz = np.array([
            [v.x, v.y, v.z]
            for v in fixer.positions.value_in_unit(
                unit.angstrom
            )
        ])

        deviations = []

        for atom in fixer.topology.atoms():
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
                f"Missing original AF3 atom: {key}"
            )

            deviations.append(
                distance(
                    source_xyz[atom.index],
                    coords[index[key]]
                )
            )

        require(
            max(deviations) < 0.015,
            "Original AF3 heavy atoms were displaced"
        )

        # Verify stored cap connectivity against
        # independent dodecylamide reference.
        cap = meta["geometry"]

        cap_names = {
            int(i): name
            for i, name in cap["cap_atom_names"].items()
        }

        require(
            len(cap_names) == 39,
            "Incomplete dodecylamide cap atom inventory"
        )

        actual_bonds = {
            (
                tuple(sorted((a, b))),
                bond_type,
            )
            for a, b, bond_type in cap["cap_bonds"]
        }

        fragment = Chem.AddHs(
            Chem.MolFromSmiles("CC(=O)N" + "C" * 12)
        )

        removed = {0, 1, 2}
        removed.update(
            a.GetIdx()
            for a in fragment.GetAtoms()
            if a.GetSymbol() == "H"
            and a.GetNeighbors()[0].GetIdx() == 0
        )

        keep = set(range(fragment.GetNumAtoms())) - removed

        require(
            set(cap_names) == keep,
            "Cap reference atom index mismatch"
        )

        expected_bonds = {
            (
                tuple(sorted((
                    cap_names[b.GetBeginAtomIdx()],
                    cap_names[b.GetEndAtomIdx()],
                ))),
                str(b.GetBondType()),
            )
            for b in fragment.GetBonds()
            if b.GetBeginAtomIdx() in keep
            and b.GetEndAtomIdx() in keep
        }

        require(
            actual_bonds == expected_bonds,
            "Dodecylamide cap connectivity mismatch"
        )

    return (
        f"PASS {pid} "
        f"q={q:+d} "
        f"atoms={len(coords)} "
        f"C=O={co:.3f}A "
        f"C-N={cn:.3f}A "
        f"C12=12 "
        f"stereo={len(expected_cip)}_centers_PASS "
        f"formula={rdMolDescriptors.CalcMolFormula(reference)}"
    )


def main():
    with MANIFEST.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = list(csv.DictReader(f))

    require(len(rows) == 41, "Cohort size mismatch")

    selected = {
        row["peptide_id"]: row
        for row in rows
        if row["c_terminus"] == "C12H25-NH2"
    }

    require(
        {
            pid: row["sequence"]
            for pid, row in selected.items()
        } == EXPECTED,
        "Dodecylamide cohort mismatch"
    )

    passed = 0

    for pid, row in sorted(selected.items()):
        try:
            print(validate(row), flush=True)
            passed += 1

        except Exception as exc:
            print(
                f"FAIL {pid}: "
                f"{type(exc).__name__}: {exc}",
                flush=True
            )

    print(
        f"\nDODECYLAMIDE4_INDEPENDENT_INPUT_QC: "
        f"{passed}/4 PASS"
    )
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")

    if passed != 4:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
