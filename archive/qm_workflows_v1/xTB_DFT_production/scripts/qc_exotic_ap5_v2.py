#!/usr/bin/env python3
"""Read-only independent A(P) v2 input QC. No xTB."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from pdbfixer import PDBFixer
from openmm import unit
from rdkit import Chem
from rdkit.Geometry import Point3D

ROOT = Path(__file__).resolve().parents[4]
BASE = ROOT / "data/qm/msa_free/exotic_ap5_prepared_v2"
MANIFEST = ROOT / (
    "artifacts/qm_xtb_recovery_20261009/"
    "exotic41_metal_free_cohort_v1.csv"
)

FRAG = "CC(=O)N[C@@H](C)P(=O)([O-])[O-]"
AAP = "C[C@H](N)P(=O)(O)O"

EXPECTED = {
    "dbaasps_23437": "A",
    "dbaasps_23438": "R",
    "dbaasps_23439": "C",
    "dbaasps_23440": "M",
    "dbaasps_23450": "AAA",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def distance(a, b):
    return float(np.linalg.norm(a - b))


def check(row):
    pid = row["peptide_id"]
    seq = row["sequence"]
    folder = BASE / pid

    pdb = folder / f"{pid}_pH7.4.pdb"
    xyz = folder / f"{pid}_pH7.4.xyz"
    meta = json.loads(
        (folder / "metadata.json").read_text()
    )

    require(
        (folder / "_PREP_COMPLETE").is_file(),
        "Missing preparation marker"
    )
    require(
        (
            meta["peptide_id"],
            meta["sequence"],
            meta["c_terminus"],
        ) == (pid, seq, "A(P)"),
        "Metadata mismatch"
    )
    require(
        meta.get("fragment_optimization") == "UFF",
        "Incorrect optimization method"
    )
    require(
        meta.get(
            "terminal_carbonyl_oxygen_reconstructed"
        ) is True,
        "Carbonyl reconstruction not documented"
    )

    require(
        sha(xyz) == meta["xyz_sha256"],
        "XYZ checksum mismatch"
    )
    require(
        sha(Path(row["af3_model_cif"]))
        == meta["source_cif_sha256"],
        "AF3 checksum mismatch"
    )

    raw = ROOT / (
        "data/raw/dbaasp/peptides/"
        f"{pid.upper()}.json"
    )
    require(
        sha(raw) == meta["source_raw_sha256"],
        "DBAASP checksum mismatch"
    )

    source = json.loads(raw.read_text())
    require(
        (source.get("cTerminus") or {}).get("name")
        == "A(P)",
        "DBAASP chemistry mismatch"
    )
    require(
        not source.get("nTerminus"),
        "Unexpected N-terminal modification"
    )
    require(
        not any(
            source.get(k)
            for k in (
                "intrachainBonds",
                "interchainBonds",
                "coordinationBonds",
            )
        ),
        "Additional intramolecular bonds"
    )

    # Independent XYZ/PDB comparison.
    lines = xyz.read_text().splitlines()
    count = int(lines[0])
    parts = [
        line.split()
        for line in lines[2:]
        if line.strip()
    ]

    require(
        len(parts) == count,
        "XYZ atom count mismatch"
    )

    symbols = [r[0].capitalize() for r in parts]
    coords = np.array([
        list(map(float, r[1:4]))
        for r in parts
    ])

    require(
        np.isfinite(coords).all(),
        "Nonfinite coordinates"
    )

    pdb_rows = []
    residues = {}

    for line in pdb.read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue

        key = (
            line[21],
            line[22:26],
            line[26],
        )

        if key not in residues:
            residues[key] = len(residues)

        pdb_rows.append((
            residues[key],
            line[12:16].strip(),
            line[76:78].strip().capitalize(),
            np.array([
                float(line[i:i+8])
                for i in (30, 38, 46)
            ]),
        ))

    require(
        len(pdb_rows) == count
        and len(residues) == len(seq),
        "PDB inventory mismatch"
    )
    require(
        [r[2] for r in pdb_rows] == symbols,
        "PDB/XYZ element ordering mismatch"
    )
    require(
        max(
            distance(r[3], p)
            for r, p in zip(pdb_rows, coords)
        ) < 0.015,
        "PDB/XYZ coordinate mismatch"
    )

    index = {}

    for i, (res, name, _, _) in enumerate(pdb_rows):
        require(
            (res, name) not in index,
            "Duplicate atom identifier"
        )
        index[(res, name)] = i

    last = len(seq) - 1
    require(
        (last, "OXT") not in index,
        "Original terminal OXT still present"
    )

    carbon = index[(last, "C")]
    oxygen = index[(last, "O")]

    # Original AF3 heavy atoms must be preserved,
    # except the explicitly reconstructed C-terminal O
    # and removed OXT.
    af3 = PDBFixer(
        filename=row["af3_model_cif"]
    )

    source_coords = np.array([
        [p.x, p.y, p.z]
        for p in af3.positions.value_in_unit(
            unit.angstrom
        )
    ])

    source_indices = {
        (a.residue.index, a.name): a.index
        for a in af3.topology.atoms()
    }

    deltas = []

    for atom in af3.topology.atoms():
        if atom.element.symbol == "H":
            continue

        if (
            atom.residue.index == last
            and atom.name in ("O", "OXT")
        ):
            continue

        key = (atom.residue.index, atom.name)
        require(
            key in index,
            f"Missing original atom {key}"
        )

        deltas.append(distance(
            source_coords[atom.index],
            coords[index[key]]
        ))

    require(
        max(deltas) < 0.015,
        "Unexpected original AF3 atom displacement"
    )

    original_co = distance(
        source_coords[source_indices[(last, "C")]],
        source_coords[source_indices[(last, "O")]],
    )

    require(
        abs(
            original_co
            - meta["original_terminal_CO_distance_A"]
        ) < 0.001,
        "Original carbonyl provenance mismatch"
    )

    # Independent fragment connectivity.
    ref = Chem.AddHs(
        Chem.MolFromSmiles(FRAG)
    )

    names = {
        int(i): name
        for i, name in meta[
            "fragment_atom_names"
        ].items()
    }

    keep = (
        set(range(ref.GetNumAtoms()))
        - {0, 1, 2, 10, 11, 12}
    )

    require(
        set(names) == keep,
        "Fragment atom inventory mismatch"
    )

    mapping = {
        i: index[(last, name)]
        for i, name in names.items()
    }

    require(
        all(
            symbols[j] == ref.GetAtomWithIdx(i).GetSymbol()
            for i, j in mapping.items()
        ),
        "Fragment elemental identity mismatch"
    )

    expected_bonds = {
        (
            tuple(sorted((
                names[b.GetBeginAtomIdx()],
                names[b.GetEndAtomIdx()],
            ))),
            str(b.GetBondType()),
        )
        for b in ref.GetBonds()
        if b.GetBeginAtomIdx() in keep
        and b.GetEndAtomIdx() in keep
    }

    actual_bonds = {
        (
            tuple(sorted((a, b))),
            bond_type,
        )
        for a, b, bond_type
        in meta["fragment_bonds"]
    }

    require(
        expected_bonds == actual_bonds,
        "Fragment connectivity/bond-order mismatch"
    )

    # Independently reconstruct molecular formula.
    peptide = Chem.AddHs(
        Chem.MolFromSequence(seq)
    )
    phosphonate = Chem.AddHs(
        Chem.MolFromSmiles(AAP)
    )

    expected_formula = Counter(
        a.GetSymbol()
        for a in peptide.GetAtoms()
    )
    expected_formula.update(
        a.GetSymbol()
        for a in phosphonate.GetAtoms()
    )

    expected_formula["O"] -= 1
    expected_formula["H"] -= 2

    charge = (
        1
        + seq.count("K")
        + seq.count("R")
        - seq.count("D")
        - seq.count("E")
        - 2
    )

    expected_formula["H"] += charge

    require(
        Counter(symbols) == +expected_formula,
        "Molecular formula mismatch"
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

    # Chemistry-specific geometry.
    cn = distance(
        coords[carbon], coords[mapping[3]]
    )
    co = distance(
        coords[carbon], coords[oxygen]
    )
    cp = distance(
        coords[mapping[4]], coords[mapping[6]]
    )

    po = [
        distance(
            coords[mapping[6]],
            coords[mapping[i]],
        )
        for i in (7, 8, 9)
    ]

    require(
        1.25 <= cn <= 1.50,
        f"Amide C-N = {cn:.3f} A"
    )
    require(
        1.17 <= co <= 1.34,
        f"Carbonyl C=O = {co:.3f} A"
    )
    require(
        1.74 <= cp <= 1.92,
        f"Phosphonate C-P = {cp:.3f} A"
    )
    require(
        all(1.30 <= x <= 1.80 for x in po),
        f"Phosphonate P-O = {po}"
    )

    require(
        abs(
            co - meta[
                "repaired_terminal_CO_distance_A"
            ]
        ) < 0.02,
        "Reconstructed C=O metadata mismatch"
    )
    require(
        abs(
            cp - meta[
                "phosphonate_PC_distance_A"
            ]
        ) < 0.02,
        "C-P geometry metadata mismatch"
    )

    u = coords[oxygen] - coords[carbon]
    v = coords[mapping[3]] - coords[carbon]

    angle = float(np.degrees(np.arccos(
        np.clip(
            np.dot(u, v) / (
                np.linalg.norm(u)
                * np.linalg.norm(v)
            ),
            -1, 1,
        )
    )))

    require(
        110 <= angle <= 135,
        f"Carbonyl O-C-N angle = {angle:.2f}"
    )

    # Verify all fragment covalent bond lengths.
    for bond in ref.GetBonds():
        a = bond.GetBeginAtomIdx()
        b = bond.GetEndAtomIdx()

        if a not in mapping or b not in mapping:
            continue

        length = distance(
            coords[mapping[a]],
            coords[mapping[b]],
        )

        has_hydrogen = (
            ref.GetAtomWithIdx(a).GetAtomicNum() == 1
            or ref.GetAtomWithIdx(b).GetAtomicNum() == 1
        )

        low, high = (
            (0.70, 1.30)
            if has_hydrogen
            else (1.10, 2.05)
        )

        require(
            low <= length <= high,
            f"Bond {a}-{b}: {length:.3f} A"
        )

    # Independently calculate absolute stereochemistry
    # from the saved atomic coordinates.
    stereo_model = Chem.Mol(ref)
    conformer = Chem.Conformer(
        ref.GetNumAtoms()
    )

    for i in range(ref.GetNumAtoms()):
        if i in mapping:
            point = coords[mapping[i]]
        elif i == 1:
            point = coords[carbon]
        elif i == 2:
            point = coords[oxygen]
        elif i == 0:
            point = coords[index[(last, "CA")]]
        else:
            point = np.zeros(3)

        conformer.SetAtomPosition(
            i,
            Point3D(*map(float, point)),
        )

    stereo_model.RemoveAllConformers()
    stereo_model.AddConformer(conformer)

    for atom in stereo_model.GetAtoms():
        atom.SetChiralTag(
            Chem.ChiralType.CHI_UNSPECIFIED
        )

    Chem.AssignAtomChiralTagsFromStructure(
        stereo_model,
        replaceExistingTags=True,
    )
    Chem.AssignStereochemistry(
        stereo_model,
        cleanIt=True,
        force=True,
    )

    center = stereo_model.GetAtomWithIdx(4)

    require(
        center.HasProp("_CIPCode")
        and center.GetProp("_CIPCode") == "R",
        "Incorrect Ala(P) stereochemistry"
    )

    # Intermolecular-fragment versus peptide
    # heavy-atom clash screening.
    cap_heavy = [
        j for i, j in mapping.items()
        if symbols[j] != "H"
    ]

    peptide_heavy = [
        i
        for i, (_, _, symbol, _) in enumerate(pdb_rows)
        if symbol != "H"
        and i not in mapping.values()
        and i not in (carbon, oxygen)
    ]

    clearance = min(
        distance(coords[i], coords[j])
        for i in cap_heavy
        for j in peptide_heavy
    )

    require(
        clearance >= 1.65,
        f"Steric clash = {clearance:.3f} A"
    )

    return (
        f"PASS {pid} q={charge:+d} "
        f"atoms={count} "
        f"C=O={co:.3f}A "
        f"C-N={cn:.3f}A "
        f"C-P={cp:.3f}A "
        f"O-C-N={angle:.1f}deg "
        f"stereo=R "
        f"clearance={clearance:.2f}A"
    )


def main():
    with MANIFEST.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        rows = list(csv.DictReader(f))

    require(len(rows) == 41, "Cohort mismatch")

    selected = {
        r["peptide_id"]: r
        for r in rows
        if r["c_terminus"] == "A(P)"
    }

    require(
        {
            pid: row["sequence"]
            for pid, row in selected.items()
        } == EXPECTED,
        "A(P) membership mismatch"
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
        f"\nAP5_V2_INDEPENDENT_INPUT_QC: "
        f"{passed}/5 PASS"
    )
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")

    if passed != 5:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
