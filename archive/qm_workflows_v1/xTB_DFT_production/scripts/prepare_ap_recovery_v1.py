#!/usr/bin/env python3
"""Independent A(P) recovery preflight. Original data remain unchanged."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[4]
MANIFEST = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "exotic41_xtb36_tasks_v1.csv"
)
OUT = ROOT / "data/qm/msa_free/exotic_ap_recovery_prepared_v1"
TASKS_OUT = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "exotic_ap_recovery_tasks_v1.csv"
)

FRAGMENT = "CC(=O)N[C@@H](C)P(=O)([O-])[O-]"

RECOVERY = {
    "dbaasps_23437": ("A", [20261101]),
    "dbaasps_23440": ("M", [20261101, 20261102, 20261103]),
}

FIELDS = [
    "task_id", "peptide_id", "candidate", "sequence",
    "charge", "multiplicity", "natoms", "input_xyz",
    "input_sha256", "reference_sdf", "reference_sdf_sha256",
    "parent_input_xyz", "parent_input_sha256",
]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def make_graph(seq):
    rw = Chem.RWMol(Chem.MolFromSequence(seq))

    def named(name):
        hits = [
            a.GetIdx()
            for a in rw.GetAtoms()
            if a.GetPDBResidueInfo()
            and a.GetPDBResidueInfo().GetName().strip() == name
        ]
        require(len(hits) == 1, f"{seq}: expected single {name}")
        return hits[0]

    rw.GetAtomWithIdx(named("N")).SetFormalCharge(1)
    rw.RemoveAtom(named("OXT"))
    carbon = named("C")

    fragment = Chem.MolFromSmiles(FRAGMENT)
    mapping = {
        i: rw.AddAtom(Chem.Atom(fragment.GetAtomWithIdx(i)))
        for i in range(3, 10)
    }

    for bond in fragment.GetBonds():
        a = bond.GetBeginAtomIdx()
        b = bond.GetEndAtomIdx()
        if a in mapping and b in mapping:
            rw.AddBond(mapping[a], mapping[b], bond.GetBondType())

    rw.AddBond(carbon, mapping[3], Chem.BondType.SINGLE)

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    centers = {
        a.GetIdx(): a.GetProp("_CIPCode")
        for a in mol.GetAtoms()
        if a.HasProp("_CIPCode")
    }

    require(
        len(centers) == 2
        and centers.get(mapping[4]) == "R",
        f"{seq}: unexpected CIP {centers}",
    )
    require(Chem.GetFormalCharge(mol) == -1, "Incorrect charge")

    return Chem.AddHs(mol), centers


def verify_3d(mol, expected):
    coords = np.array(mol.GetConformer().GetPositions())
    require(np.isfinite(coords).all(), "Nonfinite coordinates")

    observed = Chem.Mol(mol)
    for atom in observed.GetAtoms():
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)

    Chem.AssignAtomChiralTagsFromStructure(
        observed, replaceExistingTags=True
    )
    Chem.AssignStereochemistry(
        observed, cleanIt=True, force=True
    )

    volumes = {}

    for idx, expected_cip in expected.items():
        atom = observed.GetAtomWithIdx(idx)
        actual = (
            atom.GetProp("_CIPCode")
            if atom.HasProp("_CIPCode")
            else "UNASSIGNED"
        )
        require(
            actual == expected_cip,
            f"CIP:{idx}: {actual} != {expected_cip}",
        )

        heavy = [
            a.GetIdx()
            for a in mol.GetAtomWithIdx(idx).GetNeighbors()
            if a.GetSymbol() != "H"
        ]
        require(len(heavy) == 3, f"Stereo neighbors {idx}")

        vectors = [coords[i] - coords[idx] for i in heavy]
        volume = float(np.linalg.det(np.stack(vectors)))

        require(
            abs(volume) > 0.5,
            f"Stereo nearly planar {idx}: {volume:.3f}",
        )
        volumes[str(idx)] = round(volume, 5)

    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        d = float(np.linalg.norm(coords[a] - coords[b]))

        hydrogen = (
            mol.GetAtomWithIdx(a).GetSymbol() == "H"
            or mol.GetAtomWithIdx(b).GetSymbol() == "H"
        )
        low, high = (
            (0.65, 1.40) if hydrogen else (1.05, 2.15)
        )
        require(
            low <= d <= high,
            f"Invalid bond {a}-{b}: {d:.3f}",
        )

    return volumes


def main():
    require(MANIFEST.is_file(), f"Missing {MANIFEST}")
    require(not TASKS_OUT.exists(), "Recovery manifest exists")
    require(
        not TASKS_OUT.with_suffix(".sha256").exists(),
        "Recovery checksum exists",
    )
    require(not OUT.exists(), f"Recovery directory exists: {OUT}")

    with MANIFEST.open(newline="", encoding="utf-8") as f:
        rows = {
            r["peptide_id"]: r
            for r in csv.DictReader(f)
        }

    require(len(rows) == 35, "Unexpected parent peptide count")

    prepared = []

    for pid, (seq, seeds) in RECOVERY.items():
        row = rows[pid]
        require(
            row["sequence"] == seq and row["variant"] == "main",
            f"{pid}: wrong parent",
        )
        require(
            row["charge"] == "-1"
            and row["multiplicity"] == "1",
            f"{pid}: unexpected parent charge or multiplicity",
        )

        original = ROOT / row["input_xyz"]
        require(
            original.is_file()
            and sha(original) == row["input_sha256"],
            f"{pid}: frozen input mismatch",
        )

        for number, seed in enumerate(seeds, 1):
            mol, centers = make_graph(seq)

            params = AllChem.ETKDGv3()
            params.randomSeed = seed
            params.maxIterations = 300

            require(
                AllChem.EmbedMolecule(mol, params) == 0,
                f"{pid} seed={seed}: ETKDG failed",
            )
            require(
                AllChem.MMFFHasAllMoleculeParams(mol),
                f"{pid}: missing MMFF parameters",
            )
            code = AllChem.MMFFOptimizeMolecule(
                mol, maxIters=2000
            )
            require(
                code == 0,
                f"{pid} seed={seed}: MMFF not converged",
            )

            volumes = verify_3d(mol, centers)

            require(
                mol.GetNumAtoms() == int(row["natoms"]),
                f"{pid}: atom count mismatch",
            )

            source_elements = Counter(
                line.split()[0].capitalize()
                for line in original.read_text().splitlines()[2:]
                if line.strip()
            )
            new_elements = Counter(
                a.GetSymbol() for a in mol.GetAtoms()
            )
            require(
                new_elements == source_elements,
                f"{pid}: elemental formula differs",
            )

            prepared.append((
                pid, seq, seed, number, row,
                original, mol, centers, volumes,
            ))

    OUT.mkdir(parents=True, exist_ok=False)
    taskrows = []

    for tid, entry in enumerate(prepared):
        pid, seq, seed, number, parent, original, mol, centers, volumes = entry
        candidate = f"candidate_{number:02d}"
        folder = OUT / pid / candidate
        folder.mkdir(parents=True, exist_ok=False)

        xyzfile = folder / "input.xyz"
        sdffile = folder / "reference.sdf"
        coords = mol.GetConformer().GetPositions()

        with xyzfile.open("x") as f:
            f.write(
                f"{mol.GetNumAtoms()}\n"
                f"{pid} {candidate} q=-1 mult=1 RDKit_MMFF\n"
            )
            for atom, pos in zip(mol.GetAtoms(), coords):
                f.write(
                    f"{atom.GetSymbol():2s} "
                    f"{pos[0]:16.8f} "
                    f"{pos[1]:16.8f} "
                    f"{pos[2]:16.8f}\n"
                )

        writer = Chem.SDWriter(str(sdffile))
        writer.write(mol)
        writer.close()

        metadata = {
            "peptide_id": pid,
            "candidate": candidate,
            "sequence": seq,
            "charge": -1,
            "multiplicity": 1,
            "geometry_method": "RDKit ETKDGv3 + MMFF94",
            "seed": seed,
            "phosphonate_protonation": "-2",
            "ap_R_assignment": (
                "Working hypothesis except independently "
                "confirmed alafosfalin"
            ),
            "expected_cip": {
                str(i): c for i, c in centers.items()
            },
            "stereo_signed_volumes_A3": volumes,
            "rdkit_atom_order": (
                "Same order in reference.sdf and input.xyz"
            ),
            "original_input": str(original.relative_to(ROOT)),
            "original_sha256": sha(original),
            "input_sha256": sha(xyzfile),
            "reference_sdf_sha256": sha(sdffile),
            "state": "PRE_QC_PASS_XTB_NOT_STARTED",
        }

        (folder / "metadata.json").write_text(
            json.dumps(metadata, indent=2) + "\n"
        )
        (folder / "_PREP_COMPLETE").touch()

        taskrows.append({
            "task_id": str(tid),
            "peptide_id": pid,
            "candidate": candidate,
            "sequence": seq,
            "charge": "-1",
            "multiplicity": "1",
            "natoms": str(mol.GetNumAtoms()),
            "input_xyz": str(xyzfile.relative_to(ROOT)),
            "input_sha256": sha(xyzfile),
            "reference_sdf": str(sdffile.relative_to(ROOT)),
            "reference_sdf_sha256": sha(sdffile),
            "parent_input_xyz": str(original.relative_to(ROOT)),
            "parent_input_sha256": sha(original),
        })

        print(
            f"PREP_PASS {pid} {candidate} "
            f"seed={seed} atoms={mol.GetNumAtoms()} "
            f"volumes={volumes}"
        )

    TASKS_OUT.parent.mkdir(parents=True, exist_ok=True)

    with TASKS_OUT.open("x", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=FIELDS, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(taskrows)

    TASKS_OUT.with_suffix(".sha256").write_text(
        f"{sha(TASKS_OUT)}  {TASKS_OUT.name}\n"
    )

    print("\nAP_RECOVERY_PREFLIGHT_PASS: 4 / 4")
    print("MANIFEST:", TASKS_OUT.relative_to(ROOT))
    print("ORIGINAL_XTB_UNCHANGED")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
