#!/usr/bin/env python3
"""Read-only source/xTB chemistry audit with recovery selection.

Reuses independent QC reference models already in this repository.
No xTB runs and no changes to source or structure files.
"""

import argparse
import csv
import hashlib
import importlib
import json
import math
import re
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Geometry import Point3D


ROOT = Path(__file__).resolve().parents[4]

ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

MANIFEST = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "exotic41_xtb36_tasks_v1.csv"
)

REC_MANIFEST = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "exotic_ap_recovery_tasks_v1.csv"
)

ORIGINAL = ROOT / (
    "data/qm/msa_free/xtb/"
    "exotic41_gfn2_alpb_water_24h_v1"
)

RECOVERY = ROOT / (
    "data/qm/msa_free/xtb/"
    "exotic_ap_recovery_gfn2_alpb_water_v1"
)

REPORT = ART / "exotic41_xtb_final_qc_v1"

REPLACED = {
    "dbaasps_23437",
    "dbaasps_23440",
}
REPLACED.add("dbaasps_21386")


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verified_csv(path, expected):
    check = path.with_suffix(".sha256")

    need(
        path.is_file() and check.is_file(),
        f"Missing manifest/checksum: {path}",
    )

    token = check.read_text().strip().split()

    need(
        len(token) >= 2
        and token[0] == sha(path)
        and Path(token[-1]).name == path.name,
        f"Checksum failure: {path}",
    )

    with path.open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))

    need(
        len(rows) == expected,
        f"{path.name}: {len(rows)} != {expected}",
    )

    return rows


def read_xyz(path):
    lines = path.read_text().splitlines()

    n = int(lines[0])
    rows = [
        line.split()
        for line in lines[2:]
        if line.strip()
    ]

    need(
        len(rows) == n
        and all(len(row) == 4 for row in rows),
        f"Invalid XYZ: {path}",
    )

    symbols = [row[0].capitalize() for row in rows]

    coords = np.array([
        [float(x) for x in row[1:]]
        for row in rows
    ])

    need(
        np.isfinite(coords).all(),
        f"Nonfinite coordinates: {path}",
    )

    return symbols, coords


def read_pdb(path):
    index = {}
    symbols = []
    names = []
    residue_ids = {}

    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue

        residue = (
            line[21],
            line[22:26],
            line[26],
        )

        if residue not in residue_ids:
            residue_ids[residue] = len(residue_ids)

        name = line[12:16].strip()
        key = (residue_ids[residue], name)

        need(
            key not in index,
            f"Duplicate PDB atom: {key}",
        )

        index[key] = len(symbols)
        symbols.append(
            line[76:78].strip().capitalize()
        )
        names.append(name)

    return index, symbols, names


def read_wbo(path):
    result = {}

    for line in path.read_text().splitlines():
        parts = line.split()

        if len(parts) < 3:
            continue

        try:
            a = int(parts[0]) - 1
            b = int(parts[1]) - 1
            value = float(parts[2])
        except ValueError:
            continue

        key = tuple(sorted((a, b)))
        result[key] = max(
            value, result.get(key, 0.0)
        )

    need(bool(result), f"Empty WBO: {path}")
    return result


def read_energy(path):
    matches = re.findall(
        r"TOTAL ENERGY\s+"
        r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)"
        r"(?:[EeDd][-+]?\d+)?)",
        path.read_text(),
        re.IGNORECASE,
    )

    need(bool(matches), f"Energy missing: {path}")

    return float(
        matches[-1].replace("D", "E").replace("d", "e")
    )


def mod(name):
    return importlib.import_module(
        "qc_exotic_" + name + "_v1"
    )


def atom_by_name(rw, residue, name):
    found = [
        atom.GetIdx()
        for atom in rw.GetAtoms()
        if atom.GetPDBResidueInfo()
        and atom.GetPDBResidueInfo().GetResidueNumber()
            == residue
        and atom.GetPDBResidueInfo().GetName().strip()
            == name
    ]

    need(
        len(found) == 1,
        f"Reference atom missing: {residue}:{name}",
    )

    return found[0]


def sidechain_charges(rw, sequence):
    for position, aa in enumerate(sequence, 1):
        for letter, name, charge in (
            ("K", "NZ", 1),
            ("R", "NH1", 1),
            ("D", "OD2", -1),
            ("E", "OE2", -1),
        ):
            if aa == letter:
                idx = atom_by_name(
                    rw, position, name
                )
                rw.GetAtomWithIdx(idx).SetFormalCharge(
                    charge
                )


def append_fragment(rw, fragment, keep):
    mapping = {}

    for i in keep:
        mapping[i] = rw.AddAtom(
            Chem.Atom(fragment.GetAtomWithIdx(i))
        )

    for bond in fragment.GetBonds():
        a = bond.GetBeginAtomIdx()
        b = bond.GetEndAtomIdx()

        if a in mapping and b in mapping:
            rw.AddBond(
                mapping[a],
                mapping[b],
                bond.GetBondType(),
            )

    return mapping


def ap_reference(sequence, metadata):
    rw = Chem.RWMol(
        Chem.MolFromSequence(sequence)
    )

    rw.RemoveAtom(
        atom_by_name(rw, len(sequence), "OXT")
    )

    rw.GetAtomWithIdx(
        atom_by_name(rw, 1, "N")
    ).SetFormalCharge(1)

    sidechain_charges(rw, sequence)

    fragment = Chem.MolFromSmiles(
        "CC(=O)N[C@@H](C)P(=O)([O-])[O-]"
    )

    mapping = append_fragment(
        rw, fragment, range(3, 10)
    )

    rw.AddBond(
        atom_by_name(rw, len(sequence), "C"),
        mapping[3],
        Chem.BondType.SINGLE,
    )

    names = {
        int(k): v
        for k, v in metadata[
            "fragment_atom_names"
        ].items()
    }

    overrides = {
        mapping[i]: (len(sequence)-1, names[i])
        for i in mapping
    }

    return rw.GetMol(), overrides, False


def i3ca_reference(sequence, metadata):
    rw = Chem.RWMol(
        Chem.MolFromSequence(sequence)
    )

    sidechain_charges(rw, sequence)

    rw.GetAtomWithIdx(
        atom_by_name(rw, len(sequence), "OXT")
    ).SetFormalCharge(-1)

    fragment = Chem.MolFromSmiles(
        "NC(=O)c1c[nH]c2ccccc12"
    )

    mapping = append_fragment(
        rw,
        fragment,
        range(1, fragment.GetNumAtoms()),
    )

    rw.AddBond(
        atom_by_name(rw, 1, "N"),
        mapping[1],
        Chem.BondType.SINGLE,
    )

    names = {
        int(k): v
        for k, v in metadata[
            "cap_atom_names"
        ].items()
    }

    overrides = {
        mapping[i]: (0, names[i])
        for i in mapping
    }

    return rw.GetMol(), overrides, False


def reference(task, metadata):
    pid = task["peptide_id"]
    sequence = task["sequence"]

    family = next(
        (
            part
            for part in Path(
                task.get("reference_input_xyz", task["input_xyz"])
            ).parts
            if part.startswith("exotic")
            and "_prepared_" in part
        ),
        None,
    )

    need(
        family is not None,
        f"Unknown preparation family: {pid}",
    )

    family = (
        family.removeprefix("exotic_")
        .split("_prepared_")[0]
    )

    if family == "exotic6":
        family = "6"

    last = len(sequence)-1
    overrides = {}
    positional = False

    if family == "hydroxyacyl4":
        m = mod("hydroxyacyl4")

        _, _, length, branches = m.EXPECTED[pid]

        mol, names, _ = m.reference(
            sequence, length, branches
        )

        overrides = {
            i: (0, name)
            for i, name in names.items()
        }

    elif family == "bza_amd1":
        mol, overrides, _ = (
            mod("bza_amd1").independent_reference()
        )

    elif family == "dodecyl4":
        mol, nt, carbons = (
            mod("dodecyl4").reference_molecule(
                sequence
            )
        )

        overrides = {
            nt: (last, "NT")
        }
        overrides.update({
            i: (last, f"DC{k:02d}")
            for k, i in enumerate(carbons, 1)
        })

    elif family == "alkylamide2":
        m = mod("alkylamide2")
        _, _, ncarbons = m.TARGETS[pid]

        mol, nt, carbons = m.reference(
            sequence, ncarbons
        )

        overrides = {
            nt: (last, "NT")
        }
        overrides.update({
            i: (last, f"DC{k:02d}")
            for k, i in enumerate(carbons, 1)
        })

    elif family == "en2":
        mol, names = (
            mod("en2").reference_molecule(
                sequence
            )
        )

        overrides = {
            i: (last, name)
            for i, name in names.items()
        }

    elif family == "3meacl_c14amide1":
        mol, overrides, _ = (
            mod(
                "3meacl_c14amide1"
            ).independent_reference()
        )

    elif family == "c10_spr1":
        mol, overrides = (
            mod("c10_spr1").reference()
        )

    elif family == "i3ca6":
        mol, overrides, positional = (
            i3ca_reference(
                sequence, metadata
            )
        )

    elif family == "ap5":
        mol, overrides, positional = (
            ap_reference(
                sequence, metadata
            )
        )

    elif family == "6":
        mol = mod("chemistry").expected_reference(
            sequence,
            metadata["n_terminus"],
            metadata["c_terminus"],
        )

    elif family == "rim_variants":
        m = mod("rim_variants")

        mol, _, _, _ = m.reference(
            task["variant"]
        )
        positional = True

    elif family == "dimiq2":
        m = mod("dimiq2")
        core, c2 = m.establish_c2()

        mol, _, _ = m.reference(
            sequence, core, c2
        )
        positional = True

    else:
        raise ValueError(
            f"Unsupported family {family}: {pid}"
        )

    mol = Chem.RemoveHs(mol)

    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(
        mol, cleanIt=True, force=True
    )

    return mol, overrides, positional, family


def mapped_heavy(
    mol, overrides, positional,
    pdb_index, elements, coordinates,
    pdb_names, family, variant, sequence,
):
    heavy = {
        i
        for i, symbol in enumerate(elements)
        if symbol != "H"
    }

    if positional:
        m = (
            mod("rim_variants")
            if family == "rim_variants"
            else mod("dimiq2")
        )

        explicit = Chem.AddHs(mol)

        need(
            explicit.GetNumAtoms() == len(elements),
            "Full molecule atom count mismatch",
        )

        if family == "rim_variants":
            _, offset, _, _ = m.reference(variant)

            expected_names = m.atom_names(
                explicit, offset
            )

        else:
            core, c2 = m.establish_c2()
            _, offset, _ = m.reference(
                sequence, core, c2
            )

            expected_names = m.expected_names(
                explicit, offset, core.GetNumAtoms()
            )

        need(
            [
                expected_names[i]
                for i in range(len(elements))
            ] == pdb_names,
            "Full molecule ordering/names mismatch",
        )

        mapping = {
            atom.GetIdx(): atom.GetIdx()
            for atom in mol.GetAtoms()
        }

    else:
        ile_map = {}
        mapping = {}

        for atom in mol.GetAtoms():
            i = atom.GetIdx()

            if i in overrides:
                key = overrides[i]

            else:
                info = atom.GetPDBResidueInfo()

                need(
                    info is not None,
                    f"No PDB reference identity: {i}",
                )

                residue = (
                    info.GetResidueNumber() - 1
                )
                name = info.GetName().strip()

                if (
                    info.GetResidueName().strip()
                        == "ILE"
                    and name in ("CG1", "CG2")
                ):
                    if residue not in ile_map:
                        cd = pdb_index[
                            (residue, "CD1")
                        ]

                        distances = {
                            n: np.linalg.norm(
                                coordinates[
                                    pdb_index[(residue, n)]
                                ] - coordinates[cd]
                            )
                            for n in ("CG1", "CG2")
                        }

                        actual = min(
                            distances,
                            key=distances.get,
                        )

                        need(
                            distances[actual] < 1.85,
                            "Cannot map isoleucine branch",
                        )

                        reference_cd = next(
                            a
                            for a in mol.GetAtoms()
                            if a.GetPDBResidueInfo()
                            and a.GetPDBResidueInfo()
                                .GetResidueNumber()
                                == residue + 1
                            and a.GetPDBResidueInfo()
                                .GetName().strip()
                                == "CD1"
                        )

                        reference_neighbors = [
                            a.GetPDBResidueInfo()
                                .GetName().strip()
                            for a in reference_cd.GetNeighbors()
                            if a.GetPDBResidueInfo()
                            and a.GetPDBResidueInfo()
                                .GetName().strip()
                                in ("CG1", "CG2")
                        ]

                        need(
                            len(reference_neighbors) == 1,
                            "Ambiguous isoleucine branch",
                        )

                        ref_branch = reference_neighbors[0]

                        ile_map[residue] = {
                            ref_branch: actual,
                            (
                                "CG2" if ref_branch == "CG1"
                                else "CG1"
                            ): (
                                "CG2" if actual == "CG1"
                                else "CG1"
                            ),
                        }

                    name = ile_map[residue][name]

                key = (residue, name)

            need(
                key in pdb_index,
                f"Missing coordinate atom {key}",
            )

            mapping[i] = pdb_index[key]

    need(
        len(mapping) == len(heavy)
        and set(mapping.values()) == heavy,
        "Incomplete heavy-atom reference coverage",
    )

    need(
        all(
            elements[j]
            == mol.GetAtomWithIdx(i).GetSymbol()
            for i, j in mapping.items()
        ),
        "Reference element mapping mismatch",
    )

    return mapping


def observed_cip(mol, mapping, coordinates):
    stereo = Chem.Mol(mol)
    stereo.RemoveAllConformers()

    conformer = Chem.Conformer(
        stereo.GetNumAtoms()
    )

    for i, j in mapping.items():
        conformer.SetAtomPosition(
            i,
            Point3D(
                *map(float, coordinates[j])
            ),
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

    return {
        atom.GetIdx(): atom.GetProp("_CIPCode")
        for atom in stereo.GetAtoms()
        if atom.HasProp("_CIPCode")
    }


def bond_key(a, b):
    return tuple(sorted((a, b)))


def check_chemistry(
    mol, mapping, elements,
    original, optimized, wbo, issues,
):
    expected = {
        bond_key(
            mapping[bond.GetBeginAtomIdx()],
            mapping[bond.GetEndAtomIdx()],
        ): bond
        for bond in mol.GetBonds()
    }

    # Explicit reference heavy-atom bonds.
    for (a, b), bond in expected.items():
        distance = np.linalg.norm(
            optimized[a] - optimized[b]
        )
        order = wbo.get((a, b), 0.0)

        if not 1.04 <= distance <= 2.16:
            issues.append(
                f"EXPECTED_HEAVY_BOND_DISTANCE:"
                f"{a+1}-{b+1}:{distance:.3f}"
            )

        if order < 0.35:
            issues.append(
                f"EXPECTED_HEAVY_BOND_WEAK:"
                f"{a+1}-{b+1}:{order:.3f}"
            )

    # Detect new strong heavy-atom bonds.
    for (a, b), order in wbo.items():
        if not (
            0 <= a < len(elements)
            and 0 <= b < len(elements)
        ):
            issues.append("WBO_ATOM_INDEX_INVALID")
            continue

        if (
            elements[a] != "H"
            and elements[b] != "H"
            and (a, b) not in expected
            and order >= 0.75
        ):
            issues.append(
                f"UNEXPECTED_HEAVY_BOND:"
                f"{a+1}-{b+1}:{order:.3f}"
            )

    # Hydrogen anchors inferred from the saved input.
    # Heavy-heavy reference bonds are never distance inferred.
    heavy = [
        i
        for i, symbol in enumerate(elements)
        if symbol != "H"
    ]

    for i, symbol in enumerate(elements):
        if symbol != "H":
            continue

        distances = np.linalg.norm(
            original[heavy] - original[i],
            axis=1,
        )

        closest = heavy[
            int(np.argmin(distances))
        ]

        d0 = float(np.min(distances))

        d1 = float(
            np.linalg.norm(
                optimized[i] - optimized[closest]
            )
        )

        if not 0.65 <= d0 <= 1.38:
            issues.append(
                f"INPUT_H_UNANCHORED:"
                f"{i+1}:{d0:.3f}"
            )

        if (
            not 0.65 <= d1 <= 1.45
            or wbo.get(
                bond_key(i, closest), 0.0
            ) < 0.20
        ):
            issues.append(
                f"H_BOND_CHANGED:"
                f"{i+1}-{closest+1}:{d1:.3f}"
            )

        for (a, b), order in wbo.items():
            if a != i and b != i:
                continue

            other = b if a == i else a

            if (
                other != closest
                and elements[other] != "H"
                and order >= 0.65
            ):
                issues.append(
                    f"POSSIBLE_H_TRANSFER:"
                    f"{i+1}:{closest+1}->{other+1}"
                )

    return len(expected)


def audit(
    task, folder, recovered=False,
    original_screen=None,
):
    pid = task["peptide_id"]

    variant = task.get(
        "candidate",
        task.get("variant", "main"),
    )

    input_path = ROOT / task["input_xyz"]
    output = folder / "xtbopt.xyz"

    issues = []

    result = {
        "peptide_id": pid,
        "variant": variant,
        "source": (
            "recovery" if recovered else "original"
        ),
        "gnn_split": task.get("gnn_split", ""),
        "input_xyz": task["input_xyz"],
        "output_dir": str(
            folder.relative_to(ROOT)
        ),
        "status": "REVIEW",
        "energy_Eh": None,
        "issue_count": None,
        "issues": "",
        "input_sha256": "",
        "optimized_sha256": "",
        "reference_family": "",
        "expected_heavy_bonds": 0,
        "checked_stereocenters": 0,
    }

    try:
        required = [
            "input.xyz",
            "xtbopt.xyz",
            "xtb_opt.out",
            "xtb_sp.out",
            "charges",
            "wbo",
            "_XTB_COMPLETE",
        ]

        for name in required:
            need(
                (folder / name).is_file(),
                f"Missing xTB file: {name}",
            )

        need(
            sha(input_path) == task["input_sha256"],
            "Input manifest checksum mismatch",
        )

        need(
            sha(folder / "input.xyz")
                == task["input_sha256"],
            "Archived xTB input mismatch",
        )

        if recovered:
            sdf = ROOT / task["reference_sdf"]

            need(
                sha(sdf)
                    == task["reference_sdf_sha256"],
                "Recovery reference checksum",
            )

            need(
                sha(folder / "reference.sdf")
                    == task["reference_sdf_sha256"],
                "Archived SDF checksum mismatch",
            )

            parent = ROOT / task[
                "parent_input_xyz"
            ]

            need(
                sha(parent)
                    == task["parent_input_sha256"],
                "Recovery parent checksum",
            )

            checksum_file = (
                folder / "output_sha256.txt"
            )

            for line in checksum_file.read_text().splitlines():
                checksum, name = line.split(
                    maxsplit=1
                )

                need(
                    sha(folder / name.lstrip("*"))
                        == checksum,
                    f"Output integrity: {name}",
                )

        elif original_screen is not None:
            need(
                sha(output)
                    == original_screen[
                        "optimized_sha256"
                    ],
                "Original optimized hash differs",
            )

        for filename, token in (
            (
                "xtb_opt.out",
                "GEOMETRY OPTIMIZATION CONVERGED",
            ),
            (
                "xtb_sp.out",
                "normal termination of xtb",
            ),
        ):
            need(
                token.lower()
                in (
                    folder / filename
                ).read_text().lower(),
                f"Missing xTB evidence: {token}",
            )

        result["input_sha256"] = sha(input_path)
        result["optimized_sha256"] = sha(output)

        elements, original = read_xyz(
            input_path
        )

        new_elements, optimized = read_xyz(
            output
        )

        need(
            elements == new_elements
            and len(elements) == int(task["natoms"]),
            "XYZ element sequence/count changed",
        )

        metadata = json.loads(
            (
                (ROOT / task.get("reference_input_xyz", task["input_xyz"])).parent / "metadata.json"
            ).read_text()
        )

        if recovered:
            ref = Chem.SDMolSupplier(
                str(sdf),
                removeHs=False,
            )[0]

            need(
                ref is not None,
                "Invalid recovery SDF",
            )

            reference = Chem.RemoveHs(ref)

            # RDKit AddHs preserves heavy-atom order.
            mapping = {
                i: i
                for i in range(
                    reference.GetNumAtoms()
                )
            }

            need(
                [
                    atom.GetSymbol()
                    for atom in ref.GetAtoms()
                ] == elements,
                "Recovery SDF atom order mismatch",
            )

            sdf_positions = np.array(
                ref.GetConformer().GetPositions()
            )

            need(
                np.max(
                    np.linalg.norm(
                        sdf_positions - original,
                        axis=1,
                    )
                ) < 0.005,
                "Recovery SDF/XYZ mismatch",
            )

            family = "ap_recovery"

            expected_cip = {
                int(k): v
                for k, v in metadata[
                    "expected_cip"
                ].items()
            }

        else:
            pdb_index, pdb_elements, pdb_names = (
                read_pdb(
                    (ROOT / task.get("reference_input_xyz", task["input_xyz"])).with_suffix(".pdb")
                )
            )

            need(
                pdb_elements == elements,
                "Input PDB/XYZ atom order mismatch",
            )

            (
                reference,
                overrides,
                positional,
                family,
            ) = globals()["reference"](
                task, metadata
            )

            mapping = mapped_heavy(
                reference,
                overrides,
                positional,
                pdb_index,
                elements,
                original,
                pdb_names,
                family,
                variant,
                task["sequence"],
            )

            expected_cip = {
                atom.GetIdx():
                    atom.GetProp("_CIPCode")
                for atom in reference.GetAtoms()
                if atom.HasProp("_CIPCode")
            }

        need(
            Chem.GetFormalCharge(reference)
                == int(task["charge"]),
            "Reference formal charge mismatch",
        )

        need(
            Counter(
                atom.GetSymbol()
                for atom in Chem.AddHs(
                    reference
                ).GetAtoms()
            ) == Counter(elements),
            "Reference elemental inventory mismatch",
        )

        result["reference_family"] = family

        before_cip = observed_cip(
            reference, mapping, original
        )

        after_cip = observed_cip(
            reference, mapping, optimized
        )

        for i, expected in expected_cip.items():
            if before_cip.get(i) != expected:
                issues.append(
                    f"INPUT_ABSOLUTE_CIP:{i}:"
                    f"{before_cip.get(i)}!={expected}"
                )

            if after_cip.get(i) != expected:
                issues.append(
                    f"OUTPUT_ABSOLUTE_CIP:{i}:"
                    f"{after_cip.get(i)}!={expected}"
                )

            neighbors = [
                n.GetIdx()
                for n in reference
                    .GetAtomWithIdx(i)
                    .GetNeighbors()
                if n.GetSymbol() != "H"
            ]

            if len(neighbors) in (3, 4):
                for label, coordinates in (
                    ("INPUT", original),
                    ("OUTPUT", optimized),
                ):
                    points = [
                        coordinates[mapping[j]]
                        for j in neighbors
                    ]

                    if len(points) == 3:
                        vectors = [
                            p - coordinates[
                                mapping[i]
                            ]
                            for p in points
                        ]
                    else:
                        vectors = [
                            p - points[3]
                            for p in points[:3]
                        ]

                    volume = float(
                        np.linalg.det(
                            np.stack(vectors)
                        )
                    )

                    if abs(volume) < 0.30:
                        issues.append(
                            f"{label}_STEREO_DEGENERATE:"
                            f"{i}:{volume:.3f}"
                        )

            else:
                issues.append(
                    f"STEREO_NEIGHBORS_UNSUPPORTED:"
                    f"{i}:{len(neighbors)}"
                )

        result["checked_stereocenters"] = (
            len(expected_cip)
        )

        wbo = read_wbo(
            folder / "wbo"
        )

        result["expected_heavy_bonds"] = (
            check_chemistry(
                reference,
                mapping,
                elements,
                original,
                optimized,
                wbo,
                issues,
            )
        )

        charges = [
            float(line.split()[0])
            for line in (
                folder / "charges"
            ).read_text().splitlines()
            if line.strip()
        ]

        if (
            len(charges) != len(elements)
            or abs(
                sum(charges)
                - int(task["charge"])
            ) > 0.05
        ):
            issues.append(
                "PARTIAL_CHARGE_SUM_OR_COUNT"
            )

        result["energy_Eh"] = read_energy(
            folder / "xtb_sp.out"
        )

        need(
            math.isfinite(
                result["energy_Eh"]
            ),
            "Nonfinite single-point energy",
        )

        result["status"] = (
            "CHEMISTRY_QC_PASS"
            if not issues
            else "CHEMISTRY_QC_REVIEW"
        )

    except Exception as exc:
        issues.append(
            f"AUDIT_ERROR:"
            f"{type(exc).__name__}:{exc}"
        )
        result["status"] = "AUDIT_ERROR"

    result["issues"] = ";".join(issues)
    result["issue_count"] = len(issues)

    return result


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--write",
        action="store_true",
        help="Write new immutable QC reports",
    )

    args = parser.parse_args()

    originals = verified_csv(
        MANIFEST, 36
    )

    recovery = verified_csv(
        REC_MANIFEST, 4
    )

    need(
        [
            int(r["task_id"])
            for r in originals
        ] == list(range(36)),
        "Original task ordering changed",
    )

    need(
        [
            int(r["task_id"])
            for r in recovery
        ] == list(range(4)),
        "Recovery task ordering changed",
    )

    screen_path = (
        ART / "exotic41_xtb_chemical_screen_v1.csv"
    )

    with screen_path.open(newline="") as f:
        screen = {
            (
                r["peptide_id"],
                r["variant"],
            ): r
            for r in csv.DictReader(f)
        }

    need(
        len(screen) == 36,
        "Original screen missing tasks",
    )

    original_results = []

    for task in originals:
        key = (
            task["peptide_id"],
            task["variant"],
        )

        out = (
            ORIGINAL
            / f"{key[0]}__{key[1]}"
        )

        result = audit(
            task,
            out,
            original_screen=screen[key],
        )

        original_results.append(result)

        print(
            "ORIGINAL",
            key,
            result["status"],
            result["issue_count"],
            result["issues"][:180],
            flush=True,
        )

    recovery_results = []

    for task in recovery:
        out = (
            RECOVERY
            / (
                f"{task['peptide_id']}__"
                f"{task['candidate']}"
            )
        )

        result = audit(
            task,
            out,
            recovered=True,
        )

        recovery_results.append(result)

        print(
            "RECOVERY",
            task["peptide_id"],
            task["candidate"],
            result["status"],
            result["energy_Eh"],
            result["issues"][:180],
            flush=True,
        )

    # Verify the pre-existing I3CA-GY OXT recovery.
    oxt_parent = next(
        (
            row for row in originals
            if row["peptide_id"] == "dbaasps_21386"
            and row["variant"] == "main"
        ),
        None,
    )

    need(
        oxt_parent is not None
        and oxt_parent["task_id"] == "17",
        "OXT parent task mismatch",
    )

    oxt_input = ROOT / (
        "data/qm/msa_free/exotic_i3ca6_oxt_repair_v1/"
        "dbaasps_21386/repaired_input.xyz"
    )

    oxt_folder = ROOT / (
        "data/qm/msa_free/xtb/"
        "exotic41_gfn2_alpb_water_24h_oxt_recovery_v1/"
        "dbaasps_21386__main"
    )

    repair_report = json.loads(
        (
            oxt_input.parent / "repair_report.json"
        ).read_text()
    )

    need(
        repair_report["peptide_id"] == "dbaasps_21386"
        and repair_report["repair_type"]
            == "C_TERMINAL_OXT_RECONSTRUCTION"
        and repair_report["source_sha256"]
            == oxt_parent["input_sha256"]
        and repair_report["repaired_xyz_sha256"]
            == sha(oxt_input)
        and repair_report["modified_atom_index_1based"]
            == 46,
        "OXT repair provenance mismatch",
    )

    need(
        sha(ROOT / oxt_parent["input_xyz"])
            == oxt_parent["input_sha256"],
        "Frozen OXT parent input changed",
    )

    # Independent QC: only OXT was reconstructed.
    mod("i3ca_oxt_repair").main()

    need(
        (oxt_folder / "_OPT_COMPLETE").is_file()
        and (oxt_folder / "_XTB_COMPLETE").is_file()
        and not (oxt_folder / "_XTB_FAILED").exists()
        and not (oxt_folder / "NOT_CONVERGED").exists(),
        "OXT recovery incomplete",
    )

    need(
        sha(oxt_folder / "input.xyz")
            == sha(oxt_input),
        "OXT archived input mismatch",
    )

    provenance = (
        oxt_folder / "provenance.txt"
    ).read_text()

    need(
        "source=I3CA_GY_OXT_REPAIR_V1" in provenance
        and "original_task=17" in provenance
        and "charge=-1" in provenance,
        "OXT provenance mismatch",
    )

    # Audit the repaired XYZ, but reconstruct the
    # chemical graph from the frozen original source.
    oxt_task = {
        **oxt_parent,
        "input_xyz": str(oxt_input.relative_to(ROOT)),
        "input_sha256": sha(oxt_input),
        "reference_input_xyz": oxt_parent["input_xyz"],
    }

    oxt_result = audit(oxt_task, oxt_folder)
    oxt_result["source"] = "oxt_recovery"

    recovery_results.append(oxt_result)

    print(
        "RECOVERY_OXT",
        oxt_result["peptide_id"],
        oxt_result["status"],
        oxt_result["energy_Eh"],
        oxt_result["issues"][:240],
        flush=True,
    )


    candidates={}

    for pid in REPLACED:
        valid = [
            r
            for r in recovery_results
            if r["peptide_id"] == pid
            and r["status"] == "CHEMISTRY_QC_PASS"
            and r["energy_Eh"] is not None
        ]

        candidates[pid] = (
            min(
                valid,
                key=lambda x: x["energy_Eh"],
            )
            if valid else None
        )

    selected = []

    for original_result, task in zip(
        original_results, originals
    ):
        pid = task["peptide_id"]

        if pid in REPLACED:
            chosen = candidates[pid]
        else:
            chosen = original_result

        if chosen is None:
            chosen = {
                **original_result,
                "status": "RECOVERY_NOT_VALIDATED",
                "issues": (
                    "No chemistry-QC-passing "
                    "recovery candidate"
                ),
                "issue_count": 1,
            }

        selected.append({
            **chosen,
            "task_id": task["task_id"],
            "gnn_split": task["gnn_split"],
            "selected_recovery": (
                chosen["source"] in ("recovery", "oxt_recovery")
            ),
            "feature_eligible": (
                chosen["status"]
                == "CHEMISTRY_QC_PASS"
            ),
        })

    counts = dict(
        Counter(
            r["status"] for r in selected
        )
    )

    all_pass = all(
        r["feature_eligible"]
        for r in selected
    )

    print("\n=== EXOTIC41 FINAL AUDIT ===")

    print(
        "original_tasks:",
        len(original_results),
    )

    print(
        "recovery_candidates:",
        len(recovery_results),
    )

    print(
        "selected_tasks:",
        len(selected),
    )

    print(
        "selected_status_counts:",
        counts,
    )

    print(
        "selected_recoveries:",
        [
            (
                pid,
                candidates[pid]["variant"]
                if candidates[pid]
                else None,
            )
            for pid in sorted(REPLACED)
        ],
    )

    print(
        "ALL_SELECTED_PASS:",
        all_pass,
    )

    print(
        "UNSPECIFIED_SOURCE_STEREOCHEMISTRY_"
        "REMAINS_UNCERTIFIED"
    )

    print(
        "NO_XTB_OR_SOURCE_FILES_MODIFIED"
    )

    if args.write:
        need(
            all(row["feature_eligible"] for row in selected),
            "Selected QC incomplete: refusing final report",
        )
        REPORT.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

        files = [
            REPORT.with_suffix(".csv"),
            REPORT.with_suffix(".json"),
            REPORT.with_suffix(".sha256"),
        ]

        need(
            not any(
                path.exists()
                for path in files
            ),
            "Report already exists: refusing overwrite",
        )

        fields = [
            "task_id",
            "peptide_id",
            "variant",
            "source",
            "gnn_split",
            "status",
            "feature_eligible",
            "selected_recovery",
            "energy_Eh",
            "input_xyz",
            "output_dir",
            "input_sha256",
            "optimized_sha256",
            "reference_family",
            "expected_heavy_bonds",
            "checked_stereocenters",
            "issue_count",
            "issues",
        ]

        with files[0].open(
            "x", newline=""
        ) as f:
            writer = csv.DictWriter(
                f,
                fieldnames=fields,
                extrasaction="ignore",
                lineterminator="\n",
            )

            writer.writeheader()
            writer.writerows(selected)

        report = {
            "version": "v1",
            "original_manifest_sha256": sha(MANIFEST),
            "recovery_manifest_sha256": sha(REC_MANIFEST),
            "first_screen_sha256": sha(screen_path),
            "counts": counts,
            "selected": selected,
            "original_audit": original_results,
            "recovery_audit": recovery_results,
            "limitations": [
                (
                    "Only declared stereocenters are "
                    "certified; unspecified source "
                    "stereochemistry remains unresolved."
                ),
                (
                    "xTB WBO thresholds are screening "
                    "heuristics, not proof of bond orders."
                ),
                (
                    "Selection is valid only for the "
                    "frozen manifests and verified outputs."
                ),
            ],
        }

        files[1].write_text(
            json.dumps(
                report,
                sort_keys=True,
                indent=2,
            ) + "\n"
        )

        files[2].write_text(
            "".join(
                f"{sha(path)}  {path.name}\n"
                for path in files[:2]
            )
        )

        print(
            "WRITTEN:",
            *[
                str(
                    path.relative_to(ROOT)
                )
                for path in files
            ],
            sep="\n  ",
        )


if __name__ == "__main__":
    main()
