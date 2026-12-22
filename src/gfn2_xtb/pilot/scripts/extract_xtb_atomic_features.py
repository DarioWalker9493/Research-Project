#!/usr/bin/env python3

import csv
import math
from pathlib import Path


# ============================================================
# Paths
# ============================================================

PROJECT_DIR = Path("/data/users/dwalker/Research-Project")

QM_DIR = PROJECT_DIR / "src/qm/xTB_DFT_test"

MANIFEST = QM_DIR / "benchmark_peptides.csv"

PREPARED_ROOT = QM_DIR / "prepared"

XTB_ROOT = QM_DIR / "xtb/gfn2_alpb_water"

RESULTS_DIR = QM_DIR / "results"

ATOMIC_OUTPUT = RESULTS_DIR / "xtb_atomic_charges.csv"
WBO_OUTPUT = RESULTS_DIR / "xtb_wbo_edges.csv"
VALIDATION_OUTPUT = RESULTS_DIR / "xtb_atomic_validation.csv"


# ============================================================
# XYZ parser
# ============================================================

def read_xyz(path):
    """
    Read optimized xTB XYZ structure.

    Returns one dictionary per atom with:
        atom_index (1-based)
        element
        x, y, z in Angstrom
    """

    lines = path.read_text().splitlines()

    if len(lines) < 2:
        raise RuntimeError(
            f"Invalid XYZ file: {path}"
        )

    try:
        expected_atoms = int(
            lines[0].strip()
        )

    except ValueError as exc:
        raise RuntimeError(
            f"Invalid atom count in XYZ: {path}"
        ) from exc

    atoms = []

    for atom_index, line in enumerate(
        lines[2:2 + expected_atoms],
        start=1,
    ):
        parts = line.split()

        if len(parts) < 4:
            raise RuntimeError(
                f"Invalid XYZ line in {path}: {line}"
            )

        atoms.append(
            {
                "atom_index": atom_index,
                "element": parts[0],
                "x": float(parts[1]),
                "y": float(parts[2]),
                "z": float(parts[3]),
            }
        )

    if len(atoms) != expected_atoms:
        raise RuntimeError(
            f"{path}: expected {expected_atoms} atoms, "
            f"found {len(atoms)}"
        )

    return atoms


# ============================================================
# PDB parser
# ============================================================

def read_pdb_atoms(path):
    """
    Read atom metadata from prepared PDB.

    The prepared PDB and xTB XYZ originate from the same
    PDBFixer topology, so their atom order should correspond.
    """

    atoms = []

    for line in path.read_text().splitlines():

        if not (
            line.startswith("ATOM")
            or line.startswith("HETATM")
        ):
            continue

        atom_name = line[12:16].strip()
        residue_name = line[17:20].strip()
        chain_id = line[21:22].strip()
        residue_number = line[22:26].strip()

        element = line[76:78].strip()

        # Fallback if the PDB element field is empty.
        if not element:

            letters = "".join(
                character
                for character in atom_name
                if character.isalpha()
            )

            if letters:
                element = letters[0]

        atoms.append(
            {
                "atom_index": len(atoms) + 1,
                "atom_name": atom_name,
                "residue_name": residue_name,
                "chain_id": chain_id,
                "residue_number": residue_number,
                "pdb_element": element,
            }
        )

    return atoms


# ============================================================
# xTB charges
# ============================================================

def read_charges(path):
    """
    xTB 'charges' file:
    exactly one partial charge per atom.
    """

    charges = []

    for line in path.read_text().splitlines():

        line = line.strip()

        if not line:
            continue

        charges.append(
            float(line)
        )

    return charges


# ============================================================
# Wiberg bond orders
# ============================================================

def read_wbo(path):
    """
    xTB WBO format:

        atom_i   atom_j   bond_order

    Atom indices are 1-based.
    """

    edges = []

    for line_number, line in enumerate(
        path.read_text().splitlines(),
        start=1,
    ):

        line = line.strip()

        if not line:
            continue

        parts = line.split()

        if len(parts) < 3:
            raise RuntimeError(
                f"Invalid WBO line {line_number} "
                f"in {path}: {line}"
            )

        atom_i = int(parts[0])
        atom_j = int(parts[1])
        wbo = float(parts[2])

        edges.append(
            {
                "atom_i": atom_i,
                "atom_j": atom_j,
                "wbo": wbo,
            }
        )

    return edges


# ============================================================
# Geometry
# ============================================================

def distance(atom_a, atom_b):
    """
    Euclidean distance in Angstrom.
    """

    dx = atom_a["x"] - atom_b["x"]
    dy = atom_a["y"] - atom_b["y"]
    dz = atom_a["z"] - atom_b["z"]

    return math.sqrt(
        dx * dx
        + dy * dy
        + dz * dz
    )


# ============================================================
# Main
# ============================================================

def main():

    RESULTS_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    # --------------------------------------------------------
    # Manifest
    # --------------------------------------------------------

    with MANIFEST.open(
        newline=""
    ) as handle:

        peptides = list(
            csv.DictReader(handle)
        )

    atomic_rows = []
    edge_rows = []
    validation_rows = []

    print()
    print("=" * 72)
    print("Extracting xTB atomic features")
    print("=" * 72)
    print(f"Peptides: {len(peptides)}")
    print()

    # ========================================================
    # Process peptides
    # ========================================================

    for peptide in peptides:

        peptide_id = peptide["id"].strip()
        sequence = peptide["sequence"].strip()

        formal_charge = int(
            peptide["nominal_charge"]
        )

        run_dir = (
            XTB_ROOT / peptide_id
        )

        prepared_dir = (
            PREPARED_ROOT / peptide_id
        )

        xyz_file = (
            run_dir / "xtbopt.xyz"
        )

        charges_file = (
            run_dir / "charges"
        )

        wbo_file = (
            run_dir / "wbo"
        )

        complete_file = (
            run_dir / "_COMPLETE"
        )

        pdb_file = (
            prepared_dir
            / f"{peptide_id}_pH7.4.pdb"
        )

        print("-" * 72)
        print(f"ID:       {peptide_id}")
        print(f"Sequence: {sequence}")
        print(f"Charge:   {formal_charge:+d}")

        # ----------------------------------------------------
        # Required files
        # ----------------------------------------------------

        required_files = [
            xyz_file,
            charges_file,
            wbo_file,
            complete_file,
            pdb_file,
        ]

        missing = [
            path
            for path in required_files
            if not path.exists()
        ]

        if missing:

            print("FAILED: missing files")

            for path in missing:
                print(f"  {path}")

            raise SystemExit(1)

        # ----------------------------------------------------
        # Read data
        # ----------------------------------------------------

        xyz_atoms = read_xyz(
            xyz_file
        )

        pdb_atoms = read_pdb_atoms(
            pdb_file
        )

        charges = read_charges(
            charges_file
        )

        edges = read_wbo(
            wbo_file
        )

        n_xyz = len(xyz_atoms)
        n_pdb = len(pdb_atoms)
        n_charges = len(charges)

        # ----------------------------------------------------
        # Atom-count validation
        # ----------------------------------------------------

        if not (
            n_xyz
            == n_pdb
            == n_charges
        ):
            raise RuntimeError(
                f"{peptide_id}: atom count mismatch: "
                f"XYZ={n_xyz}, "
                f"PDB={n_pdb}, "
                f"charges={n_charges}"
            )

        # ----------------------------------------------------
        # Element-order validation
        # ----------------------------------------------------

        element_mismatches = []

        for xyz_atom, pdb_atom in zip(
            xyz_atoms,
            pdb_atoms,
        ):

            xyz_element = (
                xyz_atom["element"].upper()
            )

            pdb_element = (
                pdb_atom["pdb_element"].upper()
            )

            if (
                pdb_element
                and
                xyz_element != pdb_element
            ):

                element_mismatches.append(
                    (
                        xyz_atom["atom_index"],
                        xyz_element,
                        pdb_element,
                    )
                )

        if element_mismatches:

            print(
                "WARNING: element-order mismatches:"
            )

            for mismatch in element_mismatches[:10]:

                print(
                    f"  atom {mismatch[0]}: "
                    f"XYZ={mismatch[1]} "
                    f"PDB={mismatch[2]}"
                )

            raise RuntimeError(
                f"{peptide_id}: XYZ/PDB atom ordering "
                f"does not match."
            )

        # ----------------------------------------------------
        # Charge validation
        # ----------------------------------------------------

        charge_sum = sum(
            charges
        )

        charge_error = (
            charge_sum
            - formal_charge
        )

        charge_ok = (
            abs(charge_error) < 1e-3
        )

        # ----------------------------------------------------
        # Atomic node features
        # ----------------------------------------------------

        for (
            xyz_atom,
            pdb_atom,
            partial_charge,
        ) in zip(
            xyz_atoms,
            pdb_atoms,
            charges,
        ):

            atomic_rows.append(
                {
                    "peptide_id":
                        peptide_id,

                    "sequence":
                        sequence,

                    "peptide_length":
                        int(peptide["length"]),

                    "formal_charge":
                        formal_charge,

                    "atom_index":
                        xyz_atom["atom_index"],

                    "element":
                        xyz_atom["element"],

                    "atom_name":
                        pdb_atom["atom_name"],

                    "residue_name":
                        pdb_atom["residue_name"],

                    "residue_number":
                        pdb_atom["residue_number"],

                    "chain_id":
                        pdb_atom["chain_id"],

                    "x_angstrom":
                        xyz_atom["x"],

                    "y_angstrom":
                        xyz_atom["y"],

                    "z_angstrom":
                        xyz_atom["z"],

                    "xtb_partial_charge":
                        partial_charge,
                }
            )

        # ----------------------------------------------------
        # WBO edge features
        # ----------------------------------------------------

        for edge in edges:

            atom_i_index = edge["atom_i"]
            atom_j_index = edge["atom_j"]

            # Validate 1-based xTB indices.
            if not (
                1 <= atom_i_index <= n_xyz
                and
                1 <= atom_j_index <= n_xyz
            ):

                raise RuntimeError(
                    f"{peptide_id}: invalid WBO edge "
                    f"{atom_i_index}-{atom_j_index}"
                )

            atom_i = xyz_atoms[
                atom_i_index - 1
            ]

            atom_j = xyz_atoms[
                atom_j_index - 1
            ]

            pdb_i = pdb_atoms[
                atom_i_index - 1
            ]

            pdb_j = pdb_atoms[
                atom_j_index - 1
            ]

            bond_distance = distance(
                atom_i,
                atom_j,
            )

            same_residue = (
                pdb_i["residue_number"]
                ==
                pdb_j["residue_number"]
                and
                pdb_i["chain_id"]
                ==
                pdb_j["chain_id"]
            )

            edge_rows.append(
                {
                    "peptide_id":
                        peptide_id,

                    "sequence":
                        sequence,

                    "atom_i":
                        atom_i_index,

                    "atom_j":
                        atom_j_index,

                    "element_i":
                        atom_i["element"],

                    "element_j":
                        atom_j["element"],

                    "atom_name_i":
                        pdb_i["atom_name"],

                    "atom_name_j":
                        pdb_j["atom_name"],

                    "residue_name_i":
                        pdb_i["residue_name"],

                    "residue_name_j":
                        pdb_j["residue_name"],

                    "residue_number_i":
                        pdb_i["residue_number"],

                    "residue_number_j":
                        pdb_j["residue_number"],

                    "same_residue":
                        same_residue,

                    "distance_angstrom":
                        bond_distance,

                    "wiberg_bond_order":
                        edge["wbo"],
                }
            )

        # ----------------------------------------------------
        # Validation row
        # ----------------------------------------------------

        validation_rows.append(
            {
                "peptide_id":
                    peptide_id,

                "sequence":
                    sequence,

                "formal_charge":
                    formal_charge,

                "n_atoms":
                    n_xyz,

                "n_hydrogens":
                    sum(
                        atom["element"].upper()
                        == "H"
                        for atom in xyz_atoms
                    ),

                "n_wbo_edges":
                    len(edges),

                "sum_xtb_partial_charges":
                    charge_sum,

                "charge_error":
                    charge_error,

                "charge_validation":
                    charge_ok,
            }
        )

        print(
            f"Atoms:              {n_xyz}"
        )

        print(
            f"WBO edges:          {len(edges)}"
        )

        print(
            f"Σ xTB charges:      {charge_sum:.8f}"
        )

        print(
            f"Expected charge:    {formal_charge:+d}"
        )

        print(
            f"Charge difference:  {charge_error:+.3e}"
        )

        print(
            f"Charge validation:  {charge_ok}"
        )

        print()

    # ========================================================
    # Write atomic feature table
    # ========================================================

    atomic_fields = [
        "peptide_id",
        "sequence",
        "peptide_length",
        "formal_charge",
        "atom_index",
        "element",
        "atom_name",
        "residue_name",
        "residue_number",
        "chain_id",
        "x_angstrom",
        "y_angstrom",
        "z_angstrom",
        "xtb_partial_charge",
    ]

    with ATOMIC_OUTPUT.open(
        "w",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=atomic_fields,
        )

        writer.writeheader()
        writer.writerows(
            atomic_rows
        )

    # ========================================================
    # Write WBO edge table
    # ========================================================

    edge_fields = [
        "peptide_id",
        "sequence",
        "atom_i",
        "atom_j",
        "element_i",
        "element_j",
        "atom_name_i",
        "atom_name_j",
        "residue_name_i",
        "residue_name_j",
        "residue_number_i",
        "residue_number_j",
        "same_residue",
        "distance_angstrom",
        "wiberg_bond_order",
    ]

    with WBO_OUTPUT.open(
        "w",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=edge_fields,
        )

        writer.writeheader()
        writer.writerows(
            edge_rows
        )

    # ========================================================
    # Write validation table
    # ========================================================

    validation_fields = [
        "peptide_id",
        "sequence",
        "formal_charge",
        "n_atoms",
        "n_hydrogens",
        "n_wbo_edges",
        "sum_xtb_partial_charges",
        "charge_error",
        "charge_validation",
    ]

    with VALIDATION_OUTPUT.open(
        "w",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=validation_fields,
        )

        writer.writeheader()
        writer.writerows(
            validation_rows
        )

    # ========================================================
    # Final summary
    # ========================================================

    print("=" * 72)
    print("Extraction complete")
    print("=" * 72)

    print(
        f"Peptides:       {len(peptides)}"
    )

    print(
        f"Atomic nodes:   {len(atomic_rows)}"
    )

    print(
        f"WBO edges:      {len(edge_rows)}"
    )

    print()

    print("Atomic features:")
    print(
        f"  {ATOMIC_OUTPUT}"
    )

    print()

    print("WBO edges:")
    print(
        f"  {WBO_OUTPUT}"
    )

    print()

    print("Validation:")
    print(
        f"  {VALIDATION_OUTPUT}"
    )

    failed_charge_validation = [
        row["peptide_id"]
        for row in validation_rows
        if not row["charge_validation"]
    ]

    if failed_charge_validation:

        print()
        print(
            "WARNING: partial-charge sums "
            "failed validation:"
        )

        for peptide_id in (
            failed_charge_validation
        ):
            print(
                f"  {peptide_id}"
            )

        raise SystemExit(1)

    print()
    print(
        "All atomic xTB features passed "
        "basic validation."
    )


if __name__ == "__main__":
    main()