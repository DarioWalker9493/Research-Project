#!/usr/bin/env python3

import csv
import math
import re
from pathlib import Path


# ============================================================
# Paths
# ============================================================

PROJECT_DIR = Path("/data/users/dwalker/Research-Project")

QM_DIR = PROJECT_DIR / "src/qm/xTB_DFT_test"

MANIFEST = QM_DIR / "benchmark_peptides.csv"

XTB_ROOT = QM_DIR / "xtb/gfn2_alpb_water"

OUTPUT = QM_DIR / "results/xtb_results.csv"


# ============================================================
# Constants
# ============================================================

# Conversion:
# 1 atomic unit of electric dipole moment = 2.541746 Debye
AU_TO_DEBYE = 2.541746


# ============================================================
# Helper functions
# ============================================================

def read_runtime(path):
    """
    Read key=value entries from runtime.txt.
    """

    values = {}

    for line in path.read_text().splitlines():
        line = line.strip()

        if not line or "=" not in line:
            continue

        key, value = line.split("=", 1)

        values[key.strip()] = value.strip()

    return values


def parse_xtb_output(path):
    """
    Extract global electronic properties from the final
    GFN2-xTB single-point output.

    Important:
    xTB prints molecular dipole x/y/z components in atomic
    units, while the final total magnitude is reported in Debye.
    """

    text = path.read_text(errors="replace")

    # --------------------------------------------------------
    # Total energy
    # --------------------------------------------------------

    energies = re.findall(
        r"TOTAL ENERGY\s+"
        r"([+-]?\d+(?:\.\d+)?)\s+Eh",
        text,
    )

    energy = (
        float(energies[-1])
        if energies
        else None
    )

    # --------------------------------------------------------
    # HOMO-LUMO gap
    # --------------------------------------------------------

    gaps = re.findall(
        r"HOMO-LUMO GAP\s+"
        r"([+-]?\d+(?:\.\d+)?)\s+eV",
        text,
    )

    homo_lumo_gap = (
        float(gaps[-1])
        if gaps
        else None
    )

    # --------------------------------------------------------
    # Molecular dipole
    #
    # Example:
    #
    # molecular dipole:
    #                  x           y           z       tot (Debye)
    # q only:        3.422       2.027       6.175
    #   full:        3.539       3.012       6.430      20.166
    #
    # x/y/z are atomic units.
    # Total is Debye.
    # --------------------------------------------------------

    dipole_match = re.search(
        r"molecular dipole:"
        r".*?"
        r"^\s*full:\s+"
        r"([+-]?\d+(?:\.\d+)?)\s+"
        r"([+-]?\d+(?:\.\d+)?)\s+"
        r"([+-]?\d+(?:\.\d+)?)\s+"
        r"([+-]?\d+(?:\.\d+)?)\s*$",
        text,
        flags=re.MULTILINE | re.DOTALL,
    )

    if dipole_match:

        dipole_x_au = float(
            dipole_match.group(1)
        )

        dipole_y_au = float(
            dipole_match.group(2)
        )

        dipole_z_au = float(
            dipole_match.group(3)
        )

        dipole_D = float(
            dipole_match.group(4)
        )

        # Convert vector components to Debye as well.
        dipole_x_D = (
            dipole_x_au * AU_TO_DEBYE
        )

        dipole_y_D = (
            dipole_y_au * AU_TO_DEBYE
        )

        dipole_z_D = (
            dipole_z_au * AU_TO_DEBYE
        )

        # Independent calculation of the magnitude.
        dipole_from_components_D = (
            math.sqrt(
                dipole_x_au**2
                + dipole_y_au**2
                + dipole_z_au**2
            )
            * AU_TO_DEBYE
        )

    else:

        dipole_x_au = None
        dipole_y_au = None
        dipole_z_au = None

        dipole_x_D = None
        dipole_y_D = None
        dipole_z_D = None

        dipole_D = None
        dipole_from_components_D = None

    # --------------------------------------------------------
    # Normal termination
    # --------------------------------------------------------

    normal_termination = (
        "normal termination of xtb"
        in text.lower()
    )

    return {
        "energy_Eh":
            energy,

        "homo_lumo_gap_eV":
            homo_lumo_gap,

        "dipole_x_au":
            dipole_x_au,

        "dipole_y_au":
            dipole_y_au,

        "dipole_z_au":
            dipole_z_au,

        "dipole_x_D":
            dipole_x_D,

        "dipole_y_D":
            dipole_y_D,

        "dipole_z_D":
            dipole_z_D,

        "dipole_D":
            dipole_D,

        "dipole_from_components_D":
            dipole_from_components_D,

        "normal_termination":
            normal_termination,
    }


def read_atom_count(xyz_file):
    """
    The first line of an XYZ file contains the number of atoms.
    """

    if not xyz_file.exists():
        return None

    with xyz_file.open() as handle:
        first_line = handle.readline().strip()

    try:
        return int(first_line)

    except ValueError:
        return None


def safe_float(value):
    """
    Convert a string to float.
    """

    if value is None:
        return None

    try:
        return float(value)

    except ValueError:
        return None


# ============================================================
# Main
# ============================================================

def main():

    OUTPUT.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    if not MANIFEST.exists():
        raise FileNotFoundError(
            f"Manifest not found: {MANIFEST}"
        )

    # --------------------------------------------------------
    # Read benchmark manifest
    # --------------------------------------------------------

    with MANIFEST.open(
        newline=""
    ) as handle:

        manifest = list(
            csv.DictReader(handle)
        )

    results = []

    print()
    print("=" * 70)
    print("Collecting GFN2-xTB results")
    print("=" * 70)

    print(
        f"Manifest:   {MANIFEST}"
    )

    print(
        f"xTB root:   {XTB_ROOT}"
    )

    print(
        f"Peptides:   {len(manifest)}"
    )

    print()

    # --------------------------------------------------------
    # Process every peptide
    # --------------------------------------------------------

    for peptide in manifest:

        peptide_id = (
            peptide["id"].strip()
        )

        sequence = (
            peptide["sequence"].strip()
        )

        run_dir = (
            XTB_ROOT / peptide_id
        )

        runtime_file = (
            run_dir / "runtime.txt"
        )

        sp_file = (
            run_dir / "xtb_sp.out"
        )

        opt_xyz = (
            run_dir / "xtbopt.xyz"
        )

        complete_marker = (
            run_dir / "_COMPLETE"
        )

        print("-" * 70)

        print(
            f"ID:       {peptide_id}"
        )

        print(
            f"Sequence: {sequence}"
        )

        # ----------------------------------------------------
        # Check calculation completeness
        # ----------------------------------------------------

        missing = []

        required_files = [
            runtime_file,
            sp_file,
            opt_xyz,
            complete_marker,
        ]

        for required_file in required_files:

            if not required_file.exists():

                missing.append(
                    str(required_file)
                )

        if missing:

            print("INCOMPLETE")

            for item in missing:

                print(
                    f"  Missing: {item}"
                )

            print()

            continue

        # ----------------------------------------------------
        # Runtime information
        # ----------------------------------------------------

        runtime = read_runtime(
            runtime_file
        )

        # ----------------------------------------------------
        # Electronic properties
        # ----------------------------------------------------

        electronic = parse_xtb_output(
            sp_file
        )

        # ----------------------------------------------------
        # Atom count
        # ----------------------------------------------------

        atom_count = read_atom_count(
            opt_xyz
        )

        # ----------------------------------------------------
        # Assemble result
        # ----------------------------------------------------

        row = {

            "id":
                peptide_id,

            "sequence":
                sequence,

            "length":
                int(
                    peptide["length"]
                ),

            "charge":
                int(
                    peptide[
                        "nominal_charge"
                    ]
                ),

            "panel":
                peptide["panel"].strip(),

            "atoms":
                atom_count,

            "optimization_seconds":
                safe_float(
                    runtime.get(
                        "optimization_seconds"
                    )
                ),

            "singlepoint_seconds":
                safe_float(
                    runtime.get(
                        "singlepoint_seconds"
                    )
                ),

            "total_seconds":
                safe_float(
                    runtime.get(
                        "total_seconds"
                    )
                ),

            **electronic,
        }

        results.append(row)

        # ----------------------------------------------------
        # Console summary
        # ----------------------------------------------------

        print(
            f"Atoms:             "
            f"{row['atoms']}"
        )

        print(
            f"Opt time:          "
            f"{row['optimization_seconds']} s"
        )

        print(
            f"SP time:           "
            f"{row['singlepoint_seconds']} s"
        )

        print(
            f"Energy:            "
            f"{row['energy_Eh']} Eh"
        )

        print(
            f"HOMO-LUMO gap:     "
            f"{row['homo_lumo_gap_eV']} eV"
        )

        print(
            f"Dipole magnitude:  "
            f"{row['dipole_D']} D"
        )

        print(
            f"Dipole check:      "
            f"{row['dipole_from_components_D']} D"
        )

        print(
            f"xTB terminated:    "
            f"{row['normal_termination']}"
        )

        # ----------------------------------------------------
        # Dipole consistency check
        # ----------------------------------------------------

        if (
            row["dipole_D"] is not None
            and
            row[
                "dipole_from_components_D"
            ] is not None
        ):

            difference = abs(
                row["dipole_D"]
                -
                row[
                    "dipole_from_components_D"
                ]
            )

            if difference > 0.05:

                print(
                    "WARNING: dipole magnitude "
                    "does not match components."
                )

                print(
                    f"Difference: "
                    f"{difference:.4f} D"
                )

        print()

    # ========================================================
    # CSV columns
    # ========================================================

    fields = [
        "id",
        "sequence",
        "length",
        "charge",
        "panel",
        "atoms",
        "optimization_seconds",
        "singlepoint_seconds",
        "total_seconds",
        "energy_Eh",
        "homo_lumo_gap_eV",
        "dipole_x_au",
        "dipole_y_au",
        "dipole_z_au",
        "dipole_x_D",
        "dipole_y_D",
        "dipole_z_D",
        "dipole_D",
        "dipole_from_components_D",
        "normal_termination",
    ]

    # ========================================================
    # Write CSV
    # ========================================================

    with OUTPUT.open(
        "w",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
        )

        writer.writeheader()

        writer.writerows(
            results
        )

    # ========================================================
    # Validation summary
    # ========================================================

    failed_termination = [
        row["id"]
        for row in results
        if not row[
            "normal_termination"
        ]
    ]

    missing_dipoles = [
        row["id"]
        for row in results
        if row["dipole_D"] is None
    ]

    # ========================================================
    # Final summary
    # ========================================================

    print("=" * 70)
    print("Collection complete")
    print("=" * 70)

    print(
        f"Results collected: "
        f"{len(results)}/{len(manifest)}"
    )

    print(
        f"Output:"
    )

    print(
        f"  {OUTPUT}"
    )

    if failed_termination:

        print()
        print(
            "WARNING: calculations without "
            "normal xTB termination:"
        )

        for peptide_id in failed_termination:

            print(
                f"  {peptide_id}"
            )

    if missing_dipoles:

        print()
        print(
            "WARNING: calculations without "
            "parsed molecular dipole:"
        )

        for peptide_id in missing_dipoles:

            print(
                f"  {peptide_id}"
            )

    if (
        not failed_termination
        and
        not missing_dipoles
    ):

        print()
        print(
            "All xTB calculations passed "
            "basic validation."
        )

    print()


if __name__ == "__main__":
    main()