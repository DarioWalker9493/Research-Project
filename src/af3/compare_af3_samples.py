#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, Superimposer


def load_ca_atoms(cif_path: Path):
    """Load C-alpha atoms indexed by chain and residue."""
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(
        cif_path.stem,
        str(cif_path),
    )

    model = next(structure.get_models())

    atoms = {}

    for chain in model:
        for residue in chain:
            # Skip non-standard/hetero residues.
            if residue.id[0] != " ":
                continue

            if "CA" not in residue:
                continue

            key = (
                chain.id,
                residue.id[1],
                residue.id[2],
            )

            atoms[key] = residue["CA"]

    return atoms


def calculate_rmsd(atoms_a, atoms_b):
    """Calculate C-alpha RMSD after optimal superposition."""
    common = sorted(
        set(atoms_a) & set(atoms_b)
    )

    if len(common) < 3:
        raise ValueError(
            "Fewer than 3 matching C-alpha atoms."
        )

    fixed = [
        atoms_a[key]
        for key in common
    ]

    moving = [
        atoms_b[key]
        for key in common
    ]

    superimposer = Superimposer()
    superimposer.set_atoms(
        fixed,
        moving,
    )

    return float(superimposer.rms), len(common)


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Compare AlphaFold 3 diffusion samples "
            "using pairwise C-alpha RMSD."
        )
    )

    parser.add_argument(
        "af3_output_dir",
        type=Path,
        help=(
            "AlphaFold 3 output directory containing "
            "seed-*_sample-* directories."
        ),
    )

    parser.add_argument(
        "--output-csv",
        type=Path,
        default=None,
        help="Optional path for RMSD matrix CSV.",
    )

    args = parser.parse_args()

    sample_files = sorted(
        args.af3_output_dir.glob(
            "seed-*_sample-*/model.cif"
        )
    )

    if len(sample_files) < 2:
        raise RuntimeError(
            "Fewer than two AF3 sample structures found."
        )

    labels = [
        path.parent.name
        for path in sample_files
    ]

    print(
        f"Found {len(sample_files)} AF3 samples."
    )

    structures = {}

    for label, path in zip(
        labels,
        sample_files,
    ):
        atoms = load_ca_atoms(path)

        structures[label] = atoms

        print(
            f"{label}: "
            f"{len(atoms)} C-alpha atoms"
        )

    n = len(labels)

    matrix = np.zeros(
        (n, n),
        dtype=float,
    )

    print()
    print("Pairwise C-alpha RMSD")
    print("---------------------")

    for i in range(n):
        for j in range(i + 1, n):
            rmsd, matched = calculate_rmsd(
                structures[labels[i]],
                structures[labels[j]],
            )

            matrix[i, j] = rmsd
            matrix[j, i] = rmsd

            print(
                f"{labels[i]} vs {labels[j]}: "
                f"{rmsd:.3f} A "
                f"({matched} residues)"
            )

    print()
    print("RMSD matrix (A)")
    print("---------------")

    header = (
        f"{'sample':<20}"
        + "".join(
            f"{label:<20}"
            for label in labels
        )
    )

    print(header)

    for i, label in enumerate(labels):
        row = (
            f"{label:<20}"
            + "".join(
                f"{matrix[i, j]:<20.3f}"
                for j in range(n)
            )
        )

        print(row)

    upper_triangle = matrix[
        np.triu_indices(
            n,
            k=1,
        )
    ]

    print()
    print(
        "Mean pairwise RMSD: "
        f"{upper_triangle.mean():.3f} A"
    )
    print(
        "Minimum pairwise RMSD: "
        f"{upper_triangle.min():.3f} A"
    )
    print(
        "Maximum pairwise RMSD: "
        f"{upper_triangle.max():.3f} A"
    )

    if args.output_csv is not None:
        args.output_csv.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

        with args.output_csv.open(
            "w",
            newline="",
        ) as handle:
            writer = csv.writer(handle)

            writer.writerow(
                ["sample"] + labels
            )

            for i, label in enumerate(labels):
                writer.writerow(
                    [label]
                    + [
                        f"{matrix[i, j]:.6f}"
                        for j in range(n)
                    ]
                )

        print()
        print(
            f"Saved: {args.output_csv}"
        )


if __name__ == "__main__":
    main()
