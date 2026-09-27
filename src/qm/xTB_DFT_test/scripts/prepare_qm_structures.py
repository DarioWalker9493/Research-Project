#!/usr/bin/env python3

import csv
from pathlib import Path

from pdbfixer import PDBFixer
from openmm.app import PDBFile
from openmm import unit


PROJECT_DIR = Path("/data/users/dwalker/Research-Project")
QM_DIR = PROJECT_DIR / "src/qm/xTB_DFT_test"

MANIFEST = QM_DIR / "benchmark_peptides.csv"
STRUCTURE_DIR = QM_DIR / "structures"
OUTPUT_ROOT = QM_DIR / "prepared"

PH = 7.4


def write_xyz(topology, positions, output_file, comment):
    atoms = list(topology.atoms())

    if len(atoms) != len(positions):
        raise RuntimeError(
            f"Atom/coordinate mismatch: "
            f"{len(atoms)} atoms vs {len(positions)} positions"
        )

    coords = positions.value_in_unit(unit.angstrom)

    with output_file.open("w") as handle:
        handle.write(f"{len(atoms)}\n")
        handle.write(f"{comment}\n")

        for atom, pos in zip(atoms, coords):
            if atom.element is None:
                raise RuntimeError(
                    f"Atom {atom.name} has no recognized element."
                )

            element = atom.element.symbol

            handle.write(
                f"{element:<3s}"
                f"{pos.x:16.8f}"
                f"{pos.y:16.8f}"
                f"{pos.z:16.8f}\n"
            )


def count_hydrogens(topology):
    return sum(
        1
        for atom in topology.atoms()
        if atom.element is not None
        and atom.element.symbol == "H"
    )


def count_atoms(topology):
    return sum(1 for _ in topology.atoms())


def prepare_peptide(peptide_id, sequence, length, charge):
    cif_file = STRUCTURE_DIR / f"{peptide_id}_model.cif"
    outdir = OUTPUT_ROOT / peptide_id

    outdir.mkdir(parents=True, exist_ok=True)

    pdb_file = outdir / f"{peptide_id}_pH7.4.pdb"
    xyz_file = outdir / f"{peptide_id}_pH7.4.xyz"
    charge_file = outdir / "charge.txt"
    metadata_file = outdir / "metadata.txt"

    print("=" * 70)
    print(f"Preparing: {peptide_id}")
    print(f"Sequence:  {sequence}")
    print(f"Length:    {length}")
    print(f"Charge:    {charge:+d}")
    print(f"Input:     {cif_file}")

    if not cif_file.exists():
        raise FileNotFoundError(
            f"Missing AF3 structure: {cif_file}"
        )

    # --------------------------------------------------------
    # Load AF3 PDBx/mmCIF structure.
    # --------------------------------------------------------

    fixer = PDBFixer(filename=str(cif_file))

    # We do NOT want PDBFixer to invent missing residues.
    # AF3 already generated the full peptide sequence.
    fixer.findMissingResidues()
    fixer.missingResidues = {}

    # Fail rather than silently changing unusual residues.
    fixer.findNonstandardResidues()

    if fixer.nonstandardResidues:
        residues = [
            f"{res.name}:{replacement}"
            for res, replacement in fixer.nonstandardResidues
        ]

        raise RuntimeError(
            f"{peptide_id}: nonstandard residues detected: "
            + ", ".join(residues)
        )

    # Remove any heterogens/waters.
    fixer.removeHeterogens(False)

    # Add missing heavy atoms including appropriate terminal atoms.
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    # Add explicit hydrogens using protonation states appropriate
    # for approximately physiological pH.
    fixer.addMissingHydrogens(PH)

    # --------------------------------------------------------
    # Basic validation.
    # --------------------------------------------------------

    total_atoms = count_atoms(fixer.topology)
    hydrogen_atoms = count_hydrogens(fixer.topology)

    if hydrogen_atoms == 0:
        raise RuntimeError(
            f"{peptide_id}: no explicit hydrogens were generated."
        )

    # --------------------------------------------------------
    # Write PDB.
    # --------------------------------------------------------

    with pdb_file.open("w") as handle:
        PDBFile.writeFile(
            fixer.topology,
            fixer.positions,
            handle,
            keepIds=True,
        )

    # --------------------------------------------------------
    # Write explicit all-atom XYZ directly from OpenMM.
    #
    # This avoids the previous OpenBabel problem where implicit
    # hydrogens disappeared during PDB -> XYZ conversion.
    # --------------------------------------------------------

    write_xyz(
        fixer.topology,
        fixer.positions,
        xyz_file,
        comment=(
            f"{peptide_id} sequence={sequence} "
            f"charge={charge:+d} pH={PH}"
        ),
    )

    # Store explicit charge separately for xTB/ORCA submission.
    charge_file.write_text(f"{charge}\n")

    metadata_file.write_text(
        "\n".join(
            [
                f"id={peptide_id}",
                f"sequence={sequence}",
                f"length={length}",
                f"nominal_charge={charge}",
                f"pH={PH}",
                f"total_atoms={total_atoms}",
                f"hydrogen_atoms={hydrogen_atoms}",
                f"source={cif_file}",
            ]
        )
        + "\n"
    )

    print(f"Total atoms:     {total_atoms}")
    print(f"Hydrogen atoms:  {hydrogen_atoms}")
    print(f"PDB:             {pdb_file}")
    print(f"XYZ:             {xyz_file}")
    print("OK")
    print()


def main():
    if not MANIFEST.exists():
        raise FileNotFoundError(
            f"Manifest not found: {MANIFEST}"
        )

    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)

    with MANIFEST.open(newline="") as handle:
        reader = csv.DictReader(handle)

        rows = list(reader)

    print()
    print("============================================================")
    print("QM structure preparation")
    print("============================================================")
    print(f"Manifest: {MANIFEST}")
    print(f"Peptides: {len(rows)}")
    print(f"pH:       {PH}")
    print()

    successes = []
    failures = []

    for row in rows:
        peptide_id = row["id"].strip()
        sequence = row["sequence"].strip()
        length = int(row["length"])
        charge = int(row["nominal_charge"])

        try:
            prepare_peptide(
                peptide_id=peptide_id,
                sequence=sequence,
                length=length,
                charge=charge,
            )
            successes.append(peptide_id)

        except Exception as exc:
            print(f"FAILED: {peptide_id}")
            print(f"Reason: {exc}")
            print()

            failures.append(
                (peptide_id, str(exc))
            )

    print("============================================================")
    print("Summary")
    print("============================================================")
    print(f"Successful: {len(successes)}")
    print(f"Failed:     {len(failures)}")

    if failures:
        print()
        print("Failures:")

        for peptide_id, reason in failures:
            print(f"  {peptide_id}: {reason}")

        raise SystemExit(1)

    print()
    print("All QM structures prepared successfully.")


if __name__ == "__main__":
    main()