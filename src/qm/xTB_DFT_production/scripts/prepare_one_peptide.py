#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path

from pdbfixer import PDBFixer
from openmm.app import PDBFile
from openmm import unit


PROJECT = Path("/data/users/dwalker/Research-Project")

MANIFEST = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "msa_free_exact_manifest.csv"
)

OUTPUT_ROOT = PROJECT / "data/qm/msa_free/prepared"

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
                    f"Atom {atom.name} has no recognized element"
                )

            handle.write(
                f"{atom.element.symbol:<3s}"
                f"{pos.x:16.8f}"
                f"{pos.y:16.8f}"
                f"{pos.z:16.8f}\n"
            )


def count_atoms(topology):
    return sum(1 for _ in topology.atoms())


def count_hydrogens(topology):
    return sum(
        1
        for atom in topology.atoms()
        if atom.element is not None
        and atom.element.symbol == "H"
    )


def get_row(task_id):

    with MANIFEST.open(newline="") as handle:
        reader = csv.DictReader(handle)

        for row in reader:
            if int(row["pipeline_task_id"]) == task_id:
                return row

    raise RuntimeError(
        f"No manifest row for pipeline_task_id={task_id}"
    )


def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--task-id", type=int, required=True)
    args = parser.parse_args()

    row = get_row(args.task_id)

    peptide_id = row["peptide_id"].strip().lower()
    sequence = row["sequence"].strip().upper()
    charge = int(row["charge"])
    multiplicity = int(row["multiplicity"])

    cif_file = Path(row["af3_model_cif"])

    outdir = OUTPUT_ROOT / peptide_id

    pdb_file = outdir / f"{peptide_id}_pH7.4.pdb"
    xyz_file = outdir / f"{peptide_id}_pH7.4.xyz"
    charge_file = outdir / "charge.txt"
    multiplicity_file = outdir / "multiplicity.txt"
    metadata_file = outdir / "metadata.txt"
    complete_file = outdir / "_PREP_COMPLETE"

    if complete_file.exists():
        print(f"{peptide_id}: already prepared")
        return

    if not cif_file.exists():
        raise FileNotFoundError(
            f"AF3 structure missing: {cif_file}"
        )

    print("=" * 72)
    print("QM preparation")
    print("=" * 72)
    print(f"Task:          {args.task_id}")
    print(f"ID:            {peptide_id}")
    print(f"Sequence:      {sequence}")
    print(f"Length:        {len(sequence)}")
    print(f"Charge:        {charge:+d}")
    print(f"Multiplicity:  {multiplicity}")
    print(f"AF3 CIF:       {cif_file}")
    print()

    # --------------------------------------------------------
    # Load AF3 structure
    # --------------------------------------------------------

    fixer = PDBFixer(filename=str(cif_file))

    # AF3 already represents the full sequence.
    # Do not invent residues.
    fixer.findMissingResidues()
    fixer.missingResidues = {}

    # Do not silently replace non-standard chemistry.
    fixer.findNonstandardResidues()

    if fixer.nonstandardResidues:

        residues = [
            f"{res.name}:{replacement}"
            for res, replacement in fixer.nonstandardResidues
        ]

        raise RuntimeError(
            "Nonstandard residues detected: "
            + ", ".join(residues)
        )

    # Remove heterogens/waters.
    fixer.removeHeterogens(False)

    # Complete standard peptide chemistry.
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    # Explicit hydrogens at physiological pH.
    fixer.addMissingHydrogens(PH)

    total_atoms = count_atoms(fixer.topology)
    hydrogen_atoms = count_hydrogens(fixer.topology)

    if total_atoms == 0:
        raise RuntimeError("Prepared structure contains zero atoms")

    if hydrogen_atoms == 0:
        raise RuntimeError("No explicit hydrogens generated")

    # --------------------------------------------------------
    # Write only after preparation succeeded
    # --------------------------------------------------------

    outdir.mkdir(parents=True, exist_ok=True)

    with pdb_file.open("w") as handle:
        PDBFile.writeFile(
            fixer.topology,
            fixer.positions,
            handle,
            keepIds=True,
        )

    write_xyz(
        fixer.topology,
        fixer.positions,
        xyz_file,
        comment=(
            f"{peptide_id} "
            f"sequence={sequence} "
            f"charge={charge:+d} "
            f"multiplicity={multiplicity} "
            f"pH={PH}"
        ),
    )

    charge_file.write_text(f"{charge}\n")
    multiplicity_file.write_text(f"{multiplicity}\n")

    metadata_file.write_text(
        "\n".join(
            [
                f"pipeline_task_id={args.task_id}",
                f"id={peptide_id}",
                f"sequence={sequence}",
                f"length={len(sequence)}",
                f"charge={charge}",
                f"multiplicity={multiplicity}",
                f"pH={PH}",
                f"total_atoms={total_atoms}",
                f"hydrogen_atoms={hydrogen_atoms}",
                f"source={cif_file}",
                "chemistry=standard_unmodified",
            ]
        )
        + "\n"
    )

    complete_file.touch()

    print(f"Total atoms:    {total_atoms}")
    print(f"Hydrogens:      {hydrogen_atoms}")
    print(f"XYZ:            {xyz_file}")
    print()
    print("PREP SUCCESS")


if __name__ == "__main__":
    main()
