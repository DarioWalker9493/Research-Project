#!/usr/bin/env python3

import argparse
import csv
import math
from pathlib import Path

from pdbfixer import PDBFixer
from openmm.app import PDBFile, Topology, element
from openmm import unit, Vec3


PROJECT = Path("/data/users/dwalker/Research-Project")

MANIFEST = (
    PROJECT
    / "src/qm/xTB_DFT_production/manifests"
    / "terminal_amd_only_manifest.csv"
)

OUTPUT_ROOT = PROJECT / "data/qm/msa_free/prepared"

PH = 7.4

# Approximate initial geometry; xTB will subsequently optimize it.
CN_AMIDE_NM = 0.133
NH_AMIDE_NM = 0.101


def vadd(a, b):
    return tuple(a[i] + b[i] for i in range(3))


def vsub(a, b):
    return tuple(a[i] - b[i] for i in range(3))


def vscale(a, s):
    return tuple(a[i] * s for i in range(3))


def vdot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def vnorm(a):
    return math.sqrt(vdot(a, a))


def vunit(a):
    n = vnorm(a)

    if n < 1e-10:
        raise RuntimeError("Cannot normalize zero-length vector")

    return tuple(x / n for x in a)


def vcross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def xyz_tuple(pos):
    return (pos.x, pos.y, pos.z)


def write_xyz(topology, positions, output_file, comment):

    atoms = list(topology.atoms())
    coords = positions.value_in_unit(unit.angstrom)

    if len(atoms) != len(coords):
        raise RuntimeError(
            f"Atom/coordinate mismatch: "
            f"{len(atoms)} atoms vs {len(coords)} coordinates"
        )

    with output_file.open("w") as f:

        f.write(f"{len(atoms)}\n")
        f.write(f"{comment}\n")

        for atom, pos in zip(atoms, coords):

            if atom.element is None:
                raise RuntimeError(
                    f"Atom {atom.name} has no element"
                )

            f.write(
                f"{atom.element.symbol:<3s}"
                f"{pos.x:16.8f}"
                f"{pos.y:16.8f}"
                f"{pos.z:16.8f}\n"
            )


def get_row(task_id):

    with MANIFEST.open(newline="") as f:

        for row in csv.DictReader(f):

            if int(row["terminal_task_id"]) == task_id:
                return row

    raise RuntimeError(
        f"No manifest row for terminal_task_id={task_id}"
    )


def amidate_c_terminus(old_topology, old_positions):

    chains = list(old_topology.chains())

    if len(chains) != 1:
        raise RuntimeError(
            f"Expected one peptide chain, found {len(chains)}"
        )

    residues = list(chains[0].residues())

    if not residues:
        raise RuntimeError("No residues in peptide")

    terminal_residue = residues[-1]

    atoms_by_name = {
        atom.name: atom
        for atom in terminal_residue.atoms()
    }

    for required in ("C", "O", "OXT"):
        if required not in atoms_by_name:
            raise RuntimeError(
                f"C-terminal atom {required} missing "
                f"in residue {terminal_residue.name}"
            )

    old_c = atoms_by_name["C"]
    old_o = atoms_by_name["O"]
    old_oxt = atoms_by_name["OXT"]

    old_atoms = list(old_topology.atoms())

    pos_nm = old_positions.value_in_unit(unit.nanometer)

    pos_map = {
        atom: xyz_tuple(pos)
        for atom, pos in zip(old_atoms, pos_nm)
    }

    # Remove OXT and any hydrogen directly attached to OXT.
    remove_atoms = {old_oxt}

    for bond in old_topology.bonds():

        a1, a2 = bond

        if a1 == old_oxt and a2.element == element.hydrogen:
            remove_atoms.add(a2)

        elif a2 == old_oxt and a1.element == element.hydrogen:
            remove_atoms.add(a1)

    # --------------------------------------------------------
    # Initial amide geometry
    # --------------------------------------------------------

    c_pos = pos_map[old_c]
    o_pos = pos_map[old_o]
    oxt_pos = pos_map[old_oxt]

    # Preserve original C -> OXT direction but use an
    # approximate amide C-N bond length.
    c_to_oxt = vunit(vsub(oxt_pos, c_pos))

    n_pos = vadd(
        c_pos,
        vscale(c_to_oxt, CN_AMIDE_NM),
    )

    # N -> C vector.
    n_to_c = vunit(vsub(c_pos, n_pos))

    # Use carbonyl O to define the peptide plane.
    n_to_o = vsub(o_pos, n_pos)

    perpendicular = vsub(
        n_to_o,
        vscale(
            n_to_c,
            vdot(n_to_o, n_to_c),
        ),
    )

    if vnorm(perpendicular) < 1e-8:

        reference = (1.0, 0.0, 0.0)

        if abs(vdot(n_to_c, reference)) > 0.9:
            reference = (0.0, 1.0, 0.0)

        perpendicular = vcross(
            n_to_c,
            reference,
        )

    perpendicular = vunit(perpendicular)

    # Trigonal-planar NH2 geometry:
    # angle C-N-H ~120 degrees
    cos120 = -0.5
    sin120 = math.sqrt(3.0) / 2.0

    h1_dir = vadd(
        vscale(n_to_c, cos120),
        vscale(perpendicular, sin120),
    )

    h2_dir = vadd(
        vscale(n_to_c, cos120),
        vscale(perpendicular, -sin120),
    )

    h1_pos = vadd(
        n_pos,
        vscale(h1_dir, NH_AMIDE_NM),
    )

    h2_pos = vadd(
        n_pos,
        vscale(h2_dir, NH_AMIDE_NM),
    )

    # --------------------------------------------------------
    # Rebuild OpenMM topology
    # --------------------------------------------------------

    new_topology = Topology()

    atom_map = {}

    new_positions = []

    new_amide_n = None
    new_h1 = None
    new_h2 = None
    new_terminal_c = None

    for old_chain in old_topology.chains():

        new_chain = new_topology.addChain(old_chain.id)

        for old_residue in old_chain.residues():

            new_residue = new_topology.addResidue(
                old_residue.name,
                new_chain,
                id=old_residue.id,
                insertionCode=old_residue.insertionCode,
            )

            for old_atom in old_residue.atoms():

                # Replace OXT exactly at its position in atom order.
                if old_atom == old_oxt:

                    new_amide_n = new_topology.addAtom(
                        "NT",
                        element.nitrogen,
                        new_residue,
                    )

                    new_positions.append(
                        Vec3(*n_pos)
                    )

                    new_h1 = new_topology.addAtom(
                        "HT1",
                        element.hydrogen,
                        new_residue,
                    )

                    new_positions.append(
                        Vec3(*h1_pos)
                    )

                    new_h2 = new_topology.addAtom(
                        "HT2",
                        element.hydrogen,
                        new_residue,
                    )

                    new_positions.append(
                        Vec3(*h2_pos)
                    )

                    continue

                if old_atom in remove_atoms:
                    continue

                new_atom = new_topology.addAtom(
                    old_atom.name,
                    old_atom.element,
                    new_residue,
                )

                atom_map[old_atom] = new_atom

                new_positions.append(
                    Vec3(*pos_map[old_atom])
                )

                if old_atom == old_c:
                    new_terminal_c = new_atom

    if new_amide_n is None or new_terminal_c is None:
        raise RuntimeError(
            "Failed to create C-terminal amide atoms"
        )

    # Copy all existing bonds except those involving removed atoms.
    for bond in old_topology.bonds():

        a1, a2 = bond

        if a1 in remove_atoms or a2 in remove_atoms:
            continue

        new_topology.addBond(
            atom_map[a1],
            atom_map[a2],
        )

    # Add new amide bonds.
    new_topology.addBond(
        new_terminal_c,
        new_amide_n,
    )

    new_topology.addBond(
        new_amide_n,
        new_h1,
    )

    new_topology.addBond(
        new_amide_n,
        new_h2,
    )

    new_positions = unit.Quantity(
        new_positions,
        unit.nanometer,
    )

    return new_topology, new_positions


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--task-id",
        type=int,
        required=True,
    )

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
            f"AF3 CIF missing: {cif_file}"
        )

    print("=" * 72)
    print("C-terminal amidation preparation")
    print("=" * 72)
    print(f"Task:         {args.task_id}")
    print(f"ID:           {peptide_id}")
    print(f"Sequence:     {sequence}")
    print(f"Length:       {len(sequence)}")
    print(f"Charge:       {charge:+d}")
    print(f"Modification: C-terminal AMD")
    print()

    fixer = PDBFixer(
        filename=str(cif_file)
    )

    fixer.findMissingResidues()
    fixer.missingResidues = {}

    fixer.findNonstandardResidues()

    if fixer.nonstandardResidues:

        residues = [
            f"{res.name}:{replacement}"
            for res, replacement
            in fixer.nonstandardResidues
        ]

        raise RuntimeError(
            "Nonstandard residues detected: "
            + ", ".join(residues)
        )

    fixer.removeHeterogens(False)

    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    fixer.addMissingHydrogens(PH)

    standard_atom_count = sum(
        1 for _ in fixer.topology.atoms()
    )

    topology, positions = amidate_c_terminus(
        fixer.topology,
        fixer.positions,
    )

    final_atom_count = sum(
        1 for _ in topology.atoms()
    )

    hydrogen_count = sum(
        1
        for atom in topology.atoms()
        if atom.element == element.hydrogen
    )

    # Amidation should replace OXT with NH2:
    # net +2 atoms compared with COO- structure.
    if final_atom_count != standard_atom_count + 2:
        raise RuntimeError(
            f"Unexpected atom-count change: "
            f"{standard_atom_count} -> {final_atom_count}"
        )

    outdir.mkdir(
        parents=True,
        exist_ok=True,
    )

    with pdb_file.open("w") as f:

        PDBFile.writeFile(
            topology,
            positions,
            f,
            keepIds=True,
        )

    write_xyz(
        topology,
        positions,
        xyz_file,
        comment=(
            f"{peptide_id} "
            f"sequence={sequence} "
            f"charge={charge:+d} "
            f"multiplicity={multiplicity} "
            f"c_terminus=AMD"
        ),
    )

    charge_file.write_text(
        f"{charge}\n"
    )

    multiplicity_file.write_text(
        f"{multiplicity}\n"
    )

    metadata_file.write_text(
        "\n".join(
            [
                f"terminal_task_id={args.task_id}",
                f"id={peptide_id}",
                f"sequence={sequence}",
                f"length={len(sequence)}",
                f"charge={charge}",
                f"multiplicity={multiplicity}",
                f"pH={PH}",
                "n_terminus=standard",
                "c_terminus=AMD",
                "chemistry=c_terminal_amidated",
                f"standard_atoms={standard_atom_count}",
                f"final_atoms={final_atom_count}",
                f"hydrogen_atoms={hydrogen_count}",
                f"source={cif_file}",
            ]
        )
        + "\n"
    )

    complete_file.touch()

    print(f"Standard atoms: {standard_atom_count}")
    print(f"Final atoms:    {final_atom_count}")
    print(f"Hydrogens:      {hydrogen_count}")
    print(f"XYZ:            {xyz_file}")
    print()
    print("AMD PREP SUCCESS")


if __name__ == "__main__":
    main()
