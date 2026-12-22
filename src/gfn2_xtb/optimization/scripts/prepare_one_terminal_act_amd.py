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
    / "terminal_act_amd_manifest.csv"
)

OUTPUT_ROOT = PROJECT / "data/qm/msa_free/prepared"

PH = 7.4

CN_AMIDE = 0.133
CO_CARBONYL = 0.123
CC_ACETYL = 0.150
NH_AMIDE = 0.101
CH_METHYL = 0.109


def add(a, b):
    return tuple(a[i] + b[i] for i in range(3))


def sub(a, b):
    return tuple(a[i] - b[i] for i in range(3))


def scale(a, s):
    return tuple(a[i] * s for i in range(3))


def dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def norm(a):
    return math.sqrt(dot(a, a))


def unitvec(a):
    n = norm(a)
    if n < 1e-10:
        raise RuntimeError("Zero-length geometry vector")
    return tuple(x / n for x in a)


def cross(a, b):
    return (
        a[1]*b[2] - a[2]*b[1],
        a[2]*b[0] - a[0]*b[2],
        a[0]*b[1] - a[1]*b[0],
    )


def perpendicular(u, ref):
    p = sub(ref, scale(u, dot(ref, u)))

    if norm(p) < 1e-8:
        ref = (1.0, 0.0, 0.0)

        if abs(dot(u, ref)) > 0.9:
            ref = (0.0, 1.0, 0.0)

        p = cross(u, ref)

    return unitvec(p)


def get_row(task_id):
    with MANIFEST.open(newline="") as f:
        for row in csv.DictReader(f):
            if int(row["terminal_task_id"]) == task_id:
                return row

    raise RuntimeError(
        f"No manifest row for terminal_task_id={task_id}"
    )


def write_xyz(topology, positions, path, comment):
    atoms = list(topology.atoms())
    coords = positions.value_in_unit(unit.angstrom)

    if len(atoms) != len(coords):
        raise RuntimeError("Atom/coordinate mismatch")

    with path.open("w") as f:
        f.write(f"{len(atoms)}\n")
        f.write(f"{comment}\n")

        for atom, pos in zip(atoms, coords):
            f.write(
                f"{atom.element.symbol:<3s}"
                f"{pos.x:16.8f}"
                f"{pos.y:16.8f}"
                f"{pos.z:16.8f}\n"
            )


def modify_act_amd(old_topology, old_positions):

    chains = list(old_topology.chains())

    if len(chains) != 1:
        raise RuntimeError(
            f"Expected one chain, found {len(chains)}"
        )

    residues = list(chains[0].residues())

    if not residues:
        raise RuntimeError("No peptide residues")

    first_res = residues[0]
    last_res = residues[-1]

    first_atoms = {a.name: a for a in first_res.atoms()}
    last_atoms = {a.name: a for a in last_res.atoms()}

    if "N" not in first_atoms or "CA" not in first_atoms:
        raise RuntimeError("N-terminal N/CA missing")

    for name in ("C", "O", "OXT"):
        if name not in last_atoms:
            raise RuntimeError(
                f"C-terminal {name} missing"
            )

    n_atom = first_atoms["N"]
    ca_atom = first_atoms["CA"]

    c_atom = last_atoms["C"]
    o_atom = last_atoms["O"]
    oxt_atom = last_atoms["OXT"]

    atoms = list(old_topology.atoms())
    xyz_nm = old_positions.value_in_unit(unit.nanometer)

    pos = {
        atom: (p.x, p.y, p.z)
        for atom, p in zip(atoms, xyz_nm)
    }

    adjacency = {atom: [] for atom in atoms}

    for bond in old_topology.bonds():
        a, b = bond
        adjacency[a].append(b)
        adjacency[b].append(a)

    # ========================================================
    # Atoms to remove
    # ========================================================

    n_hydrogens = [
        a for a in adjacency[n_atom]
        if a.element == element.hydrogen
    ]

    heavy_n_neighbors = [
        a for a in adjacency[n_atom]
        if a.element != element.hydrogen
    ]

    oxt_hydrogens = [
        a for a in adjacency[oxt_atom]
        if a.element == element.hydrogen
    ]

    remove_atoms = {
        oxt_atom,
        *n_hydrogens,
        *oxt_hydrogens,
    }

    # ========================================================
    # N-acetyl geometry
    # ========================================================

    n_pos = pos[n_atom]
    ca_pos = pos[ca_atom]

    # Use one original N-H direction as initial N-acetyl
    # bond direction when available.
    if n_hydrogens:
        ac_dir = unitvec(
            sub(pos[n_hydrogens[0]], n_pos)
        )
    else:
        vectors = [
            unitvec(sub(pos[a], n_pos))
            for a in heavy_n_neighbors
        ]

        summed = (0.0, 0.0, 0.0)

        for v in vectors:
            summed = add(summed, v)

        ac_dir = unitvec(scale(summed, -1.0))

    ac_c_pos = add(
        n_pos,
        scale(ac_dir, CN_AMIDE),
    )

    c_to_n = unitvec(
        sub(n_pos, ac_c_pos)
    )

    plane = perpendicular(
        c_to_n,
        sub(ca_pos, n_pos),
    )

    cos120 = -0.5
    sin120 = math.sqrt(3.0) / 2.0

    o_dir = add(
        scale(c_to_n, cos120),
        scale(plane, sin120),
    )

    methyl_dir = add(
        scale(c_to_n, cos120),
        scale(plane, -sin120),
    )

    ac_o_pos = add(
        ac_c_pos,
        scale(o_dir, CO_CARBONYL),
    )

    methyl_pos = add(
        ac_c_pos,
        scale(methyl_dir, CC_ACETYL),
    )

    # Methyl H geometry
    methyl_to_ac = unitvec(
        sub(ac_c_pos, methyl_pos)
    )

    p = perpendicular(
        methyl_to_ac,
        (1.0, 0.0, 0.0),
    )

    q = unitvec(
        cross(methyl_to_ac, p)
    )

    methyl_h_positions = []

    axial = -1.0 / 3.0
    radial = math.sqrt(8.0 / 9.0)

    for degrees in (0.0, 120.0, 240.0):
        phi = math.radians(degrees)

        around = add(
            scale(p, math.cos(phi)),
            scale(q, math.sin(phi)),
        )

        direction = add(
            scale(methyl_to_ac, axial),
            scale(around, radial),
        )

        methyl_h_positions.append(
            add(
                methyl_pos,
                scale(direction, CH_METHYL),
            )
        )

    # Number of N-H bonds after acetylation.
    #
    # ordinary N-terminus:
    # CA + acetyl C + H = 3
    #
    # Pro N-terminus:
    # CA + side-chain C + acetyl C = 3
    desired_n_h = 3 - (
        len(heavy_n_neighbors) + 1
    )

    if desired_n_h not in (0, 1):
        raise RuntimeError(
            f"Unexpected N-terminal heavy degree: "
            f"{len(heavy_n_neighbors)}"
        )

    n_h_new_pos = None

    if desired_n_h == 1:

        neighbour_positions = [
            pos[a]
            for a in heavy_n_neighbors
        ] + [ac_c_pos]

        vector_sum = (0.0, 0.0, 0.0)

        for neighbour_pos in neighbour_positions:
            vector_sum = add(
                vector_sum,
                unitvec(
                    sub(neighbour_pos, n_pos)
                ),
            )

        h_dir = unitvec(
            scale(vector_sum, -1.0)
        )

        n_h_new_pos = add(
            n_pos,
            scale(h_dir, NH_AMIDE),
        )

    # ========================================================
    # C-terminal amide geometry
    # ========================================================

    c_pos = pos[c_atom]
    o_pos = pos[o_atom]
    oxt_pos = pos[oxt_atom]

    c_to_oxt = unitvec(
        sub(oxt_pos, c_pos)
    )

    amd_n_pos = add(
        c_pos,
        scale(c_to_oxt, CN_AMIDE),
    )

    amd_n_to_c = unitvec(
        sub(c_pos, amd_n_pos)
    )

    amd_plane = perpendicular(
        amd_n_to_c,
        sub(o_pos, amd_n_pos),
    )

    h1_dir = add(
        scale(amd_n_to_c, cos120),
        scale(amd_plane, sin120),
    )

    h2_dir = add(
        scale(amd_n_to_c, cos120),
        scale(amd_plane, -sin120),
    )

    amd_h1_pos = add(
        amd_n_pos,
        scale(h1_dir, NH_AMIDE),
    )

    amd_h2_pos = add(
        amd_n_pos,
        scale(h2_dir, NH_AMIDE),
    )

    # ========================================================
    # Rebuild topology
    # ========================================================

    new_topology = Topology()
    new_positions = []

    atom_map = {}

    new_n = None
    new_c_terminal = None

    ac_c = ac_o = ac_methyl = None
    ac_h = []
    new_nh = None

    amd_n = amd_h1 = amd_h2 = None

    for old_chain in old_topology.chains():

        new_chain = new_topology.addChain(
            old_chain.id
        )

        for old_res in old_chain.residues():

            new_res = new_topology.addResidue(
                old_res.name,
                new_chain,
                id=old_res.id,
                insertionCode=old_res.insertionCode,
            )

            for old_atom in old_res.atoms():

                # --------------------------------------------
                # Replace C-terminal OXT with NH2
                # --------------------------------------------

                if old_atom == oxt_atom:

                    amd_n = new_topology.addAtom(
                        "NT",
                        element.nitrogen,
                        new_res,
                    )
                    new_positions.append(
                        Vec3(*amd_n_pos)
                    )

                    amd_h1 = new_topology.addAtom(
                        "HT1",
                        element.hydrogen,
                        new_res,
                    )
                    new_positions.append(
                        Vec3(*amd_h1_pos)
                    )

                    amd_h2 = new_topology.addAtom(
                        "HT2",
                        element.hydrogen,
                        new_res,
                    )
                    new_positions.append(
                        Vec3(*amd_h2_pos)
                    )

                    continue

                if old_atom in remove_atoms:
                    continue

                new_atom = new_topology.addAtom(
                    old_atom.name,
                    old_atom.element,
                    new_res,
                )

                atom_map[old_atom] = new_atom
                new_positions.append(
                    Vec3(*pos[old_atom])
                )

                if old_atom == n_atom:

                    new_n = new_atom

                    # Acetyl carbonyl C
                    ac_c = new_topology.addAtom(
                        "AC",
                        element.carbon,
                        new_res,
                    )
                    new_positions.append(
                        Vec3(*ac_c_pos)
                    )

                    # Acetyl O
                    ac_o = new_topology.addAtom(
                        "AO",
                        element.oxygen,
                        new_res,
                    )
                    new_positions.append(
                        Vec3(*ac_o_pos)
                    )

                    # Acetyl methyl C
                    ac_methyl = new_topology.addAtom(
                        "AM",
                        element.carbon,
                        new_res,
                    )
                    new_positions.append(
                        Vec3(*methyl_pos)
                    )

                    for i, hp in enumerate(
                        methyl_h_positions,
                        start=1,
                    ):
                        h = new_topology.addAtom(
                            f"AH{i}",
                            element.hydrogen,
                            new_res,
                        )

                        ac_h.append(h)
                        new_positions.append(
                            Vec3(*hp)
                        )

                    if n_h_new_pos is not None:

                        new_nh = new_topology.addAtom(
                            "HN",
                            element.hydrogen,
                            new_res,
                        )

                        new_positions.append(
                            Vec3(*n_h_new_pos)
                        )

                if old_atom == c_atom:
                    new_c_terminal = new_atom

    # Existing bonds
    for bond in old_topology.bonds():

        a, b = bond

        if a in remove_atoms or b in remove_atoms:
            continue

        new_topology.addBond(
            atom_map[a],
            atom_map[b],
        )

    # N-acetyl bonds
    new_topology.addBond(new_n, ac_c)
    new_topology.addBond(ac_c, ac_o)
    new_topology.addBond(ac_c, ac_methyl)

    for h in ac_h:
        new_topology.addBond(
            ac_methyl,
            h,
        )

    if new_nh is not None:
        new_topology.addBond(
            new_n,
            new_nh,
        )

    # C-amide bonds
    new_topology.addBond(
        new_c_terminal,
        amd_n,
    )

    new_topology.addBond(
        amd_n,
        amd_h1,
    )

    new_topology.addBond(
        amd_n,
        amd_h2,
    )

    return (
        new_topology,
        unit.Quantity(
            new_positions,
            unit.nanometer,
        ),
    )


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--task-id",
        required=True,
        type=int,
    )

    args = parser.parse_args()

    row = get_row(args.task_id)

    peptide_id = row["peptide_id"].strip().lower()
    sequence = row["sequence"].strip().upper()

    charge = int(row["charge"])
    multiplicity = int(row["multiplicity"])

    cif_file = Path(
        row["af3_model_cif"]
    )

    outdir = OUTPUT_ROOT / peptide_id

    complete = outdir / "_PREP_COMPLETE"

    if complete.exists():
        print(f"{peptide_id}: already prepared")
        return

    fixer = PDBFixer(
        filename=str(cif_file)
    )

    fixer.findMissingResidues()
    fixer.missingResidues = {}

    fixer.findNonstandardResidues()

    if fixer.nonstandardResidues:
        raise RuntimeError(
            f"Nonstandard residues: "
            f"{fixer.nonstandardResidues}"
        )

    fixer.removeHeterogens(False)

    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    fixer.addMissingHydrogens(PH)

    standard_atoms = sum(
        1 for _ in fixer.topology.atoms()
    )

    topology, positions = modify_act_amd(
        fixer.topology,
        fixer.positions,
    )

    final_atoms = sum(
        1 for _ in topology.atoms()
    )

    # ACT adds net +4 atoms.
    # AMD adds net +2 atoms.
    if final_atoms != standard_atoms + 6:
        raise RuntimeError(
            f"Unexpected atom-count change: "
            f"{standard_atoms} -> {final_atoms}"
        )

    outdir.mkdir(
        parents=True,
        exist_ok=True,
    )

    pdb_file = (
        outdir
        / f"{peptide_id}_pH7.4.pdb"
    )

    xyz_file = (
        outdir
        / f"{peptide_id}_pH7.4.xyz"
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
        (
            f"{peptide_id} "
            f"sequence={sequence} "
            f"charge={charge:+d} "
            f"multiplicity={multiplicity} "
            f"n_terminus=ACT "
            f"c_terminus=AMD"
        ),
    )

    (outdir / "charge.txt").write_text(
        f"{charge}\n"
    )

    (
        outdir / "multiplicity.txt"
    ).write_text(
        f"{multiplicity}\n"
    )

    (
        outdir / "metadata.txt"
    ).write_text(
        "\n".join(
            [
                f"terminal_task_id={args.task_id}",
                f"id={peptide_id}",
                f"sequence={sequence}",
                f"length={len(sequence)}",
                f"charge={charge}",
                f"multiplicity={multiplicity}",
                "n_terminus=ACT",
                "c_terminus=AMD",
                "chemistry=n_acetyl_c_amidated",
                f"standard_atoms={standard_atoms}",
                f"final_atoms={final_atoms}",
                f"source={cif_file}",
            ]
        )
        + "\n"
    )

    complete.touch()

    print("=" * 72)
    print("N-acetyl + C-amide preparation")
    print("=" * 72)
    print(f"ID:             {peptide_id}")
    print(f"Sequence:       {sequence}")
    print(f"Charge:         {charge:+d}")
    print(f"Standard atoms: {standard_atoms}")
    print(f"Final atoms:    {final_atoms}")
    print()
    print("ACT+AMD PREP SUCCESS")


if __name__ == "__main__":
    main()
