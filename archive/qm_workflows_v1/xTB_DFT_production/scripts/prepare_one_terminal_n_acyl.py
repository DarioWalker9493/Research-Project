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
    / "terminal_n_acyl_manifest.csv"
)

OUTPUT_ROOT = PROJECT / "data/qm/msa_free/prepared"

PH = 7.4

CN_AMIDE = 0.133       # nm
CO_CARBONYL = 0.123    # nm
CC_ALKYL = 0.153       # nm
NH_AMIDE = 0.101       # nm
CH_ALKYL = 0.109       # nm
CH_FORMYL = 0.110      # nm

BOND_TURN = math.radians(68.0)  # 180 - ~112° C-C-C angle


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
        raise RuntimeError("Cannot normalize zero-length vector")

    return tuple(x / n for x in a)


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def perpendicular(u, ref):
    p = sub(
        ref,
        scale(u, dot(ref, u)),
    )

    if norm(p) < 1e-8:
        ref = (1.0, 0.0, 0.0)

        if abs(dot(u, ref)) > 0.9:
            ref = (0.0, 1.0, 0.0)

        p = cross(u, ref)

    return unitvec(p)


def methyl_h_positions(c_pos, heavy_pos):
    """
    Three approximately tetrahedral H positions for a terminal CH3.
    """

    u = unitvec(
        sub(heavy_pos, c_pos)
    )

    p = perpendicular(
        u,
        (1.0, 0.0, 0.0),
    )

    q = unitvec(cross(u, p))

    positions = []

    axial = -1.0 / 3.0
    radial = math.sqrt(8.0 / 9.0)

    for degrees in (0.0, 120.0, 240.0):
        phi = math.radians(degrees)

        around = add(
            scale(p, math.cos(phi)),
            scale(q, math.sin(phi)),
        )

        direction = add(
            scale(u, axial),
            scale(around, radial),
        )

        positions.append(
            add(
                c_pos,
                scale(direction, CH_ALKYL),
            )
        )

    return positions


def methylene_h_positions(c_pos, heavy1, heavy2):
    """
    Two approximately tetrahedral H positions for CH2.
    """

    u1 = unitvec(sub(heavy1, c_pos))
    u2 = unitvec(sub(heavy2, c_pos))

    s = unitvec(add(u1, u2))

    n = cross(u1, u2)

    if norm(n) < 1e-8:
        n = perpendicular(
            s,
            (1.0, 0.0, 0.0),
        )
    else:
        n = unitvec(n)

    cos_half = dot(s, u1)

    if cos_half <= 0:
        raise RuntimeError(
            "Invalid alkyl-chain geometry"
        )

    a = (1.0 / 3.0) / cos_half

    # Safety against numerical edge cases.
    a = min(max(a, 0.0), 0.95)

    b = math.sqrt(1.0 - a * a)

    h1_dir = add(
        scale(s, -a),
        scale(n, b),
    )

    h2_dir = add(
        scale(s, -a),
        scale(n, -b),
    )

    return [
        add(c_pos, scale(h1_dir, CH_ALKYL)),
        add(c_pos, scale(h2_dir, CH_ALKYL)),
    ]


def get_row(task_id):
    with MANIFEST.open(newline="") as f:
        for row in csv.DictReader(f):
            if int(row["n_acyl_task_id"]) == task_id:
                return row

    raise RuntimeError(
        f"No manifest row for n_acyl_task_id={task_id}"
    )


def write_xyz(topology, positions, output_file, comment):
    atoms = list(topology.atoms())
    coords = positions.value_in_unit(unit.angstrom)

    if len(atoms) != len(coords):
        raise RuntimeError(
            f"Atom/coordinate mismatch: "
            f"{len(atoms)} vs {len(coords)}"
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


def modify_structure(
    old_topology,
    old_positions,
    acyl_carbons,
    c_terminal_amd,
):

    chains = list(old_topology.chains())

    if len(chains) != 1:
        raise RuntimeError(
            f"Expected one chain, found {len(chains)}"
        )

    residues = list(chains[0].residues())

    if not residues:
        raise RuntimeError("No residues")

    first_res = residues[0]
    last_res = residues[-1]

    first_atoms = {
        a.name: a
        for a in first_res.atoms()
    }

    last_atoms = {
        a.name: a
        for a in last_res.atoms()
    }

    if "N" not in first_atoms or "CA" not in first_atoms:
        raise RuntimeError("N-terminal N/CA missing")

    n_atom = first_atoms["N"]
    ca_atom = first_atoms["CA"]

    if c_terminal_amd:
        for name in ("C", "O", "OXT"):
            if name not in last_atoms:
                raise RuntimeError(
                    f"C-terminal {name} missing"
                )

        c_atom = last_atoms["C"]
        o_atom = last_atoms["O"]
        oxt_atom = last_atoms["OXT"]

    else:
        c_atom = o_atom = oxt_atom = None

    atoms = list(old_topology.atoms())

    xyz_nm = old_positions.value_in_unit(
        unit.nanometer
    )

    pos = {
        atom: (p.x, p.y, p.z)
        for atom, p in zip(atoms, xyz_nm)
    }

    adjacency = {
        atom: []
        for atom in atoms
    }

    for bond in old_topology.bonds():
        a, b = bond
        adjacency[a].append(b)
        adjacency[b].append(a)

    # ========================================================
    # N-terminal atoms to remove
    # ========================================================

    old_n_hydrogens = [
        a
        for a in adjacency[n_atom]
        if a.element == element.hydrogen
    ]

    heavy_n_neighbors = [
        a
        for a in adjacency[n_atom]
        if a.element != element.hydrogen
    ]

    remove_atoms = set(old_n_hydrogens)

    # ========================================================
    # Optional C-terminal OXT removal
    # ========================================================

    if c_terminal_amd:

        remove_atoms.add(oxt_atom)

        for a in adjacency[oxt_atom]:
            if a.element == element.hydrogen:
                remove_atoms.add(a)

    # ========================================================
    # N-acyl carbonyl geometry
    # ========================================================

    n_pos = pos[n_atom]
    ca_pos = pos[ca_atom]

    if old_n_hydrogens:
        acyl_dir = unitvec(
            sub(
                pos[old_n_hydrogens[0]],
                n_pos,
            )
        )
    else:
        summed = (0.0, 0.0, 0.0)

        for a in heavy_n_neighbors:
            summed = add(
                summed,
                unitvec(
                    sub(pos[a], n_pos)
                ),
            )

        acyl_dir = unitvec(
            scale(summed, -1.0)
        )

    carbonyl_c_pos = add(
        n_pos,
        scale(acyl_dir, CN_AMIDE),
    )

    c_to_n = unitvec(
        sub(n_pos, carbonyl_c_pos)
    )

    plane = perpendicular(
        c_to_n,
        sub(ca_pos, n_pos),
    )

    cos120 = -0.5
    sin120 = math.sqrt(3.0) / 2.0

    carbonyl_o_dir = add(
        scale(c_to_n, cos120),
        scale(plane, sin120),
    )

    carbonyl_o_pos = add(
        carbonyl_c_pos,
        scale(carbonyl_o_dir, CO_CARBONYL),
    )

    alkyl_first_dir = add(
        scale(c_to_n, cos120),
        scale(plane, -sin120),
    )

    alkyl_positions = []
    alkyl_h_positions = []

    formyl_h_pos = None

    # ========================================================
    # Formyl
    # ========================================================

    if acyl_carbons == 1:

        formyl_dir = unitvec(
            scale(
                add(
                    c_to_n,
                    carbonyl_o_dir,
                ),
                -1.0,
            )
        )

        formyl_h_pos = add(
            carbonyl_c_pos,
            scale(formyl_dir, CH_FORMYL),
        )

    # ========================================================
    # C2-C18 saturated acyl chains
    # ========================================================

    else:

        n_alkyl = acyl_carbons - 1

        first = add(
            carbonyl_c_pos,
            scale(
                alkyl_first_dir,
                CC_ALKYL,
            ),
        )

        alkyl_positions.append(first)

        if n_alkyl > 1:

            q = perpendicular(
                alkyl_first_dir,
                acyl_dir,
            )

            candidate1 = add(
                scale(
                    alkyl_first_dir,
                    math.cos(BOND_TURN),
                ),
                scale(
                    q,
                    math.sin(BOND_TURN),
                ),
            )

            candidate2 = add(
                scale(
                    alkyl_first_dir,
                    math.cos(BOND_TURN),
                ),
                scale(
                    q,
                    -math.sin(BOND_TURN),
                ),
            )

            # Pick direction that continues farther away
            # from the peptide N terminus.
            if dot(candidate1, acyl_dir) >= dot(
                candidate2,
                acyl_dir,
            ):
                second_dir = unitvec(candidate1)
            else:
                second_dir = unitvec(candidate2)

            direction_a = unitvec(
                alkyl_first_dir
            )
            direction_b = second_dir

            current = first

            for index in range(1, n_alkyl):

                direction = (
                    direction_b
                    if index % 2 == 1
                    else direction_a
                )

                current = add(
                    current,
                    scale(direction, CC_ALKYL),
                )

                alkyl_positions.append(current)

        # Hydrogens after all heavy-atom positions exist.
        for index, carbon_pos in enumerate(
            alkyl_positions
        ):

            previous = (
                carbonyl_c_pos
                if index == 0
                else alkyl_positions[index - 1]
            )

            if index == len(alkyl_positions) - 1:

                hs = methyl_h_positions(
                    carbon_pos,
                    previous,
                )

            else:

                following = alkyl_positions[index + 1]

                hs = methylene_h_positions(
                    carbon_pos,
                    previous,
                    following,
                )

            alkyl_h_positions.append(hs)

    # ========================================================
    # New amide N-H after N-acylation
    # ========================================================

    desired_n_h = 3 - (
        len(heavy_n_neighbors) + 1
    )

    if desired_n_h not in (0, 1):
        raise RuntimeError(
            f"Unexpected N-terminal heavy degree: "
            f"{len(heavy_n_neighbors)}"
        )

    new_nh_pos = None

    if desired_n_h == 1:

        neighbour_positions = [
            pos[a]
            for a in heavy_n_neighbors
        ] + [carbonyl_c_pos]

        vector_sum = (0.0, 0.0, 0.0)

        for neighbour_pos in neighbour_positions:
            vector_sum = add(
                vector_sum,
                unitvec(
                    sub(
                        neighbour_pos,
                        n_pos,
                    )
                ),
            )

        h_dir = unitvec(
            scale(vector_sum, -1.0)
        )

        new_nh_pos = add(
            n_pos,
            scale(h_dir, NH_AMIDE),
        )

    # ========================================================
    # Optional C-terminal amidation geometry
    # ========================================================

    if c_terminal_amd:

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
    new_terminal_c = None

    cap_c = None
    cap_o = None
    cap_formyl_h = None

    chain_atoms = []
    chain_h_atoms = []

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

                if (
                    c_terminal_amd
                    and old_atom == oxt_atom
                ):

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

                # Add N-terminal acyl group immediately
                # after the original N atom.
                if old_atom == n_atom:

                    new_n = new_atom

                    cap_c = new_topology.addAtom(
                        "AC",
                        element.carbon,
                        new_res,
                    )

                    new_positions.append(
                        Vec3(*carbonyl_c_pos)
                    )

                    cap_o = new_topology.addAtom(
                        "AO",
                        element.oxygen,
                        new_res,
                    )

                    new_positions.append(
                        Vec3(*carbonyl_o_pos)
                    )

                    if acyl_carbons == 1:

                        cap_formyl_h = (
                            new_topology.addAtom(
                                "AFH",
                                element.hydrogen,
                                new_res,
                            )
                        )

                        new_positions.append(
                            Vec3(*formyl_h_pos)
                        )

                    else:

                        for idx, cpos in enumerate(
                            alkyl_positions,
                            start=1,
                        ):

                            carbon = new_topology.addAtom(
                                f"C{idx}",
                                element.carbon,
                                new_res,
                            )

                            chain_atoms.append(carbon)

                            new_positions.append(
                                Vec3(*cpos)
                            )

                            hs_for_carbon = []

                            for h_idx, hpos in enumerate(
                                alkyl_h_positions[
                                    idx - 1
                                ],
                                start=1,
                            ):

                                h = new_topology.addAtom(
                                    f"H{idx}{chr(64+h_idx)}",
                                    element.hydrogen,
                                    new_res,
                                )

                                hs_for_carbon.append(h)

                                new_positions.append(
                                    Vec3(*hpos)
                                )

                            chain_h_atoms.append(
                                hs_for_carbon
                            )

                    if new_nh_pos is not None:

                        new_nh = new_topology.addAtom(
                            "HN",
                            element.hydrogen,
                            new_res,
                        )

                        new_positions.append(
                            Vec3(*new_nh_pos)
                        )

                if (
                    c_terminal_amd
                    and old_atom == c_atom
                ):
                    new_terminal_c = new_atom

    # ========================================================
    # Existing bonds
    # ========================================================

    for bond in old_topology.bonds():

        a, b = bond

        if a in remove_atoms or b in remove_atoms:
            continue

        new_topology.addBond(
            atom_map[a],
            atom_map[b],
        )

    # ========================================================
    # N-acyl bonds
    # ========================================================

    new_topology.addBond(
        new_n,
        cap_c,
    )

    new_topology.addBond(
        cap_c,
        cap_o,
    )

    if cap_formyl_h is not None:

        new_topology.addBond(
            cap_c,
            cap_formyl_h,
        )

    else:

        new_topology.addBond(
            cap_c,
            chain_atoms[0],
        )

        for i in range(
            len(chain_atoms) - 1
        ):
            new_topology.addBond(
                chain_atoms[i],
                chain_atoms[i + 1],
            )

        for carbon, hydrogens in zip(
            chain_atoms,
            chain_h_atoms,
        ):
            for h in hydrogens:
                new_topology.addBond(
                    carbon,
                    h,
                )

    if new_nh is not None:
        new_topology.addBond(
            new_n,
            new_nh,
        )

    # ========================================================
    # C-terminal amide bonds
    # ========================================================

    if c_terminal_amd:

        new_topology.addBond(
            new_terminal_c,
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
        type=int,
        required=True,
    )

    args = parser.parse_args()

    row = get_row(args.task_id)

    peptide_id = row["peptide_id"].strip().lower()
    sequence = row["sequence"].strip().upper()

    acyl_code = row["acyl_code"].strip()
    acyl_carbons = int(
        row["acyl_carbons"]
    )

    c_term = row["c_terminus"].strip()
    c_terminal_amd = c_term == "AMD"

    charge = int(row["charge"])
    multiplicity = int(row["multiplicity"])

    cif_file = Path(
        row["af3_model_cif"]
    )

    outdir = OUTPUT_ROOT / peptide_id

    complete = outdir / "_PREP_COMPLETE"

    if complete.exists():
        print(
            f"{peptide_id}: already prepared"
        )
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

    topology, positions = modify_structure(
        fixer.topology,
        fixer.positions,
        acyl_carbons=acyl_carbons,
        c_terminal_amd=c_terminal_amd,
    )

    final_atoms = sum(
        1 for _ in topology.atoms()
    )

    # Saturated N-acyl group adds net (3*n - 2)
    # atoms after replacing the standard protonated
    # N terminus with the neutral amide.
    #
    # Optional C-terminal amidation adds +2 atoms.
    expected_delta = (
        3 * acyl_carbons - 2
    )

    if c_terminal_amd:
        expected_delta += 2

    if final_atoms != (
        standard_atoms + expected_delta
    ):
        raise RuntimeError(
            f"Unexpected atom-count change: "
            f"{standard_atoms} -> {final_atoms}; "
            f"expected +{expected_delta}"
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
            f"n_terminus={acyl_code} "
            f"c_terminus={c_term or 'standard'}"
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
                f"n_acyl_task_id={args.task_id}",
                f"id={peptide_id}",
                f"sequence={sequence}",
                f"length={len(sequence)}",
                f"charge={charge}",
                f"multiplicity={multiplicity}",
                f"n_terminus={acyl_code}",
                f"acyl_carbons={acyl_carbons}",
                f"c_terminus={c_term or 'standard'}",
                "chemistry=n_acyl",
                f"standard_atoms={standard_atoms}",
                f"final_atoms={final_atoms}",
                f"source={cif_file}",
            ]
        )
        + "\n"
    )

    complete.touch()

    print("=" * 72)
    print("N-acyl peptide preparation")
    print("=" * 72)
    print(f"Task:           {args.task_id}")
    print(f"ID:             {peptide_id}")
    print(f"Sequence:       {sequence}")
    print(f"N terminus:     {acyl_code}")
    print(
        f"C terminus:     "
        f"{c_term or 'standard'}"
    )
    print(f"Acyl carbons:   {acyl_carbons}")
    print(f"Charge:         {charge:+d}")
    print(f"Standard atoms: {standard_atoms}")
    print(f"Final atoms:    {final_atoms}")
    print(
        f"Expected delta: +{expected_delta}"
    )
    print()
    print("N-ACYL PREP SUCCESS")


if __name__ == "__main__":
    main()
