#!/usr/bin/env python3
"""Isolated 3D preparation of six exotic peptides; no xTB run."""

import csv
import json
import math
from pathlib import Path

from pdbfixer import PDBFixer
from openmm import Vec3, unit
from openmm.app import PDBFile, Topology, element
from prepare_one_terminal_n_acyl import modify_structure as add_n_acyl

ROOT = Path(__file__).resolve().parents[4]
COHORT = ROOT / "artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv"
OUT = ROOT / "data/qm/msa_free/exotic6_prepared_v1"
PH = 7.4

TARGETS = {
    "dbaasps_12462": ("NONE", "OBzl", "RWRW"),
    "dbaasps_12464": ("NONE", "OMe", "WRWR"),
    "dbaasps_12465": ("NONE", "OMe", "WWR"),
    "dbaasps_13733": ("NONE", "OMe", "KWKSFIKKLTTAVKKVLTTGLPALIS"),
    "dbaasps_18183": ("NONE", "NME", "KKLIKKILKIL"),
    "dbaasps_3344": ("ACT", "NME", "LRALLRALLRAL"),
}

AA3 = dict(zip(
    "ACDEFGHIKLMNPQRSTVWY",
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split()
))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))

def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))

def mul(a, n):
    return tuple(x * n for x in a)

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))

def cross(a, b):
    return (
        a[1]*b[2]-a[2]*b[1],
        a[2]*b[0]-a[0]*b[2],
        a[0]*b[1]-a[1]*b[0],
    )

def norm(a):
    return math.sqrt(dot(a, a))

def uv(a):
    n = norm(a)
    if n < 1e-9:
        raise ValueError("Degenerate geometry")
    return mul(a, 1/n)

def perp(axis, ref):
    v = sub(ref, mul(axis, dot(axis, ref)))
    if norm(v) < 1e-8:
        t = (1., 0., 0.) if abs(axis[0]) < .8 else (0., 1., 0.)
        v = cross(axis, t)
    return uv(v)


def methyl_h(c, neighbor, prefix):
    toward = uv(sub(neighbor, c))
    v = perp(toward, (1., 0., 0.))
    w = uv(cross(toward, v))
    out = []

    for i in range(3):
        phi = i * 2 * math.pi / 3
        direction = add(
            mul(toward, -1/3),
            mul(
                add(mul(v, math.cos(phi)), mul(w, math.sin(phi))),
                math.sqrt(8/9)
            )
        )
        out.append((
            f"{prefix}{i+1}",
            element.hydrogen,
            add(c, mul(direction, 1.09))
        ))
    return out


def methylene_h(c, a, b):
    u, v = uv(sub(a, c)), uv(sub(b, c))
    mid = uv(add(u, v))
    side = uv(cross(u, v))
    factor = (1/3) / dot(u, mid)

    return [
        add(c, mul(uv(add(
            mul(mid, -factor),
            mul(side, sign * math.sqrt(1-factor*factor))
        )), 1.09))
        for sign in (1, -1)
    ]


def cap_geometry(code, p, phi):
    """Return cap atoms and bonds in Angstrom coordinates."""

    c, o, oxt = p["C"], p["O"], p["OXT"]
    outward = uv(sub(oxt, c))
    v = perp(outward, sub(o, oxt))
    w = uv(cross(outward, v))
    vphi = add(mul(v, math.cos(phi)), mul(w, math.sin(phi)))

    atoms, bonds = [], []

    def new(name, elem, pos):
        atoms.append((name, elem, pos))

    def bond(a, b):
        bonds.append((a, b))

    if code in ("OMe", "OBzl"):
        direction = add(
            mul(outward, -math.cos(math.radians(116))),
            mul(vphi, math.sin(math.radians(116)))
        )
        first = add(
            oxt,
            mul(direction, 1.43 if code == "OMe" else 1.45)
        )

        if code == "OMe":
            new("MT", element.carbon, first)
            bond("OXT", "MT")

            for h, elem, pt in methyl_h(first, oxt, "HM"):
                new(h, elem, pt)
                bond("MT", h)

        else:
            new("BZ0", element.carbon, first)
            bond("OXT", "BZ0")

            side = perp(direction, sub(oxt, c))
            toward_o = uv(sub(oxt, first))
            aryl_dir = add(
                mul(toward_o, math.cos(math.radians(109.5))),
                mul(side, math.sin(math.radians(109.5)))
            )

            ring0 = add(first, mul(aryl_dir, 1.50))
            center = add(ring0, mul(aryl_dir, 1.39))
            ring_perp = perp(aryl_dir, direction)

            for i in range(6):
                angle = i * math.pi / 3
                radial = add(
                    mul(aryl_dir, -math.cos(angle)),
                    mul(ring_perp, math.sin(angle))
                )
                pos = add(center, mul(radial, 1.39))
                new(f"BZ{i+1}", element.carbon, pos)

                if i > 0:
                    hpos = add(
                        pos,
                        mul(uv(sub(pos, center)), 1.08)
                    )
                    new(f"ZBH{i+1}", element.hydrogen, hpos)
                    bond(f"BZ{i+1}", f"ZBH{i+1}")

            bond("BZ0", "BZ1")
            for i in range(1, 6):
                bond(f"BZ{i}", f"BZ{i+1}")
            bond("BZ6", "BZ1")

            for i, pt in enumerate(
                methylene_h(first, oxt, ring0), 1
            ):
                new(f"ZC{i}", element.hydrogen, pt)
                bond("BZ0", f"ZC{i}")

    elif code == "NME":
        n = add(c, mul(outward, 1.33))
        toward_c = uv(sub(c, n))
        plane = perp(toward_c, sub(o, n))

        dch3 = add(
            mul(toward_c, math.cos(2*math.pi/3)),
            mul(plane, -math.sin(2*math.pi/3))
        )
        dh = add(
            mul(toward_c, math.cos(2*math.pi/3)),
            mul(plane, math.sin(2*math.pi/3))
        )

        methyl = add(n, mul(dch3, 1.45))

        new("NT", element.nitrogen, n)
        new("HN", element.hydrogen, add(n, mul(dh, 1.01)))
        new("MT", element.carbon, methyl)

        bond("C", "NT")
        bond("NT", "HN")
        bond("NT", "MT")

        for h, elem, pt in methyl_h(methyl, n, "HM"):
            new(h, elem, pt)
            bond("MT", h)

    else:
        raise ValueError(f"Unsupported C cap: {code}")

    return atoms, bonds


def replace_cap(top, positions, code):
    chains = list(top.chains())
    assert len(chains) == 1, "Expected one chain"

    last = list(chains[0].residues())[-1]
    old_atoms = list(top.atoms())

    pos = {
        a: tuple(getattr(v, k) for k in ("x", "y", "z"))
        for a, v in zip(
            old_atoms,
            positions.value_in_unit(unit.angstrom)
        )
    }

    last_names = {a.name: a for a in last.atoms()}
    assert all(
        n in last_names for n in ("C", "O", "OXT")
    ), "Incomplete C-terminal atoms"

    adj = {a: set() for a in old_atoms}
    for a, b in top.bonds():
        adj[a].add(b)
        adj[b].add(a)

    oxt = last_names["OXT"]
    removed = {
        x for x in adj[oxt]
        if x.element == element.hydrogen
    }

    if code == "NME":
        removed.add(oxt)

    base_p = {
        n: pos[a] for n, a in last_names.items()
        if n in ("C", "O", "OXT")
    }

    # Reconstruct erroneous ester OXT geometry from
    # the existing carbonyl C, O and backbone CA.
    # Applicable to both methyl and benzyl esters.
    # No other atoms are modified.
    oxt_repair = {"applied": False}

    if code in ("OMe", "OBzl"):
        c = base_p["C"]
        o = base_p["O"]
        ca = pos[last_names["CA"]]
        oxt = last_names["OXT"]

        original = norm(sub(pos[oxt], c))

        if not 1.25 <= original <= 1.50:
            u_o = uv(sub(o, c))
            u_ca = uv(sub(ca, c))

            outward = uv(
                mul(add(u_o, u_ca), -1.0)
            )

            repaired = add(
                c, mul(outward, 1.34)
            )

            # Both the original atom map and the cap
            # generator must use the repaired geometry.
            pos[oxt] = repaired
            base_p["OXT"] = repaired

            oxt_repair = {
                "applied": True,
                "original_C_OXT_A": round(original, 4),
                "repaired_C_OXT_A": round(
                    norm(sub(repaired, c)), 4
                ),
                "method": "planar_carbonyl_bisector",
            }

    best = None

    for phi in (
        [0] if code == "NME"
        else [i * math.pi / 6 for i in range(12)]
    ):
        atoms, bonds = cap_geometry(code, base_p, phi)

        new_heavy = [
            p for name, el, p in atoms
            if el != element.hydrogen
        ]
        original_heavy = [
            p for a, p in pos.items()
            if a not in removed
            and a.element != element.hydrogen
            and a not in (
                last_names["C"], last_names["O"], oxt
            )
        ]

        nearest = min(
            (
                norm(sub(x, y))
                for x in new_heavy
                for y in original_heavy
            ),
            default=99.
        )

        if best is None or nearest > best[0]:
            best = (nearest, atoms, bonds, phi)

    nearest, atoms, bonds, phi = best
    assert nearest >= 1.10, (
        f"Added heavy-atom clash: {nearest:.2f} A"
    )

    fresh = Topology()
    mapping = {}
    new_positions = []
    new_names = {}

    for chain in top.chains():
        ch = fresh.addChain(chain.id)

        for res in chain.residues():
            nr = fresh.addResidue(
                res.name, ch,
                id=res.id,
                insertionCode=res.insertionCode
            )

            for atom in res.atoms():
                if atom in removed:
                    continue

                na = fresh.addAtom(
                    atom.name, atom.element, nr
                )
                mapping[atom] = na
                new_positions.append(
                    Vec3(*mul(pos[atom], .1))
                )

            if res == last:
                for name, el, p in atoms:
                    assert name not in (
                        a.name for a in res.atoms()
                    ), f"Duplicate atom name: {name}"

                    new_names[name] = fresh.addAtom(
                        name, el, nr
                    )
                    new_positions.append(
                        Vec3(*mul(p, .1))
                    )

    for a, b in top.bonds():
        if a not in removed and b not in removed:
            fresh.addBond(mapping[a], mapping[b])

    lookup = {
        n: mapping[a]
        for n, a in last_names.items()
        if a not in removed
    }
    lookup.update(new_names)

    for a, b in bonds:
        fresh.addBond(lookup[a], lookup[b])

    return (
        fresh,
        unit.Quantity(new_positions, unit.nanometer),
        {
            "added_atoms": [n for n, _, _ in atoms],
            "added_bonds": bonds,
            "removed_atoms": [a.name for a in removed],
            "min_new_vs_old_heavy_distance_A": round(
                nearest, 3
            ),
            "cap_orientation_rad": round(phi, 5),
            "ester_oxt_geometry_repair": oxt_repair,
        }
    )


def check(top, sequence, n_cap, c_cap, charge):
    chains = list(top.chains())
    assert len(chains) == 1

    residues = list(chains[0].residues())
    assert len(residues) == len(sequence), (
        "Residue count mismatch"
    )
    assert [
        r.name for r in residues
    ] == [
        AA3[x] for x in sequence
    ], "Sequence mismatch"

    atoms = list(top.atoms())
    adj = {a: set() for a in atoms}

    for a, b in top.bonds():
        adj[a].add(b)
        adj[b].add(a)

    def named(res, name):
        found = [
            a for a in res.atoms()
            if a.name == name
        ]
        assert len(found) == 1, (
            f"Atom {name} absent or duplicated"
        )
        return found[0]

    n = named(residues[0], "N")
    nh = sum(
        a.element == element.hydrogen
        for a in adj[n]
    )
    assert nh == (1 if n_cap == "ACT" else 3), (
        f"N-terminal H count={nh}"
    )

    last = residues[-1]
    c = named(last, "C")
    o = named(last, "O")
    assert o in adj[c]

    if c_cap == "NME":
        assert not any(
            a.name == "OXT" for a in last.atoms()
        ), "OXT still present"

        nt = named(last, "NT")
        mt = named(last, "MT")
        assert {
            c, mt, named(last, "HN")
        } == adj[nt]
        assert len(adj[mt]) == 4

    else:
        oxt = named(last, "OXT")
        assert c in adj[oxt]
        assert len(adj[oxt]) == 2

        if c_cap == "OMe":
            assert named(last, "MT") in adj[oxt]
        else:
            assert named(last, "BZ0") in adj[oxt]
            assert all(
                len(adj[named(last, f"BZ{i}")]) == 3
                for i in range(1, 7)
            )

    if n_cap == "ACT":
        assert any(
            a.element == element.carbon
            and a != named(residues[0], "CA")
            for a in adj[n]
        ), "N-acyl connection missing"

    electrons = sum(
        a.element.atomic_number for a in atoms
    ) - charge

    assert electrons % 2 == 0, (
        "Charge/protonation inconsistent with singlet"
    )
    assert all(a.element is not None for a in atoms)

    return {
        "atoms": len(atoms),
        "hydrogens": sum(
            a.element == element.hydrogen
            for a in atoms
        ),
        "electrons": electrons,
        "n_terminal_hydrogens": nh,
        "multiplicity": 1,
    }


def write_xyz(top, pos, path, pid, charge):
    atoms = list(top.atoms())
    pts = pos.value_in_unit(unit.angstrom)

    with path.open("x") as f:
        f.write(
            f"{len(atoms)}\n"
            f"{pid} charge={charge} multiplicity=1 "
            "capping_QC=pass\n"
        )

        for a, v in zip(atoms, pts):
            f.write(
                f"{a.element.symbol:2s} "
                f"{v.x:16.8f} "
                f"{v.y:16.8f} "
                f"{v.z:16.8f}\n"
            )


def main():
    with COHORT.open(newline="") as f:
        rows = {
            r["peptide_id"]: r
            for r in csv.DictReader(f)
        }

    assert len(TARGETS) == 6
    verified = 0

    for pid, (ncap, ccap, seq) in TARGETS.items():
        r = rows[pid]

        assert (
            r["sequence"],
            r["n_terminus"],
            r["c_terminus"],
        ) == (seq, ncap, ccap)

        assert r["chemistry_exact"] == "False"
        assert r["qm_eligible"] == "False"

        cif = Path(r["af3_model_cif"])
        assert cif.is_file(), str(cif)

        target = OUT / pid

        if target.exists():
            if (target / "_PREP_COMPLETE").is_file():
                m = json.loads(
                    (target / "metadata.json").read_text()
                )
                assert (
                    m["peptide_id"],
                    m["sequence"],
                    m["n_terminus"],
                    m["c_terminus"],
                ) == (pid, seq, ncap, ccap)

                print(f"SKIP validated {pid}")
                verified += 1
                continue

            raise FileExistsError(
                f"Incomplete output; manual review: {target}"
            )

        fixer = PDBFixer(filename=str(cif))
        fixer.findMissingResidues()
        fixer.missingResidues = {}

        fixer.findNonstandardResidues()
        assert not fixer.nonstandardResidues, (
            f"{pid}: unexpected nonstandard residues"
        )

        fixer.removeHeterogens(False)
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(PH)

        top, pos = fixer.topology, fixer.positions

        if ncap == "ACT":
            top, pos = add_n_acyl(
                top, pos,
                acyl_carbons=2,
                c_terminal_amd=False
            )

        top, pos, geometry = replace_cap(
            top, pos, ccap
        )

        # pH 7.4 approximation; six sequences contain
        # no His or other ambiguous ionizable sidechains.
        assert set(seq) <= set(
            "ACDEFGIKLMNPQRSTVWY"
        )

        charge = (
            seq.count("K")
            + seq.count("R")
            - seq.count("D")
            - seq.count("E")
            + (ncap == "NONE")
        )

        qc = check(top, seq, ncap, ccap, charge)

        target.mkdir(parents=True)

        with (
            target / f"{pid}_pH7.4.pdb"
        ).open("x") as f:
            PDBFile.writeFile(
                top, pos, f, keepIds=True
            )

        write_xyz(
            top, pos,
            target / f"{pid}_pH7.4.xyz",
            pid, charge
        )

        (target / "charge.txt").write_text(
            f"{charge}\n"
        )
        (target / "multiplicity.txt").write_text(
            "1\n"
        )

        metadata = {
            "peptide_id": pid,
            "sequence": seq,
            "n_terminus": ncap,
            "c_terminus": ccap,
            "af3_model_cif": str(cif),
            "pH": PH,
            "charge": charge,
            "state": "STRUCTURE_QC_PASS_XTB_NOT_STARTED",
            "source_cohort": str(COHORT),
            "geometry": geometry,
            "qc": qc,
            "notes": (
                "Candidate 3D cap geometry; further "
                "chemical and conformational QC required "
                "before electronic QM."
            ),
        }

        (target / "metadata.json").write_text(
            json.dumps(metadata, indent=2) + "\n"
        )

        (target / "_PREP_COMPLETE").touch()
        verified += 1

        print(
            f"PASS {pid} N={ncap} C={ccap} "
            f"q={charge:+d} atoms={qc['atoms']} "
            f"minsep="
            f"{geometry['min_new_vs_old_heavy_distance_A']:.2f} A"
        )

    assert verified == 6
    print(
        "EXOTIC6_STRUCTURE_PREP_PASS "
        "(6/6; no xTB launched)"
    )


if __name__ == "__main__":
    main()
