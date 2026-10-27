#!/usr/bin/env python3
"""Read-only chemistry and geometry QC for exotic43 peptides.

Only explicitly defined chemistry is supported.
No xTB, no optimization, no modification of source files.
"""

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path(__file__).resolve().parents[4]

COHORT = (
    ROOT / "artifacts/qm_xtb_recovery_20261009/"
    "exotic43_chemistry_cohort_v1.csv"
)

DEFAULT_PREP = (
    ROOT / "data/qm/msa_free/exotic6_prepared_v1"
)

# Expand only after defining and validating new chemistry.
SUPPORTED = {
    ("NONE", "OMe"),
    ("NONE", "OBzl"),
    ("NONE", "NME"),
    ("ACT", "NME"),
}

AA3 = dict(zip(
    "ACDEFGHIKLMNPQRSTVWY",
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU "
    "MET ASN PRO GLN ARG SER THR VAL TRP TYR".split()
))


def read_cohort():
    with COHORT.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    ids = [r["peptide_id"] for r in rows]

    if len(rows) != 43 or len(set(ids)) != 43:
        raise RuntimeError("Frozen exotic43 cohort mismatch")

    if any(r["qm_eligible"] != "False" for r in rows):
        raise RuntimeError("Unexpected QM eligibility change")

    return {r["peptide_id"]: r for r in rows}


def expected_reference(seq, ncap, ccap):
    """Build independent RDKit molecular reference."""

    if (ncap, ccap) not in SUPPORTED:
        raise ValueError("Unsupported chemistry pattern")

    # Histidine protonation and cysteine/disulfide
    # connectivity need separate definitions.
    if any(x in seq for x in "HC"):
        raise ValueError(
            "Histidine/cysteine chemistry not defined"
        )

    mol = Chem.MolFromSequence(seq)

    if mol is None:
        raise ValueError("Invalid peptide sequence")

    rw = Chem.RWMol(mol)

    # RDKit MolFromSequence uses reversed CG1/CG2 atom
    # names for isoleucine relative to PDB/OpenMM.
    # Correct reference nomenclature, not molecular bonds.
    for atom in rw.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if info is None:
            continue
        if info.GetResidueName().strip() != "ILE":
            continue

        name = info.GetName().strip()
        if name == "CG1":
            info.SetName(" CG2")
        elif name == "CG2":
            info.SetName(" CG1")

    def find(res, name):
        xs = [
            a for a in rw.GetAtoms()
            if a.GetPDBResidueInfo()
            and a.GetPDBResidueInfo().GetResidueNumber() == res
            and a.GetPDBResidueInfo().GetName().strip() == name
        ]

        if len(xs) != 1:
            raise ValueError(
                f"Reference atom {res}:{name}: "
                f"expected 1, found {len(xs)}"
            )

        return xs[0]

    def put(sym, res, name, aromatic=False):
        a = Chem.Atom(sym)
        a.SetMonomerInfo(
            Chem.AtomPDBResidueInfo(
                atomName=name,
                residueNumber=res
            )
        )
        a.SetIsAromatic(aromatic)
        return rw.AddAtom(a)

    # Explicit reference protonation.
    for res, letter in enumerate(seq, 1):
        for aa, name, q in (
            ("K", "NZ", 1),
            ("R", "NH1", 1),
            ("D", "OD2", -1),
            ("E", "OE2", -1),
        ):
            if letter == aa:
                find(res, name).SetFormalCharge(q)

    if ncap == "NONE":
        find(1, "N").SetFormalCharge(1)

    elif ncap == "ACT":
        n = find(1, "N").GetIdx()

        c = put("C", 1, "AC")
        o = put("O", 1, "AO")
        methyl = put("C", 1, "C1")

        rw.AddBond(n, c, Chem.BondType.SINGLE)
        rw.AddBond(c, o, Chem.BondType.DOUBLE)
        rw.AddBond(c, methyl, Chem.BondType.SINGLE)

    last = len(seq)
    oxt = find(last, "OXT").GetIdx()

    if ccap in ("OMe", "OBzl"):
        name = "MT" if ccap == "OMe" else "BZ0"
        cap_c = put("C", last, name)

        rw.AddBond(
            oxt, cap_c, Chem.BondType.SINGLE
        )

        if ccap == "OBzl":
            ring = [
                put("C", last, f"BZ{i}", aromatic=True)
                for i in range(1, 7)
            ]

            rw.AddBond(
                cap_c, ring[0], Chem.BondType.SINGLE
            )

            for i in range(6):
                rw.AddBond(
                    ring[i],
                    ring[(i + 1) % 6],
                    Chem.BondType.AROMATIC
                )

    elif ccap == "NME":
        rw.RemoveAtom(oxt)

        c = find(last, "C").GetIdx()
        n = put("N", last, "NT")
        methyl = put("C", last, "MT")

        rw.AddBond(c, n, Chem.BondType.SINGLE)
        rw.AddBond(n, methyl, Chem.BondType.SINGLE)

    ref = rw.GetMol()
    Chem.SanitizeMol(ref)

    return Chem.AddHs(ref)


def pdb_atoms(path):
    atoms = []
    residues = []
    seen = {}

    for line in path.read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue

        ident = (
            line[21],
            line[22:26],
            line[26]
        )

        if ident not in seen:
            seen[ident] = len(seen) + 1
            residues.append(line[17:20].strip())

        el = line[76:78].strip().capitalize()

        if el not in ("C", "N", "O", "S", "H"):
            raise ValueError(
                f"Invalid PDB element: {el!r}"
            )

        atoms.append((
            seen[ident],
            line[12:16].strip(),
            el,
            tuple(
                float(line[k:k+8])
                for k in (30, 38, 46)
            )
        ))

    if not atoms:
        raise ValueError("Empty PDB")

    return atoms, residues


def xyz_atoms(path):
    lines = path.read_text().splitlines()
    n = int(lines[0])

    vals = [
        line.split()
        for line in lines[2:]
        if line.strip()
    ]

    if n != len(vals):
        raise ValueError("XYZ atom count mismatch")

    return [
        (
            r[0].capitalize(),
            tuple(map(float, r[1:4]))
        )
        for r in vals
    ]


def verify(row, prepared_root):
    pid = row["peptide_id"]
    seq = row["sequence"]

    ncap = row["n_terminus"] or "NONE"
    ccap = row["c_terminus"] or "NONE"

    folder = prepared_root / pid

    needed = [
        folder / f"{pid}_pH7.4.pdb",
        folder / f"{pid}_pH7.4.xyz",
        folder / "metadata.json",
        folder / "charge.txt",
        folder / "multiplicity.txt",
        folder / "_PREP_COMPLETE",
    ]

    if not all(p.is_file() for p in needed):
        return {
            "peptide_id": pid,
            "status": "STRUCTURE_NOT_PREPARED",
            "missing": [
                p.name for p in needed if not p.is_file()
            ],
        }

    errors = []

    def check(ok, message):
        if not ok:
            errors.append(message)

    ref = expected_reference(seq, ncap, ccap)
    actual, residues = pdb_atoms(needed[0])
    xyz = xyz_atoms(needed[1])

    meta = json.loads(
        (folder / "metadata.json").read_text()
    )

    check(
        tuple(
            meta.get(k)
            for k in (
                "peptide_id",
                "sequence",
                "n_terminus",
                "c_terminus"
            )
        ) == (pid, seq, ncap, ccap),
        "Metadata mismatch"
    )

    check(
        len(actual) == len(xyz) == ref.GetNumAtoms(),
        "Total atom count mismatch"
    )

    check(
        residues == [AA3[a] for a in seq],
        "Residue sequence mismatch"
    )

    check(
        Counter(a[2] for a in actual)
        == Counter(
            a.GetSymbol() for a in ref.GetAtoms()
        ),
        "Elemental formula mismatch"
    )

    # PDB versus XYZ consistency.
    if len(actual) == len(xyz):
        check(
            all(
                a[2] == x[0]
                for a, x in zip(actual, xyz)
            ),
            "XYZ/PDB atom ordering mismatch"
        )

        max_delta = max(
            (
                math.dist(a[3], x[1])
                for a, x in zip(actual, xyz)
            ),
            default=0
        )

        check(
            max_delta < 0.015,
            "XYZ/PDB coordinate mismatch"
        )

    # Independent reference atom inventory.
    ref_heavy = {}
    ref_h = Counter()

    for a in ref.GetAtoms():
        if a.GetSymbol() != "H":
            info = a.GetPDBResidueInfo()
            key = (
                info.GetResidueNumber(),
                info.GetName().strip()
            )

            check(
                key not in ref_heavy,
                f"Duplicate reference atom {key}"
            )
            ref_heavy[key] = a.GetIdx()

        else:
            parent = a.GetNeighbors()[0]
            info = parent.GetPDBResidueInfo()
            ref_h[info.GetResidueNumber()] += 1

    actual_heavy = {}
    actual_h = Counter()
    all_keys = set()

    for res, name, el, pos in actual:
        key = (res, name)

        check(
            key not in all_keys,
            f"Duplicate PDB atom {key}"
        )

        all_keys.add(key)

        if el == "H":
            actual_h[res] += 1
        else:
            actual_heavy[key] = (el, pos)

    check(
        set(actual_heavy) == set(ref_heavy),
        "Heavy atom identifiers differ: "
        f"missing={sorted(set(ref_heavy)-set(actual_heavy))[:8]} "
        f"extra={sorted(set(actual_heavy)-set(ref_heavy))[:8]}"
    )

    check(
        actual_h == ref_h,
        "Hydrogen counts per residue differ: "
        f"actual={dict(actual_h)} "
        f"reference={dict(ref_h)}"
    )

    # Charge and multiplicity.
    expected_q = sum(
        a.GetFormalCharge()
        for a in ref.GetAtoms()
    )

    check(
        int((folder / "charge.txt").read_text())
        == expected_q
        == meta.get("charge"),
        f"Charge mismatch, expected {expected_q}"
    )

    check(
        int(
            (folder / "multiplicity.txt").read_text()
        ) == 1,
        "Unexpected spin multiplicity"
    )

    # Expected heavy-atom bond distances.
    idx_keys = {
        v: k for k, v in ref_heavy.items()
    }

    neighbours = defaultdict(set)
    bad_bonds = []

    for bond in ref.GetBonds():
        a = bond.GetBeginAtomIdx()
        b = bond.GetEndAtomIdx()

        if a not in idx_keys or b not in idx_keys:
            continue

        k1 = idx_keys[a]
        k2 = idx_keys[b]

        neighbours[k1].add(k2)
        neighbours[k2].add(k1)

        if k1 in actual_heavy and k2 in actual_heavy:
            d = math.dist(
                actual_heavy[k1][1],
                actual_heavy[k2][1]
            )

            if not 1.05 <= d <= 2.15:
                bad_bonds.append(
                    f"{k1}-{k2}: {d:.2f} A"
                )

    check(
        not bad_bonds,
        f"Bond-length outliers: {bad_bonds[:8]}"
    )

    # Nonbonded heavy atom clashes.
    heavy = list(actual_heavy.items())
    clashes = []

    for i, (k1, (_, p1)) in enumerate(heavy):
        near = {k1} | neighbours[k1]

        for nb in neighbours[k1]:
            near.update(neighbours[nb])

        for k2, (_, p2) in heavy[i+1:]:
            if k2 in near:
                continue

            d = math.dist(p1, p2)

            if d < 1.65:
                clashes.append(
                    f"{k1}-{k2}: {d:.2f} A"
                )

    check(
        not clashes,
        f"Nonbonded heavy clashes: {clashes[:8]}"
    )

    # Hydrogen geometry.
    heavy_positions = [
        p for _, p in actual_heavy.values()
    ]

    unanchored_h = 0

    for _, _, el, p in actual:
        if el != "H":
            continue

        d = min(
            math.dist(p, hp)
            for hp in heavy_positions
        )

        if not 0.70 <= d <= 1.35:
            unanchored_h += 1

    check(
        unanchored_h == 0,
        f"Unanchored hydrogens: {unanchored_h}"
    )

    # Benzyl aromatic ring planarity.
    ring_plane = None

    if ccap == "OBzl" and all(
        (len(seq), f"BZ{i}") in actual_heavy
        for i in range(1, 7)
    ):
        pts = [
            actual_heavy[
                (len(seq), f"BZ{i}")
            ][1]
            for i in range(1, 7)
        ]

        def minus(a, b):
            return tuple(
                a[i] - b[i]
                for i in range(3)
            )

        u = minus(pts[1], pts[0])
        v = minus(pts[2], pts[0])

        normal = (
            u[1]*v[2] - u[2]*v[1],
            u[2]*v[0] - u[0]*v[2],
            u[0]*v[1] - u[1]*v[0]
        )

        magnitude = math.sqrt(
            sum(x*x for x in normal)
        )

        if magnitude >= 1e-8:
            ring_plane = max(
                abs(
                    sum(
                        x*y for x, y in zip(
                            minus(p, pts[0]), normal
                        )
                    )
                ) / magnitude
                for p in pts
            )

        check(
            ring_plane is not None
            and ring_plane < 0.15,
            "OBzl aromatic ring nonplanar"
        )

    return {
        "peptide_id": pid,
        "status": "PASS" if not errors else "FAIL",
        "n_terminus": ncap,
        "c_terminus": ccap,
        "formula": rdMolDescriptors.CalcMolFormula(ref),
        "atom_count": len(actual),
        "charge": expected_q,
        "ring_max_out_of_plane_A": ring_plane,
        "issues": errors,
        "scope": (
            "Reference atom identity, formula and geometry "
            "checks; not a complete bond-order proof"
        ),
    }


def main():
    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--ids", nargs="+",
        help="Specific frozen cohort peptide IDs"
    )
    parser.add_argument(
        "--all", action="store_true",
        help="Inventory all 43 including unresolved chemistry"
    )
    parser.add_argument(
        "--prepared-root",
        type=Path,
        default=DEFAULT_PREP
    )
    parser.add_argument(
        "--report",
        type=Path,
        help="Optional immutable JSON report path"
    )

    args = parser.parse_args()

    if args.ids and args.all:
        parser.error(
            "Choose --ids or --all, not both"
        )

    cohort = read_cohort()

    if args.ids:
        ids = list(dict.fromkeys(args.ids))

        unknown = sorted(set(ids) - set(cohort))
        if unknown:
            parser.error(
                f"IDs outside frozen cohort: {unknown}"
            )

    elif args.all:
        ids = list(cohort)

    else:
        ids = [
            pid for pid, row in cohort.items()
            if (
                row["n_terminus"] or "NONE",
                row["c_terminus"] or "NONE"
            ) in SUPPORTED
        ]

    results = []

    for pid in ids:
        row = cohort[pid]
        pattern = (
            row["n_terminus"] or "NONE",
            row["c_terminus"] or "NONE"
        )

        if pattern not in SUPPORTED:
            result = {
                "peptide_id": pid,
                "status": "CHEMISTRY_UNRESOLVED",
                "n_terminus": pattern[0],
                "c_terminus": pattern[1],
            }

        else:
            try:
                result = verify(
                    row, args.prepared_root
                )
            except Exception as exc:
                result = {
                    "peptide_id": pid,
                    "status": "FAIL",
                    "issues": [
                        f"{type(exc).__name__}: {exc}"
                    ],
                }

        results.append(result)

        issues = "; ".join(
            result.get("issues", [])[:2]
        )

        print(
            f"{result['status']:26s} "
            f"{pid:17s} "
            f"N={pattern[0]} C={pattern[1]} "
            f"{issues}",
            flush=True
        )

    counts = dict(
        Counter(
            r["status"] for r in results
        )
    )

    print(
        "EXOTIC_CHEMISTRY_QC_SUMMARY",
        counts
    )

    # No report is written during normal test runs.
    if args.report:
        if not args.report.parent.is_dir():
            parser.error(
                "Report directory does not exist"
            )

        # Exclusive creation prevents overwriting
        # an existing audit artifact.
        with args.report.open(
            "x", encoding="utf-8"
        ) as f:
            json.dump(
                {
                    "source_cohort": str(COHORT),
                    "prepared_root": str(
                        args.prepared_root
                    ),
                    "checked": len(results),
                    "counts": counts,
                    "results": results,
                    "limitations": [
                        "No xTB calculation",
                        "No geometry optimization",
                        "No exact bond-order reconstruction "
                        "from PDB/XYZ",
                    ],
                },
                f,
                indent=2
            )
            f.write("\n")

        print("REPORT", args.report)

    if args.ids or not args.all:
        if any(
            r["status"] != "PASS"
            for r in results
        ):
            raise SystemExit(1)

    elif any(
        r["status"] == "FAIL"
        for r in results
    ):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
