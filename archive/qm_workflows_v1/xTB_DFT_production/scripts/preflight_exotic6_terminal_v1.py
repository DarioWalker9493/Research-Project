#!/usr/bin/env python3
"""Read-only AF3 preflight for six exotic terminally modified peptides."""

import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path(__file__).resolve().parents[4]
ART = ROOT / "artifacts/qm_xtb_recovery_20261009"

COHORT = ART / "exotic43_chemistry_cohort_v1.csv"
OUTPUT = ART / "exotic6_terminal_preflight_v1.json"

EXPECTED = {
    "dbaasps_12462": ("RWRW", "NONE", "OBzl", 3),
    "dbaasps_12464": ("WRWR", "NONE", "OMe", 3),
    "dbaasps_12465": ("WWR", "NONE", "OMe", 2),
    "dbaasps_13733": (
        "KWKSFIKKLTTAVKKVLTTGLPALIS", "NONE", "OMe", 7
    ),
    "dbaasps_18183": ("KKLIKKILKIL", "NONE", "NME", 6),
    "dbaasps_3344": ("LRALLRALLRAL", "ACT", "NME", 3),
}

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
    "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def field(data, name, n, default=None):
    v = data.get("_atom_site." + name)
    if v is None:
        if default is None:
            raise ValueError(f"Missing CIF field: {name}")
        return [default] * n
    if not isinstance(v, list):
        v = [v]
    if len(v) != n:
        raise ValueError(f"Inconsistent CIF field: {name}")
    return v

def inspect_cif(path, expected):
    data = MMCIF2Dict(str(path))
    atom = data["_atom_site.label_atom_id"]
    if not isinstance(atom, list):
        atom = [atom]
    n = len(atom)

    names = field(data, "label_comp_id", n)
    chains = field(data, "label_asym_id", n)
    numbers = field(data, "label_seq_id", n)
    models = field(data, "pdbx_PDB_model_num", n, "1")
    alts = field(data, "label_alt_id", n, ".")
    groups = field(data, "group_PDB", n, "ATOM")
    xyz = [
        field(data, k, n)
        for k in ("Cartn_x", "Cartn_y", "Cartn_z")
    ]

    residues = {}

    for i, name in enumerate(atom):
        if models[i] != "1" or groups[i] != "ATOM":
            continue
        if alts[i] not in (".", "?", "A"):
            continue
        try:
            resid = int(numbers[i])
        except (ValueError, TypeError):
            continue

        key = (chains[i], resid)
        point = np.array(
            [float(xyz[j][i]) for j in range(3)],
            dtype=float
        )
        if not np.isfinite(point).all():
            raise ValueError("Nonfinite coordinates")

        entry = residues.setdefault(
            key, {"name": names[i], "atoms": {}}
        )
        if entry["name"] != names[i]:
            raise ValueError("Inconsistent residue identity")
        if name in entry["atoms"]:
            old = entry["atoms"][name]
            if not np.allclose(old, point, atol=1e-4, rtol=0):
                raise ValueError(f"Conflicting atom: {key} {name}")
        entry["atoms"][name] = point

    if len({k[0] for k in residues}) != 1:
        raise ValueError("Expected one polymer chain")

    ordered = sorted(residues)
    if [key[1] for key in ordered] != list(
        range(1, len(ordered) + 1)
    ):
        raise ValueError("Invalid residue numbering")

    seq = "".join(
        AA3.get(residues[k]["name"], "?")
        for k in ordered
    )
    if seq != expected:
        raise ValueError(f"Sequence mismatch: {seq} != {expected}")

    for key in ordered:
        atoms = residues[key]["atoms"]
        missing = {"N", "CA", "C", "O"} - set(atoms)
        if missing:
            raise ValueError(f"{key}: missing {sorted(missing)}")

    def dist(a, b):
        return float(np.linalg.norm(a - b))

    ca_distances = [
        dist(
            residues[a]["atoms"]["CA"],
            residues[b]["atoms"]["CA"]
        )
        for a, b in zip(ordered[:-1], ordered[1:])
    ]

    if any(not (2.5 <= d <= 4.5) for d in ca_distances):
        raise ValueError("Suspicious sequential CA geometry")

    last = residues[ordered[-1]]["atoms"]
    first = residues[ordered[0]]["atoms"]

    return {
        "residues": len(ordered),
        "first_residue": residues[ordered[0]]["name"],
        "last_residue": residues[ordered[-1]]["name"],
        "first_N_CA_angstrom": round(
            dist(first["N"], first["CA"]), 5
        ),
        "last_CA_C_angstrom": round(
            dist(last["CA"], last["C"]), 5
        ),
        "last_C_O_angstrom": round(
            dist(last["C"], last["O"]), 5
        ),
        "terminal_OXT_present": "OXT" in last,
        "min_sequential_CA_angstrom": round(
            min(ca_distances), 5
        ) if ca_distances else None,
        "max_sequential_CA_angstrom": round(
            max(ca_distances), 5
        ) if ca_distances else None,
    }

def main():
    if OUTPUT.exists():
        raise FileExistsError(f"Immutable output exists: {OUTPUT}")

    with COHORT.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    selected = {
        r["peptide_id"]: r
        for r in rows if r["peptide_id"] in EXPECTED
    }

    if len(selected) != 6 or len(rows) != 43:
        raise ValueError("Unexpected frozen cohort")

    report = {
        "version": 1,
        "cohort_sha256": sha(COHORT),
        "runner_sha256": sha(Path(__file__).resolve()),
        "peptides": [],
    }

    for pid, (seq, nterm, cterm, charge) in EXPECTED.items():
        row = selected[pid]

        if (
            row["sequence"] != seq
            or row["n_terminus"] != nterm
            or row["c_terminus"] != cterm
            or row["chemistry_exact"].lower() != "false"
            or row["qm_eligible"].lower() != "false"
        ):
            raise ValueError(f"Unexpected manifest chemistry: {pid}")

        path = Path(row["af3_model_cif"])
        if not path.is_file():
            raise FileNotFoundError(path)

        item = {
            "peptide_id": pid,
            "sequence": seq,
            "gnn_split": row["gnn_split"],
            "n_terminus": nterm,
            "c_terminus": cterm,
            "provisional_charge": charge,
            "af3_cif": str(path),
            "af3_sha256": sha(path),
            "geometry": inspect_cif(path, seq),
            "status": "BACKBONE_PREFLIGHT_PASS",
            "chemistry_release": "PENDING",
        }

        report["peptides"].append(item)
        print(
            f"PASS {pid:18s} "
            f"N={nterm:5s} C={cterm:5s} "
            f"q={charge:+d}",
            flush=True
        )

    with OUTPUT.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")

    print("\nEXOTIC6_AF3_PREFLIGHT_PASS")
    print("PEPTIDES:", len(report["peptides"]))
    print("OUTPUT:", OUTPUT)

if __name__ == "__main__":
    main()
