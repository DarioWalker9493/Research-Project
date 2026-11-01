#!/usr/bin/env python3
"""Independent, read-only QC of repaired I3CA-GY OXT geometry."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[4]
PID = "dbaasps_21386"

MANIFEST = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "exotic41_xtb36_tasks_v1.csv"
)

REPAIR = ROOT / (
    "data/qm/msa_free/exotic_i3ca6_oxt_repair_v1/"
    "dbaasps_21386"
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_xyz(path):
    lines = path.read_text().splitlines()
    n = int(lines[0])
    rows = [line.split() for line in lines[2:]]
    require(len(rows) == n, "XYZ atom count mismatch")

    symbols = [r[0].capitalize() for r in rows]
    xyz = np.array([
        list(map(float, r[1:4])) for r in rows
    ])

    require(np.isfinite(xyz).all(), "Nonfinite coordinates")
    return symbols, xyz


def distance(x, i, j):
    return float(np.linalg.norm(x[i] - x[j]))


def angle(a, b):
    cosine = np.clip(
        np.dot(a, b) /
        (np.linalg.norm(a) * np.linalg.norm(b)),
        -1, 1
    )
    return float(np.degrees(np.arccos(cosine)))


def main():
    with MANIFEST.open(newline="") as f:
        matches = [
            r for r in csv.DictReader(f)
            if r["peptide_id"] == PID
        ]

    require(len(matches) == 1, "Manifest identity mismatch")
    row = matches[0]

    require(
        row["task_id"] == "17"
        and row["sequence"] == "GY"
        and int(row["charge"]) == -1,
        "Frozen task identity mismatch"
    )

    source = ROOT / row["input_xyz"]
    candidate = REPAIR / "repaired_input.xyz"
    report_file = REPAIR / "repair_report.json"
    pdb = source.with_suffix(".pdb")

    for path in (source, candidate, report_file, pdb):
        require(path.is_file(), f"Missing {path}")

    report = json.loads(report_file.read_text())

    require(
        report["peptide_id"] == PID
        and report["repair_type"]
        == "C_TERMINAL_OXT_RECONSTRUCTION"
        and report["charge"] == -1
        and report["multiplicity"] == 1
        and report["atoms"] == 46,
        "Repair provenance mismatch"
    )

    require(
        sha(source) == row["input_sha256"]
        == report["source_sha256"],
        "Original XYZ checksum mismatch"
    )
    require(
        sha(candidate) == report["repaired_xyz_sha256"],
        "Repaired XYZ checksum mismatch"
    )

    symbols_old, original = read_xyz(source)
    symbols_new, repaired = read_xyz(candidate)

    require(
        symbols_old == symbols_new
        and len(symbols_new) == 46,
        "Atom order or count changed"
    )

    pdb_atoms = [
        line for line in pdb.read_text().splitlines()
        if line[:6].strip() in ("ATOM", "HETATM")
    ]

    require(len(pdb_atoms) == 46, "PDB count mismatch")
    require(
        [line[76:78].strip().capitalize()
         for line in pdb_atoms] == symbols_new,
        "PDB/XYZ elements differ"
    )

    def index(name):
        hits = [
            i for i, line in enumerate(pdb_atoms)
            if line[17:20].strip() == "TYR"
            and line[22:26].strip() == "2"
            and line[12:16].strip() == name
        ]
        require(len(hits) == 1, f"Invalid TYR atom {name}")
        return hits[0]

    ca = index("CA")
    c = index("C")
    o = index("O")
    oxt = index("OXT")

    require(
        (o, oxt) == (29, 45)
        and report["modified_atom_index_1based"] == 46,
        "Incorrect repaired atom"
    )

    unchanged = np.arange(46) != oxt

    require(
        np.allclose(
            repaired[unchanged],
            original[unchanged],
            atol=2e-7, rtol=0
        ),
        "Unexpected non-OXT coordinate changes"
    )

    require(
        distance(original, o, oxt) < 0.90,
        "Original defect not reproduced"
    )

    co = distance(repaired, c, o)
    coxt = distance(repaired, c, oxt)
    ooxt = distance(repaired, o, oxt)
    cac = distance(repaired, ca, c)

    ocoxt = angle(
        repaired[o] - repaired[c],
        repaired[oxt] - repaired[c]
    )

    cacoxt = angle(
        repaired[ca] - repaired[c],
        repaired[oxt] - repaired[c]
    )

    heavy_other = [
        i for i, symbol in enumerate(symbols_new)
        if symbol != "H"
        and i not in (c, oxt)
    ]

    clearance = min(
        distance(repaired, oxt, i)
        for i in heavy_other
    )

    require(1.15 <= co <= 1.40, "Invalid C-O")
    require(1.23 <= coxt <= 1.33, "Invalid C-OXT")
    require(1.40 <= cac <= 1.65, "Invalid CA-C")
    require(2.00 <= ooxt <= 2.50, "Invalid O-OXT")
    require(105 <= ocoxt <= 135, "Invalid O-C-OXT angle")
    require(105 <= cacoxt <= 135, "Invalid CA-C-OXT angle")
    require(clearance >= 1.75, "OXT heavy atom clash")

    require(
        abs(ooxt - report["repaired_O_OXT_A"]) < 0.002
        and abs(coxt - report["repaired_C_OXT_A"]) < 0.002,
        "Reported repair geometry mismatch"
    )

    print("I3CA_GY_OXT_INDEPENDENT_QC_PASS")
    print("Peptide:", PID)
    print("Original O-OXT:", round(distance(original,o,oxt),4))
    print("Repaired O-OXT:", round(ooxt,4))
    print("Repaired C-OXT:", round(coxt,4))
    print("O-C-OXT angle:", round(ocoxt,2))
    print("OXT heavy clearance:", round(clearance,3))
    print("Only OXT coordinate changed: PASS")
    print("Original input integrity: PASS")
    print("Repaired input integrity: PASS")
    print("NO_FILES_MODIFIED")
    print("NO_XTB_EXECUTED")


if __name__ == "__main__":
    main()
