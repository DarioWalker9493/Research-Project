#!/usr/bin/env python3

"""Merge and independently validate production GFN2-xTB feature tables."""

import gzip
import hashlib
import json
import shutil
import tempfile

from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd


D = Path("dataset/xtb/singlepoint")
R = D / "qc/electronic_features/full"
P = R / "extraction_manifest.csv"
F = D / "features"

EXPECTED = 8982

EXPECTED_MANIFEST = (
    "11b7587209c23b7acfddffc9358b97c1c56f8b2aa2328af89f275febb6689ffb"
)

paths = [
    "molecular/molecular_features.csv",
    "orbitals/orbital_features.csv.gz",
    "atomic/atomic_features.csv.gz",
    "bonds/mayer_bond_orders.csv.gz",
]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()


def read(path):

    table = pd.read_csv(path)

    check(
        not table.isna().any().any(),
        f"Missing values: {path}",
    )

    check(
        np.isfinite(
            table.select_dtypes("number").to_numpy()
        ).all(),
        f"Non-finite values: {path}",
    )

    return table


def audit(directory, expected):

    q = pd.read_csv(
        directory / "extraction_qc.csv"
    ).set_index(
        "peptide_id",
        verify_integrity=True,
    )

    m, o, a, b = [
        read(directory / Path(s).name)
        for s in paths
    ]

    check(
        [len(t.columns) for t in (m, o, a, b)]
        == [60, 7, 11, 7],
        "Unexpected feature schema",
    )

    m = m.set_index(
        "peptide_id",
        verify_integrity=True,
    )

    check(
        m.index.equals(expected.index)
        and q.index.equals(expected.index),
        "Peptide IDs or order mismatch",
    )

    check(
        q.status.eq("PASS").all()
        and q.error.isna().all(),
        "Extraction QC incomplete",
    )

    for col in [
        "task_id",
        "selected_attempt",
        "atom_count",
    ]:

        check(
            q[col].equals(expected[col]),
            f"QC mismatch: {col}",
        )

    for col in [
        "charge",
        "atom_count",
        "multiplicity",
    ]:

        check(
            m[col].equals(expected[col]),
            f"Molecular mismatch: {col}",
        )

    check(
        np.allclose(
            m.final_energy_Eh,
            expected.final_energy_Eh,
            rtol=0,
            atol=1e-8,
        ),
        "Final energy mismatch",
    )

    check(
        m.dipole_origin.eq("CENTER_OF_MASS").all(),
        "Unexpected dipole origin",
    )

    check(
        q.max_orbital_difference_Eh.between(
            0, 2e-6
        ).all(),
        "Orbital energy mismatch",
    )

    groups = []

    for table, col in zip(
        [o, a, b],
        ["orbital_count", "atom_count", "bond_count"],
    ):

        group = table.groupby(
            "peptide_id",
            sort=False,
        )

        check(
            group.size().equals(q[col]),
            f"Record count mismatch: {col}",
        )

        groups.append(group.indices)

    # Individual peptide validation.

    for pid, row in m.iterrows():

        u, v, w = [
            table.iloc[indices[pid]]
            for table, indices in zip(
                [o, a, b], groups
            )
        ]

        j = np.arange(len(u))
        e = u.energy_eV.to_numpy()
        h = int(row.homo_index)

        check(
            len(u) == row.orbital_count == row.basis_count
            and h == row.homo_index
            and h + 1 == row.lumo_index
            and 10 <= h
            and h + 11 < len(u)
            and (u.orbital_index == j).all()
            and (u.relative_to_homo == j-h).all()
            and u.occupation.between(0, 2).all()
            and row.electron_count_definition == "VALENCE_ELECTRONS"
            and row.electron_count == row.valence_electron_count
            and row.electron_count == 2*(h+1)
            and abs(row.electron_count -
                    expected.loc[pid, "valence_electron_count"]) < 1e-8
            and (2-u.occupation.iloc[:h+1]).sum() <= 0.01
            and u.occupation.iloc[h+1:].sum() <= 0.01
            and abs(u.occupation.iloc[h] -
                    row.homo_occupation) < 1e-8
            and abs(u.occupation.iloc[h+1] -
                    row.lumo_occupation) < 1e-8
            and (~u.occupation.isin([0.0, 2.0])).sum()
                == row.fractional_orbital_count
            and u.spin.eq("alpha").all()
            and abs(u.occupation.sum()-row.electron_count) < 1e-4
            and np.allclose(
                e,
                u.energy_Eh * 27.211386245988,
                rtol=0,
                atol=1e-8,
            ),
            pid + " orbital integrity",
        )

        check(
            abs(
                e[h+1] - e[h] - row.homo_lumo_gap_eV
            ) < 1e-8
            and row.homo_lumo_gap_eV >= 0
            and e[:h+1].max() <= e[h] + 1e-6
            and e[h+1:].min() >= e[h+1] - 1e-6
            and all(
                abs(
                    e[h-k] - row[f"homo_minus_{k}_eV"]
                ) < 1e-8
                and abs(
                    e[h+1+k] - row[f"lumo_plus_{k}_eV"]
                ) < 1e-8
                for k in range(11)
            ),
            pid + " frontier orbitals",
        )

        check(
            (v.atom_index == np.arange(len(v))).all()
            and v.nuclear_charge.sum() - row.charge
            == row.electron_count
            and all(
                abs(
                    v[x+"_charge"].sum() - row.charge
                ) < 1e-4
                for x in ["mulliken", "loewdin"]
            ),
            pid + " atomic integrity",
        )

        ij = w[["atom_i", "atom_j"]].to_numpy()

        check(
            ij.dtype.kind in "iu"
            and ij.min() >= 0
            and ij.max() < len(v)
            and (ij[:, 0] != ij[:, 1]).all()
            and len(
                set(map(tuple, np.sort(ij, axis=1)))
            ) == len(w)
            and (
                v.element.to_numpy()[ij]
                == w[["element_i", "element_j"]].to_numpy()
            ).all()
            and (
                w.mayer_bond_order.abs()
                >= w.print_threshold - 1e-8
            ).all(),
            pid + " Mayer bond integrity",
        )

        check(
            (w.mayer_bond_order < 0).sum()
            == expected.loc[pid, "negative_mayer_entries"],
            pid + " signed Mayer bond count",
        )

        check(
            np.allclose(w.print_threshold, 0.1, rtol=0, atol=1e-8),
            pid + " Mayer print threshold",
        )

    check(
        q.max_occupation_difference.between(0, 5.1e-5).all(),
        "Orbital occupation mismatch",
    )

    for col in (
        "gbw_bytes", "valence_electron_count", "bond_count"
    ):
        check(
            q[col].equals(expected[col]),
            f"Upstream QC mismatch: {col}",
        )

    return [len(t) for t in [m, o, a, b]]


def stream(path, mode):

    if path.suffix == ".gz":
        return gzip.open(
            path, mode, compresslevel=3
        )

    return path.open(mode)


def main():

    check(
        not F.exists(),
        "Final features directory already exists",
    )

    manifest = sha(P)

    check(
        any(
            line.split(maxsplit=1) == [
                manifest, str(P)
            ]
            for line in (R / "SHA256SUMS").read_text().splitlines()
        ),
        "Production manifest checksum mismatch",
    )

    for line in (R / "SHA256SUMS").read_text().splitlines():

        digest, name = line.split(maxsplit=1)

        check(
            sha(Path(name)) == digest,
            f"Production input changed: {name}",
        )

    plan = pd.read_csv(P).set_index(
        "peptide_id",
        verify_integrity=True,
    )

    check(
        len(plan) == EXPECTED
        and set(plan.shard) == set(range(32)),
        "Production population mismatch",
    )

    check(
        plan.status.eq("PASS").all(),
        "Invalid upstream GFN2-xTB status",
    )

    tmp = Path(
        tempfile.mkdtemp(
            dir=D,
            prefix=".features_",
        )
    )

    print("===== GLOBAL FEATURE QC =====")
    print("Staging:", tmp)
    print("Expected peptides:", EXPECTED)
    print("Manifest SHA256:", manifest)

    meta = tmp / "manifests"
    meta.mkdir()

    shutil.copyfile(P, meta / P.name)

    totals = np.zeros(4, dtype=int)

    hashes = [
        hashlib.sha256()
        for _ in paths
    ]

    headers = {}
    sources = []

    with ExitStack() as stack:

        outputs = []

        for name in paths:

            (tmp / name).parent.mkdir()

            outputs.append(
                stack.enter_context(
                    stream(tmp / name, "wb")
                )
            )

        for k in range(32):

            attempts = list(
                (R / f"shard_{k:02d}").glob("attempt_*")
            )

            check(
                len(attempts) == 1,
                f"Unexpected attempt count: shard {k}",
            )

            d = attempts[0]

            print(
                f"\nSTART SHARD {k:02d}",
                d,
                flush=True,
            )

            check(
                (d / "_COMPLETE").is_file(),
                f"Incomplete shard: {k}",
            )

            files = set()

            for line in (
                d / "SHA256SUMS"
            ).read_text().splitlines():

                digest, name = line.split(maxsplit=1)

                check(
                    Path(name).name == name
                    and sha(d / name) == digest,
                    f"Checksum mismatch: {d / name}",
                )

                files.add(name)

            required = {
                "summary.json",
                "extraction_qc.csv",
                *(Path(s).name for s in paths),
            }

            check(
                required <= files,
                f"Missing verified outputs: {k}",
            )

            info = json.loads(
                (d / "summary.json").read_text()
            )

            batch = plan[plan.shard == k]

            check(
                info["shard"] == k
                and info["status"] == "PASS"
                and info["passed"] == info["total"] == len(batch)
                and info["review"] == 0
                and info["manifest_sha256"] == manifest
                and info["script_sha256"] == sha(
                    Path(__file__).with_name(
                        "production_xtb_electronic_features.py"
                    )
                )
                and info["helper_sha256"] == sha(
                    Path(__file__).with_name("xtb_wavefunction.py")
                ),
                f"Invalid shard summary: {k}",
            )

            sources.append(
                dict(
                    info,
                    checksums_sha256=sha(d / "SHA256SUMS"),
                )
            )

            counts = audit(d, batch)

            totals += counts

            print(
                f"QC PASS | peptides={counts[0]} "
                f"orbitals={counts[1]} "
                f"atoms={counts[2]} "
                f"bonds={counts[3]}",
                flush=True,
            )

            # Copy original CSV records without numerical
            # reserialization or precision loss.

            for name, out, digest in zip(
                paths, outputs, hashes
            ):

                with stream(
                    d / Path(name).name, "rb"
                ) as src:

                    head = src.readline()

                    check(
                        head == headers.setdefault(name, head),
                        f"CSV header mismatch: {name}",
                    )

                    if k == 0:
                        out.write(head)
                        digest.update(head)

                    while block := src.read(2**20):

                        out.write(block)
                        digest.update(block)

    # Re-read merged files and compare their decompressed
    # contents against the corresponding source records.

    for name, digest in zip(paths, hashes):

        with stream(tmp / name, "rb") as src:

            result = hashlib.sha256()

            while block := src.read(2**20):
                result.update(block)

            check(
                result.digest() == digest.digest(),
                f"Merged content mismatch: {name}",
            )

        print(
            "MERGE INTEGRITY PASS:",
            name,
            flush=True,
        )

    check(
        totals[0] == EXPECTED and totals[2] == 3012016,
        "Final population mismatch",
    )

    for key in (
        "script_sha256",
        "helper_sha256",
    ):

        check(
            len({s[key] for s in sources}) == 1,
            f"Inconsistent provenance: {key}",
        )

    summary = {
        "status": "PASS",
        "production_population": EXPECTED,
        "method": "Native-GFN2-xTB",
        "solvent": "ALPB(Water)",
        "electron_count_definition": "VALENCE_ELECTRONS",
        "frontier_definition": "NOMINAL_SINGLET_ELECTRON_COUNT",
        "occupation_tolerance_e": 0.01,
        "charge_tolerance_e": 0.0001,
        "verified_shards": len(sources),
        "molecular_records": int(totals[0]),
        "orbital_records": int(totals[1]),
        "atomic_records": int(totals[2]),
        "bond_records": int(totals[3]),
        "manifest_sha256": manifest,
        "script_sha256": sha(Path(__file__)),
        "output_bytes": {
            name: (tmp / name).stat().st_size
            for name in paths
        },
    }

    (meta / "qc_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    (meta / "sources.json").write_text(
        json.dumps(sources, indent=2) + "\n"
    )

    files = sorted(
        f for f in tmp.rglob("*")
        if f.is_file()
    )

    (meta / "SHA256SUMS").write_text(
        "".join(
            f"{sha(f)}  {f.relative_to(tmp)}\n"
            for f in files
        )
    )

    check(
        not F.exists(),
        "Target directory already exists",
    )

    tmp.rename(F)

    print(json.dumps(summary, indent=2))

    print("GLOBAL_FEATURE_TABLE_QC: PASS")
    print("XTB_FEATURE_RELEASE: PASS")


if __name__ == "__main__":
    main()
