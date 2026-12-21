#!/usr/bin/env python3

"""Balanced production extraction of ORCA electronic features."""

import csv
import gzip
import json
import os
import sys

from contextlib import ExitStack
from pathlib import Path

import pilot_electronic_features as p


g = p.gbw
need = p.need
sha = p.sha

base = p.OUT.parent / "full"
plan = base / "extraction_manifest.csv"

source = p.FULL / "global_qc.csv"

N = 32


def context():

    for directory in (p.FULL, p.GBW_PILOT, p.OUT):
        g.verify_qc(directory)

    info = json.loads(
        (p.OUT / "extraction_summary.json").read_text()
    )

    need(
        info["status"] == "PASS"
        and info["feature_pass"] == 12,
        "Electronic feature pilot incomplete",
    )

    need(
        sha(source) == info["global_qc_sha256"],
        "Global QC changed",
    )

    need(
        sha(Path(g.__file__)) == info["helper_sha256"],
        "GBW helper changed",
    )

    ref = g.read_csv(
        p.GBW_PILOT / "gbw_readability.csv"
    )

    refs = {r["peptide_id"]: r for r in ref}

    need(
        len(refs) == 12
        and all(
            r["status"] == "GBW_READABILITY_PASS"
            for r in ref
        ),
        "Invalid GBW pilot",
    )

    rows = g.read_csv(source)

    need(
        len(rows) == len(
            {r["peptide_id"] for r in rows}
        ) == 8982,
        "Population mismatch",
    )

    need(
        len({r["task_id"] for r in rows}) == 8982,
        "Duplicate task IDs",
    )

    loads = [0] * N
    assignments = []

    # Largest files first, assigned to the least loaded shard.

    for r in sorted(
        rows,
        key=lambda x: (
            -int(x["gbw_bytes"]),
            x["peptide_id"],
        ),
    ):

        need(
            r["status"] == "DFT_QC_PASS"
            and int(r["gbw_bytes"]) > 0,
            "Invalid production QC record",
        )

        k = min(
            range(N),
            key=loads.__getitem__,
        )

        loads[k] += int(r["gbw_bytes"])

        assignments.append(
            dict(shard=k, **r)
        )

    return assignments, refs, info, loads


def main():

    rows, refs, info, loads = context()

    # ========================================================
    # Prepare production manifest
    # ========================================================

    if sys.argv[1:] == ["prepare"]:

        base.mkdir(parents=True, exist_ok=False)

        p.write_csv(plan, rows)

        files = [
            plan,
            Path(__file__),
            Path(p.__file__),
            Path(g.__file__),
            source,
        ]

        (base / "SHA256SUMS").write_text(
            "".join(
                f"{sha(f)}  {f.resolve().relative_to(p.ROOT)}\n"
                for f in files
            )
        )

        print("===== PRODUCTION MANIFEST =====")
        print("Population:", len(rows))
        print("Shards:", N)
        print("Total GBW TB:", round(sum(loads)/1e12, 4))

        for k in range(N):

            count = sum(
                r["shard"] == k for r in rows
            )

            print(
                f"Shard {k:02d} | "
                f"peptides={count:4d} | "
                f"GBW={loads[k]/1e9:8.3f} GB"
            )

        print("Minimum GB:", round(min(loads)/1e9, 4))
        print("Maximum GB:", round(max(loads)/1e9, 4))
        print("Manifest SHA256:", sha(plan))

        print("PRODUCTION_MANIFEST: PASS")

        return

    # ========================================================
    # Verify manifest and environment
    # ========================================================

    for line in (base / "SHA256SUMS").read_text().splitlines():

        digest, name = line.split(maxsplit=1)

        need(
            sha(p.ROOT / name) == digest,
            f"Changed production input: {name}",
        )

    need(
        g.read_csv(plan) == [
            dict(r, shard=str(r["shard"]))
            for r in rows
        ],
        "Production manifest mismatch",
    )

    k = int(os.environ["SLURM_ARRAY_TASK_ID"])

    need(0 <= k < N, "Invalid shard")

    need(
        Path("/scratch") in p.SCRATCH.parents
        and p.SCRATCH.is_dir(),
        "Local scratch unavailable",
    )

    need(
        sha(p.ORCA) == info["orca_2mkl_sha256"],
        "ORCA utility changed",
    )

    batch = [
        r for r in rows
        if r["shard"] == k
    ]

    need(bool(batch), "Empty production shard")

    out = (
        base
        / f"shard_{k:02d}"
        / ("attempt_" + os.environ["SLURM_JOB_ID"])
    )

    out.mkdir(parents=True, exist_ok=False)

    # Redirect conversion logs to this production attempt.

    p.OUT = out

    print("UPSTREAM_QC: PASS", flush=True)
    print("Shard:", k, flush=True)
    print("Peptides:", len(batch), flush=True)
    print("GBW GB:", loads[k]/1e9, flush=True)
    print("Output:", out, flush=True)

    qc = []
    writers = {}

    names = [
        "molecular_features.csv",
        "orbital_features.csv.gz",
        "atomic_features.csv.gz",
        "mayer_bond_orders.csv.gz",
    ]

    # ========================================================
    # Streaming feature extraction
    # ========================================================

    with ExitStack() as stack:

        for i, r in enumerate(batch, 1):

            pid = r["peptide_id"]

            print(
                f"START {i}/{len(batch)} {pid}",
                flush=True,
            )

            directory = p.ROOT / r["selected_attempt"]

            rec = {
                "peptide_id": pid,
                "task_id": r["task_id"],
                "selected_attempt": r["selected_attempt"],
                "status": "REVIEW",
                "error": "",
                "orbital_count": "",
                "printed_orbitals": "",
                "max_orbital_difference_Eh": "",
                "atom_count": "",
                "bond_count": "",
            }

            try:

                need(
                    sha(directory / "result.json")
                    == r["result_sha256"],
                    "Result checksum mismatch",
                )

                hashes = json.loads(
                    (directory / "result.json").read_text()
                )["output_sha256"]

                for name in ("input.xyz", "orca.out"):

                    need(
                        sha(directory / name) == hashes[name],
                        name + " checksum mismatch",
                    )

                m, o, a, b, metrics = p.extract(
                    r,
                    refs.get(pid),
                )

            except Exception as exc:

                rec["error"] = (
                    f"{type(exc).__name__}: {exc}"
                )

                print(
                    "REVIEW",
                    pid,
                    rec["error"],
                    flush=True,
                )

            else:

                for name, data in zip(
                    names,
                    ([m], o, a, b),
                ):

                    if name not in writers:

                        if name.endswith(".gz"):

                            handle = gzip.open(
                                out / name,
                                "wt",
                                newline="",
                                compresslevel=3,
                            )

                        else:

                            handle = (out / name).open(
                                "w",
                                newline="",
                            )

                        writer = csv.DictWriter(
                            stack.enter_context(handle),
                            fieldnames=list(data[0]),
                        )

                        writer.writeheader()

                        writers[name] = writer

                    writers[name].writerows(data)

                rec.update(metrics, status="PASS")

                print(
                    f"PASS {pid} "
                    f"orbitals={len(o)} "
                    f"atoms={len(a)} "
                    f"bonds={len(b)}",
                    flush=True,
                )

            qc.append(rec)

    # ========================================================
    # Final shard QC
    # ========================================================

    need(
        len(qc) == len(batch),
        "Shard population mismatch",
    )

    p.write_csv(
        out / "extraction_qc.csv",
        qc,
    )

    bad = sum(
        r["status"] != "PASS"
        for r in qc
    )

    summary = {
        "shard": k,
        "job_id": os.environ["SLURM_JOB_ID"],
        "total": len(qc),
        "review": bad,
        "passed": len(qc) - bad,
        "status": "PASS" if bad == 0 else "REVIEW",
        "manifest_sha256": sha(plan),
        "production_script_sha256": sha(Path(__file__)),
        "extraction_script_sha256": sha(Path(p.__file__)),
        "orca_2mkl_sha256": sha(p.ORCA),
    }

    (out / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    files = sorted(
        f for f in out.iterdir()
        if f.is_file()
    )

    (out / "SHA256SUMS").write_text(
        "".join(
            f"{sha(f)}  {f.name}\n"
            for f in files
        )
    )

    print(json.dumps(summary, indent=2), flush=True)

    if bad:
        raise SystemExit(1)

    (out / "_COMPLETE").touch()

    print("SHARD_EXTRACTION: PASS", flush=True)


if __name__ == "__main__":
    main()
