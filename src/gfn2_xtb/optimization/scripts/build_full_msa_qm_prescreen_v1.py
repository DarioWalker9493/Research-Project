#!/usr/bin/env python3
"""Full-MSA QM prescreen using existing AF3/GNN QC."""

import argparse
import csv
import hashlib
import io
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]

SOURCE = ROOT / (
    "artifacts/alphafold3/af3_final_qc_manifest.csv"
)

RAW = ROOT / "data/raw/dbaasp/peptides"

OLD_AF3_ROOT = Path(
    "/storage/homefs/dw18d007/alphafold3/output"
)

LOCAL_AF3_ROOT = Path(
    "/data/users/dwalker/alphafold3/output/"
    "full_msa_qm_canonical_v1"
)

OUT = ROOT / (
    "src/qm/xTB_DFT_production/manifests/"
    "full_msa_qm_prescreen_v1.csv"
)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def name(value):
    if isinstance(value, dict):
        return str(value.get("name") or "").strip()
    return str(value or "").strip()


def modified(value):
    return name(value).upper() not in (
        "", "NONE", "UNMODIFIED"
    )


def chemistry_class(raw):
    bonds = raw.get("intrachainBonds") or []

    non_dsb = [
        b for b in bonds
        if name(b.get("type")).upper() != "DSB"
    ]

    if non_dsb:
        return "COMPLEX_INTRACHAIN"

    if (
        raw.get("coordinationBonds")
        or raw.get("interchainBonds")
        or raw.get("unusualAminoAcids")
    ):
        return "SPECIAL_CHEMISTRY"

    if (
        modified(raw.get("nTerminus"))
        or modified(raw.get("cTerminus"))
    ):
        return "TERMINAL_MODIFIED"

    return "UNMODIFIED_DSB_ONLY"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    with SOURCE.open(
        newline="", encoding="utf-8-sig"
    ) as f:
        source_rows = list(csv.DictReader(f))

    full = sorted(
        (
            r for r in source_rows
            if r["af3_mode"] == "full_msa"
        ),
        key=lambda r: r["dbaasp_id"].upper(),
    )

    require(len(full) == 1482, "Full-MSA count mismatch")

    fields = [
        "inventory_id",
        "peptide_id",
        "sequence",
        "chemistry_class",
        "prescreen_status",
        "prescreen_reason",
        "gnn_screen_status",
        "gnn_screen_reasons",
        "af3_confidence_status",
        "af3_geometry_status",
        "af3_geometry_issues",
        "af3_disulfide_topology_status",
        "af3_disulfide_topology_issues",
        "disulfide_bond_count",
        "original_af3_cif",
        "canonical_ibu_cif",
    ]

    selected = []
    groups = Counter()
    decisions = Counter()
    gnn_statuses = Counter()
    problems = []

    seen = set()

    for i, r in enumerate(full):
        pid = r["dbaasp_id"].upper()

        require(pid not in seen, f"Duplicate: {pid}")
        seen.add(pid)

        raw = json.loads(
            (RAW / f"{pid}.json").read_text()
        )

        require(
            str(raw.get("sequence", "")).upper()
            == r["sequence"].upper(),
            f"{pid}: sequence mismatch",
        )

        chem = chemistry_class(raw)
        groups[chem] += 1

        gnn = r["gnn_screen_status"]
        geom = r["af3_geometry_status"]
        topo = r["af3_disulfide_topology_status"]
        conf = r["af3_confidence_status"]

        gnn_statuses[gnn] += 1

        if chem == "COMPLEX_INTRACHAIN":
            status = "HOLD_COMPLEX_CHEMISTRY"
            reason = "additional_intrachain_bonds"

        elif chem == "SPECIAL_CHEMISTRY":
            status = "HOLD_SPECIAL_CHEMISTRY"
            reason = "coordination_or_other_chemistry"

        elif gnn != "SCREEN_PASS":
            status = "HOLD_GNN_SCREEN"
            reason = (
                r["gnn_screen_reasons"]
                or f"gnn_status:{gnn}"
            )

        elif (
            conf != "PASS"
            or geom != "PASS"
            or topo != "DISTANCE_MATCH"
        ):
            # Fail closed, even if a GNN status is
            # accidentally inconsistent.
            status = "HOLD_QC_INCONSISTENCY"
            reason = (
                f"confidence={conf};geometry={geom};"
                f"topology={topo}"
            )

        elif chem == "UNMODIFIED_DSB_ONLY":
            status = "PREP_UNMODIFIED"
            reason = ""

        elif chem == "TERMINAL_MODIFIED":
            status = "PREP_TERMINAL_MODIFIED"
            reason = ""

        else:
            raise RuntimeError(
                f"Unhandled chemistry class: {chem}"
            )

        source = Path(r["af3_model_cif"])

        try:
            rel = source.relative_to(OLD_AF3_ROOT)
        except ValueError:
            raise RuntimeError(
                f"{pid}: unexpected source root {source}"
            )

        canonical = LOCAL_AF3_ROOT / rel

        if not canonical.is_file():
            problems.append(
                (pid, "CANONICAL_CIF_MISSING")
            )
        elif canonical.stat().st_size == 0:
            problems.append(
                (pid, "CANONICAL_CIF_EMPTY")
            )

        decisions[(chem, status)] += 1

        selected.append({
            "inventory_id": i,
            "peptide_id": pid,
            "sequence": r["sequence"],
            "chemistry_class": chem,
            "prescreen_status": status,
            "prescreen_reason": reason,
            "gnn_screen_status": gnn,
            "gnn_screen_reasons":
                r["gnn_screen_reasons"],
            "af3_confidence_status": conf,
            "af3_geometry_status": geom,
            "af3_geometry_issues":
                r["af3_geometry_issues"],
            "af3_disulfide_topology_status": topo,
            "af3_disulfide_topology_issues":
                r["af3_disulfide_topology_issues"],
            "disulfide_bond_count":
                r["disulfide_bond_count"],
            "original_af3_cif": str(source),
            "canonical_ibu_cif": str(canonical),
        })

    require(
        dict(groups) == {
            "UNMODIFIED_DSB_ONLY": 1224,
            "TERMINAL_MODIFIED": 181,
            "COMPLEX_INTRACHAIN": 76,
            "SPECIAL_CHEMISTRY": 1,
        },
        f"Unexpected chemistry groups: {groups}",
    )

    require(
        not problems,
        f"Canonical CIF problems: {problems[:10]}",
    )

    print("=== FULL-MSA GNN/QM PRESCREEN ===")
    print("Total:", len(selected))

    print("\nCHEMISTRY:")
    for k, n in sorted(groups.items()):
        print(f"  {k}: {n}")

    print("\nORIGINAL GNN STATUS:")
    for k, n in sorted(gnn_statuses.items()):
        print(f"  {k}: {n}")

    print("\nQM PREPARATION DECISIONS:")
    for (chem, status), n in sorted(decisions.items()):
        print(f"  {chem} / {status}: {n}")

    print("\nTOTAL BY DECISION:")
    totals = Counter(
        r["prescreen_status"] for r in selected
    )
    for status, n in sorted(totals.items()):
        print(f"  {status}: {n}")

    require(
        sum(totals.values()) == 1482,
        "Inventory coverage mismatch",
    )

    ready = sum(
        n for status, n in totals.items()
        if status.startswith("PREP_")
    )

    print("\nREADY FOR STRUCTURE PREPARATION:", ready)
    print("NOT YET xTB-APPROVED")
    print("CANONICAL_CIF_COVERAGE_PASS: 1482/1482")

    if not args.write:
        print("PREVIEW_ONLY")
        print("NO_FILES_MODIFIED")
        return

    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(
        buffer, fieldnames=fields,
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(selected)
    content = buffer.getvalue().encode()

    digest = hashlib.sha256(content).hexdigest()

    checksum = OUT.with_suffix(".sha256")
    checksum_content = (
        f"{digest}  {OUT.name}\n"
    ).encode()

    for path, payload in (
        (OUT, content),
        (checksum, checksum_content),
    ):
        path.parent.mkdir(
            parents=True, exist_ok=True
        )

        if path.exists():
            require(
                path.read_bytes() == payload,
                f"Refusing overwrite: {path}",
            )
        else:
            path.write_bytes(payload)

    print("\nWRITTEN:")
    print(OUT.relative_to(ROOT))
    print(checksum.relative_to(ROOT))
    print("SHA256:", digest)
    print("NO_AF3_OR_XTB_FILES_MODIFIED")


if __name__ == "__main__":
    main()
