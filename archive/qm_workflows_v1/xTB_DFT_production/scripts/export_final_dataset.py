#!/usr/bin/env python3

"""Select and export the frozen Dataset v1 xTB population.

Existing production outputs and Global Chemistry-QC remain unchanged.
"""

import argparse
import json
import re
import shutil

from pathlib import Path
from collections import Counter, defaultdict

import global_qc as qc
import audit_exotic41_xtb_final_v1 as exotic_qc


ROOT = qc.ROOT
ART = qc.ART

DEST = ROOT / "dataset/xtb"

CHOICES = {
    "DBAASPR_1019":  "fullmsa_0005",
    "DBAASPR_1059":  "fullmsa_0015",
    "DBAASPR_11075": "fullmsa_0020",
    "DBAASPR_12230": "fullmsa_0030",
    "DBAASPR_12231": "fullmsa_0031",
    "DBAASPR_1499":  "fullmsa_0089",
    "DBAASPS_1086":  "fullmsa_0588",
    "DBAASPS_13161": "fullmsa_0654",
    "DBAASPS_17220": "fullmsa_0741",
    "DBAASPS_19683": "fullmsa_0832",
    "DBAASPS_25088": "fullmsa_1052",
    "DBAASPS_350":   "fullmsa_1081",
}

STEREO_HOLD = {"DBAASPS_24572"}

PASS_STATUSES = {
    "QC_PASS",
    "QC_PASS_INHERITED",
}

REPORT_STATUSES = {
    "ORCA_CONVERGED_CHEMISTRY_QC_PENDING",
    "ORCA_LOOSEOPT_CONVERGED_CHEMISTRY_QC_PENDING",
    "XTB_CONVERGED_CHEMISTRY_QC_PENDING",
    "XTB_CONVERGED_QC_PASS",
}


def need(condition, message):

    if not condition:
        raise ValueError(message)


def path(value):

    return ROOT / value


def digest(p):

    need(p.is_file(), f"Missing file: {p}")

    return qc.sha(p)


def index_manifest(filename):

    rows = qc.table(ART / filename)

    result = {
        r["peptide_id"].lower(): r
        for r in rows
    }

    need(
        len(result) == len(rows),
        f"Duplicate IDs: {filename}",
    )

    return result


def select_population():

    qc.verify_checksums(qc.OUT)

    peptides = qc.table(
        qc.OUT / "peptide_qc.csv"
    )

    candidates = qc.table(
        qc.OUT / "candidate_qc.csv"
    )

    eligible = {
        r["peptide_id"]
        for r in peptides
        if r["af3_screen_status"] == "SCREEN_PASS"
        and r["status"] == "HAS_QC_PASS_CANDIDATE"
    }

    need(len(eligible) == 8983, "Population changed")

    grouped = defaultdict(list)

    for row in candidates:

        if (
            row["peptide_id"] in eligible
            and row["status"] in PASS_STATUSES
        ):
            grouped[row["peptide_id"]].append(row)

    selected = []

    for pid, rows in sorted(grouped.items()):

        if pid in STEREO_HOLD:
            continue

        if len(rows) == 1:

            chosen = dict(rows[0])
            rule = "SINGLE_PASS_CANDIDATE"

        else:

            matches = [
                r for r in rows
                if r["case_id"] == CHOICES[pid]
                and Path(r["geometry_path"]).name == "orca.xyz"
            ]

            need(
                len(matches) == 1,
                f"Ambiguous selection: {pid}",
            )

            chosen = dict(matches[0])

            rule = (
                "ORCA_MINIMUM_COMPARABLE_ENERGY"
                if len({
                    r["case_id"] for r in rows
                }) > 1
                else "ORCA_IMPLEMENTATION_PREFERENCE"
            )

        chosen["selection_rule"] = rule
        chosen["passing_candidate_count"] = len(rows)

        selected.append(chosen)

    need(len(selected) == 8982, "Selection count changed")

    return selected


def load_evidence():

    evidence = {
        "crash": index_manifest(
            "orca_crash_recovery_manifest.csv"
        ),
        "audit": index_manifest(
            "recovery_audit_19516671.csv"
        ),
        "frames": index_manifest(
            "completed_frames_19516671.csv"
        ),
    }

    tasks = exotic_qc.verified_csv(
        exotic_qc.MANIFEST, 36
    )

    recovery_tasks = exotic_qc.verified_csv(
        exotic_qc.REC_MANIFEST, 4
    )

    evidence["exotic_tasks"] = tasks + recovery_tasks

    return evidence


def historical_frame(row, evidence):

    pid = row["peptide_id"].lower()

    crash = evidence["crash"][pid]
    audit = evidence["audit"][pid]
    frame = evidence["frames"][pid]

    for key in (
        "recovery_id",
        "source_task_id",
        "charge",
        "natoms",
    ):

        need(
            crash[key] == audit[key] == frame[key],
            f"Historical manifest mismatch: {key}",
        )

    need(
        audit["slurm_state"] == "COMPLETED"
        and audit["exit_code"] == "0:0"
        and audit["complete_marker"] == "1"
        and audit["failed_marker"] == "0"
        and not audit["anomalies"],
        "Historical ORCA execution not verified",
    )

    need(
        frame["classification"]
        == "ORCA_MARKER_CONVERGED_LAST_TRAJ_FRAME"
        and frame["partial_trailing_frame"].lower() == "false"
        and not frame["error"],
        "Invalid historical frame classification",
    )

    xyz = path(row["geometry_path"])

    need(
        path(frame["output_xyz"]).resolve() == xyz.resolve()
        and frame["last_frame_sha256"] == digest(xyz),
        "Historical output mismatch",
    )

    original = path(frame["source_trajectory"]).parent

    need(
        (original / "_ORCA_XTB_COMPLETE").is_file()
        and not (original / "_ORCA_XTB_FAILED").exists(),
        "Historical completion marker mismatch",
    )

    need(
        int(frame["natoms"]) == int(row["atom_count"]),
        "Historical atom count mismatch",
    )

    need(
        int(frame["charge"]) == int(row["charge"])
        and int(row["multiplicity"]) == 1,
        "Historical charge/spin mismatch",
    )

    # The original ORCA crash-recovery runner explicitly
    # used the manifest charge and singlet multiplicity.

    return {
        "charge": int(frame["charge"]),
        "multiplicity": 1,
        "method": "ORCA_NATIVE_GFN2_XTB_ALPB_WATER",
        "release_evidence": "RECONCILED_HISTORICAL_FRAME",
        "evidence_folder": str(original),
        "evidence_log": "",
    }


def exotic_parameters(row, evidence):

    pid = row["peptide_id"].lower()

    matches = [
        r for r in evidence["exotic_tasks"]
        if r["peptide_id"].lower() == pid
    ]

    need(matches, "Exotic task missing")

    parameters = {
        (int(r["charge"]), int(r["multiplicity"]))
        for r in matches
    }

    need(
        len(parameters) == 1,
        "Ambiguous exotic charge/multiplicity",
    )

    charge, multiplicity = next(iter(parameters))

    reports = [
        r for r in qc.table(
            ART / "exotic41_xtb_final_qc_v1.csv"
        )
        if r["peptide_id"].lower() == pid
        and path(r["output_dir"]).resolve()
        == path(row["geometry_path"]).parent.resolve()
    ]

    need(
        len(reports) == 1,
        "Exotic independent QC record missing",
    )

    report = reports[0]

    need(
        report["status"] == "CHEMISTRY_QC_PASS"
        and int(report["issue_count"]) == 0
        and report["optimized_sha256"]
        == row["geometry_sha256"],
        "Exotic chemistry evidence mismatch",
    )

    need(
        digest(path(report["input_xyz"]))
        == report["input_sha256"],
        "Exotic input hash mismatch",
    )

    need(
        digest(path(row["geometry_path"]).parent / "input.xyz")
        == report["input_sha256"],
        "Exotic archived input hash mismatch",
    )

    return charge, multiplicity


def recorded_parameters(folder, text):

    charges = set()
    multiplicities = set()

    for name in (
        "runtime.txt",
        "metadata.txt",
        "provenance.txt",
    ):

        p = folder / name

        if not p.is_file():
            continue

        content = p.read_text(errors="replace")

        for value in re.findall(
            r"(?im)^\s*charge\s*=\s*([+-]?\d+)\s*$",
            content,
        ):
            charges.add(int(value))

        for value in re.findall(
            r"(?im)^\s*multiplicity\s*=\s*(\d+)\s*$",
            content,
        ):
            multiplicities.add(int(value))

    command_lines = [
        line for line in text.splitlines()
        if "program call" in line.lower()
    ]

    command_json = folder / "command.json"

    if command_json.is_file():

        command = qc.read_json(command_json)

        if isinstance(command, list):
            command_lines.append(
                " ".join(map(str, command))
            )

    for command in command_lines:

        for value in re.findall(
            r"--chrg\s+([+-]?\d+)",
            command,
        ):
            charges.add(int(value))

        for value in re.findall(
            r"--uhf\s+(\d+)",
            command,
        ):
            multiplicities.add(int(value) + 1)

    return charges, multiplicities


def inspect_xtb(row, xyz, charge, multiplicity):

    folder = xyz.parent

    logs = [
        folder / name
        for name in (
            "xtb_opt.out",
            "xtb.out",
        )
        if (folder / name).is_file()
    ]

    need(logs, "xTB optimization log missing")

    log = logs[0]

    text = log.read_text(errors="replace")

    for name in ("xtb_opt.err", "xtb.err"):

        p = folder / name

        if p.is_file():
            text += "\n" + p.read_text(errors="replace")

    need(
        re.search(
            r"GFN2[-\s]+xTB",
            text,
            re.I,
        ),
        "GFN2-xTB method not established",
    )

    need(
        re.search(
            r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED",
            text,
            re.I,
        )
        and "normal termination of xtb" in text.lower(),
        "xTB convergence not established",
    )

    need(
        not re.search(
            r"FAILED TO CONVERGE GEOMETRY"
            r"|geometry optimization did not converge"
            r"|abnormal termination of xtb",
            text,
            re.I,
        ),
        "Conflicting xTB failure signal",
    )

    if row.get("optimization_log_sha256"):

        need(
            digest(log) == row["optimization_log_sha256"],
            "Original optimization log changed",
        )

    charges, spins = recorded_parameters(folder, text)

    need(
        charges == {charge},
        f"xTB charge evidence: {charges}, expected {charge}",
    )

    need(
        spins == {multiplicity},
        f"xTB multiplicity evidence: {spins}, expected {multiplicity}",
    )

    return {
        "charge": charge,
        "multiplicity": multiplicity,
        "method": "STANDALONE_GFN2_XTB",
        "release_evidence": "DIRECT_XTB_LOG_AND_PARAMETERS",
        "evidence_folder": str(folder),
        "evidence_log": str(log),
    }


def inspect_orca(row, xyz, charge, multiplicity):

    folder = xyz.parent
    stage_folder = folder

    report_path = folder / "result.json"

    if report_path.is_file():

        report = qc.read_json(report_path)

        need(
            report["status"] in REPORT_STATUSES,
            "ORCA production report not successful",
        )

        need(
            report["peptide_id"].lower()
            == row["peptide_id"].lower(),
            "ORCA report identity mismatch",
        )

        need(
            int(report["charge"]) == charge
            and int(report["multiplicity"]) == multiplicity,
            "ORCA report charge/spin mismatch",
        )

        expected_hash = (
            report.get("selected_looseopt_sha256")
            or report.get("optimized_xyz_sha256")
        )

        need(
            expected_hash == digest(xyz),
            "ORCA result geometry hash mismatch",
        )

        source_hash = (
            report.get("source_xyz_sha256")
            or report.get("source_sha256")
            or report.get("original_sha256")
        )

        if source_hash and row.get("reference_xyz_sha256"):

            need(
                source_hash == row["reference_xyz_sha256"],
                "ORCA reference input hash mismatch",
            )

        if xyz.name == "orca_looseopt.xyz":

            stage_folder = folder / "looseopt_300K"

            stages = [
                s for s in report.get("stages", [])
                if s.get("name") == "looseopt_300K"
            ]

            need(
                len(stages) == 1,
                "LooseOpt stage missing",
            )

            stage = stages[0]

            need(
                stage["status"] == "COMPLETED"
                and int(stage["exit_code"]) == 0
                and stage["output_sha256"] == expected_hash,
                "LooseOpt stage evidence mismatch",
            )

            need(
                digest(path(stage["output_file"]))
                == expected_hash,
                "LooseOpt stage geometry changed",
            )

        elif report.get("optimized_xyz_stage"):

            stage_folder = (
                folder / report["optimized_xyz_stage"]
            )

    inp = stage_folder / "orca.inp"
    log = stage_folder / "orca.out"

    need(
        inp.is_file() and log.is_file(),
        f"ORCA input/log missing: {stage_folder}",
    )

    input_text = inp.read_text()
    text = log.read_text(errors="replace")

    need(
        "NATIVE-GFN2-XTB" in input_text.upper()
        and re.search(
            r"ALPB\s*\(\s*WATER\s*\)",
            input_text,
            re.I,
        ),
        "ORCA method/solvation mismatch",
    )

    match = re.search(
        r"(?im)^\s*\*\s*xyz(?:file)?\s+"
        r"([+-]?\d+)\s+(\d+)",
        input_text,
    )

    need(
        match is not None,
        "ORCA charge/spin input missing",
    )

    need(
        tuple(map(int, match.groups()))
        == (charge, multiplicity),
        "Actual ORCA input charge/spin mismatch",
    )

    need(
        "ORCA TERMINATED NORMALLY" in text
        and re.search(
            r"OPTIMIZATION HAS CONVERGED",
            text,
            re.I,
        ),
        "ORCA convergence not established",
    )

    return {
        "charge": charge,
        "multiplicity": multiplicity,
        "method": "ORCA_NATIVE_GFN2_XTB_ALPB_WATER",
        "release_evidence": "DIRECT_ORCA_LOG_AND_INPUT",
        "evidence_folder": str(stage_folder),
        "evidence_log": str(log),
    }


def inspect(row, evidence):

    xyz = path(row["geometry_path"])

    need(
        digest(xyz) == row["geometry_sha256"],
        "Selected geometry hash changed",
    )

    elements, coords = qc.read_xyz(xyz)

    need(
        len(elements) == int(row["atom_count"]),
        "Selected geometry atom count mismatch",
    )

    for field in (
        "reference_xyz",
        "reference_pdb",
        "topology_json",
    ):

        if row.get(field):

            need(
                digest(path(row[field]))
                == row[field + "_sha256"],
                f"Reference changed: {field}",
            )

    if row["status"] == "QC_PASS_INHERITED":

        charge, multiplicity = exotic_parameters(
            row, evidence
        )

    else:

        charge = int(row["charge"])
        multiplicity = int(row["multiplicity"])

    if xyz.name == "final_from_traj.xyz":

        record = historical_frame(row, evidence)

    elif xyz.name.startswith("orca"):

        record = inspect_orca(
            row, xyz, charge, multiplicity
        )

    else:

        record = inspect_xtb(
            row, xyz, charge, multiplicity
        )

    return {
        **row,
        **record,
        "provenance_status": "PASS",
    }


def copy_verified(source, destination):

    destination.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    need(
        not destination.exists(),
        f"Destination exists: {destination}",
    )

    shutil.copy2(source, destination)

    need(
        digest(source) == digest(destination),
        f"Copy checksum mismatch: {destination}",
    )


def export_dataset(records):

    need(
        not DEST.exists(),
        f"Dataset already exists: {DEST}",
    )

    stage = DEST.parent / ".xtb_export_in_progress"

    need(
        not stage.exists(),
        f"Existing staging directory: {stage}",
    )

    stage.mkdir(parents=True)

    for name in (
        "structures",
        "topology",
        "outputs",
        "features",
        "qc",
    ):
        (stage / name).mkdir()

    manifests = []

    for i, row in enumerate(records, 1):

        pid = row["peptide_id"]

        source = path(row["geometry_path"])

        target = (
            stage / "structures" / f"{pid}.xyz"
        )

        copy_verified(source, target)

        topology_dir = stage / "topology" / pid

        for field, filename in (
            ("reference_xyz", "reference.xyz"),
            ("reference_pdb", "reference.pdb"),
            ("topology_json", "reference_topology.json"),
        ):

            if row.get(field):

                copy_verified(
                    path(row[field]),
                    topology_dir / filename,
                )

        # Preserve native output files and provenance.
        # Do not copy large trajectories or restart files.

        folders = {
            "production": source.parent,
            "optimization": path(row["evidence_folder"]),
        }

        if folders["production"] == folders["optimization"]:
            folders.pop("optimization")

        output_files = (
            "input.xyz",
            "orca.inp",
            "orca.out",
            "orca.err",
            "result.json",
            "runtime.txt",
            "metadata.txt",
            "provenance.txt",
            "command.json",
            "xtb_opt.out",
            "xtb_opt.err",
            "xtb.out",
            "xtb.err",
            "xtb_sp.out",
            "charges",
            "wbo",
            "xtbtopo.mol",
            "reference.sdf",
        )

        for label, folder in folders.items():

            for name in output_files:

                p = folder / name

                if p.is_file():

                    copy_verified(
                        p,
                        stage / "outputs" / pid / label / name,
                    )

        record = dict(row)

        record["dataset_geometry"] = (
            f"structures/{pid}.xyz"
        )

        record["final_geometry_selected"] = True

        record["dft_release"] = "YES"

        manifests.append(record)

        if i % 1000 == 0:
            print("EXPORTED:", i, flush=True)

    qc.write_csv(
        stage / "manifest.csv",
        manifests,
    )

    # Archive the frozen Global-QC evidence.

    for name in (
        "candidate_qc.csv",
        "peptide_qc.csv",
        "summary.json",
        "SHA256SUMS",
    ):

        copy_verified(
            qc.OUT / name,
            stage / "qc/global_qc_v1" / name,
        )

    for name in (
        "orca_crash_recovery_manifest.csv",
        "recovery_audit_19516671.csv",
        "completed_frames_19516671.csv",
        "exotic41_xtb_final_qc_v1.csv",
    ):

        copy_verified(
            ART / name,
            stage / "qc/production_evidence" / name,
        )

    summary = {
        "dataset_version": "v1",
        "original_population": 10354,
        "af3_screen_pass_required": True,
        "opened_cycles_excluded": True,
        "selected_peptides": len(manifests),
        "unspecified_stereochemistry_hold": sorted(
            STEREO_HOLD
        ),
        "global_qc_sha256": digest(
            qc.OUT / "candidate_qc.csv"
        ),
        "exporter_sha256": digest(Path(__file__)),
        "further_xtb_recovery": False,
    }

    (stage / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    (stage / ".gitignore").write_text(
        "/structures/\n"
        "/topology/\n"
        "/outputs/\n"
        "/features/\n"
    )

    with (stage / "SHA256SUMS").open("x") as handle:

        for p in sorted(stage.rglob("*")):

            if p.is_file() and p != stage / "SHA256SUMS":

                handle.write(
                    f"{digest(p)}  {p.relative_to(stage)}\n"
                )

    qc.verify_checksums(stage)

    stage.rename(DEST)

    print("DATASET_EXPORTED:", DEST)


def main():

    parser = argparse.ArgumentParser()

    mode = parser.add_mutually_exclusive_group(
        required=True
    )

    mode.add_argument(
        "--check",
        action="store_true",
    )

    mode.add_argument(
        "--export",
        action="store_true",
    )

    args = parser.parse_args()

    qc.load_context()

    selected = select_population()

    evidence = load_evidence()

    passed = []
    issues = defaultdict(list)

    print("SELECTED:", len(selected))

    for i, row in enumerate(selected, 1):

        try:

            passed.append(
                inspect(row, evidence)
            )

        except Exception as exc:

            issues[str(exc)].append(
                row["peptide_id"]
            )

        if i % 1000 == 0:
            print("CHECKED:", i, flush=True)

    print("\n===== FINAL EXPORT CHECK =====")

    print("SELECTED:", len(selected))
    print("PROVENANCE_PASS:", len(passed))
    print("PROVENANCE_REVIEW:", len(selected) - len(passed))

    for key, value in Counter(
        r["release_evidence"]
        for r in passed
    ).most_common():

        print(key, value)

    print("\n===== REVIEW DETAILS =====")

    for reason, ids in issues.items():

        print(len(ids), reason)
        print("  EXAMPLES:", ", ".join(ids[:5]))

    if args.check:

        print("\nREAD_ONLY; NO_FILES_MODIFIED")

    elif issues:

        raise RuntimeError(
            "Export blocked by unresolved provenance"
        )

    else:

        export_dataset(passed)


if __name__ == "__main__":
    main()
