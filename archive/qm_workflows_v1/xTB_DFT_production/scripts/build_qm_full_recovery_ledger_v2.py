#!/usr/bin/env python3
"""Read-only QM recovery provenance inventory; writes NEW v2 audit directory only.

Usage (from repository root):
 python src/qm/xTB_DFT_production/scripts/build_qm_full_recovery_ledger_v2.py

Requires HPC-local manifests and outputs. A manifest is evidence of selection,
not evidence of execution. A normal return code is not chemical validation.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

PID = re.compile(r"^dbaasp[a-z]?_\d+$", re.I)
ID_IN_TEXT = re.compile(r"dbaasp[a-z]?_\d+", re.I)
GOOD_MARKERS = (
    "XTB_OPT_CONVERGED", "XTB_CONVERGED", "XTB_COMPLETE", "_XTB_COMPLETE",
    "_XTB_OPT_COMPLETE", "OPT_CONVERGED", "CONVERGED", "OPTIMIZATION_CONVERGED",
)
RUN_EVIDENCE = {"xtb.out", "xtb.err", "xtb_opt.out", "orca.out", "orca.inp", "command.json"}
LOG_FILES = ("xtb.out", "xtb.err", "xtb_opt.out", "xtb_opt.err", "orca.out", "orca.err")


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def csv_read(path: Path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        yield from csv.DictReader(f)


def write_csv(path: Path, rows: list[dict], keys: list[str]):
    with path.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def short_log(path: Path, limit=262144) -> str:
    size = path.stat().st_size
    with path.open("rb") as f:
        if size <= 2 * limit:
            raw = f.read()
        else:
            raw = f.read(limit)
            f.seek(-limit, 2)
            raw += b"\n... MIDDLE OMITTED ...\n" + f.read(limit)
    return raw.decode("utf-8", errors="replace")


def find_pid(path: Path):
    hits = [p for p in path.parts if PID.fullmatch(p)]
    return hits[-1].lower() if hits else None


def meta_text(folder: Path) -> dict:
    result = {}
    path = folder / "metadata.txt"
    if path.is_file():
        for line in path.read_text(errors="replace").splitlines():
            if "=" in line:
                k, v = line.split("=", 1)
                result[k.strip().lower()] = v.strip()
    return result


def inherited_report(folder: Path, stop: Path):
    p = folder
    while p != p.parent and (p == stop or stop in p.parents):
        report = p / "result.json"
        if report.is_file():
            try:
                data = json.loads(report.read_text(errors="replace"))
                return str(report), data
            except (ValueError, OSError):
                return str(report), {}
        p = p.parent
    return "", {}


def stage_info(report: dict, stage: str):
    for key in ("stages", "preoptimizations", "singlepoints"):
        d = report.get(key)
        if isinstance(d, dict) and isinstance(d.get(stage), dict):
            return d[stage]
    if stage in ("gfn2_final", "optimization", "final"):
        d = report.get("final", {})
        if isinstance(d, dict):
            return d
    if report.get("selected_arm") == stage:
        return report
    return {}


def extract_settings(command: str, control: str, inp: str):
    method = "UNKNOWN"
    if re.search(r"native[- ]gfn2[- ]xtb", inp + " " + command, re.I):
        method = "ORCA_NATIVE_GFN2_XTB"
    elif re.search(r"--gfnff\b", command):
        method = "GFN_FF"
    elif (m := re.search(r"--gfn\s+([012])\b", command)):
        method = "GFN" + m.group(1) + "_XTB"
    etemp = re.search(r"--etemp\s+(\S+)", command)
    cycles = re.search(r"--cycles\s+(\d+)", command)
    geom_max = re.search(r"\bMaxIter\s+(\d+)", inp, re.I)
    opt = re.search(r"--opt\s+(\S+)", command)
    engine = re.search(r"\bengine\s*=\s*([^\s]+)", control, re.I)
    orca_opt = re.search(r"\b(L-Opt|LooseOpt|TightOpt)\b", inp, re.I)
    solvent = "ALPB(Water)" if re.search(r"ALPB\s*\(?Water\)?|--alpb\s+water", inp + " " + command, re.I) else "NOT_RECORDED"
    blocks = re.findall(r"\$constrain\b(.*?)(?:\$end|\Z)", control, re.I | re.S)
    constraints = "; ".join(" ".join(b.split()) for b in blocks)
    return {
        "method": method, "electronic_temp_K": etemp.group(1) if etemp else "",
        "optimizer": engine.group(1) if engine else (orca_opt.group(1) if orca_opt else (opt.group(1) if opt else "")),
        "cycles_limit": cycles.group(1) if cycles else (geom_max.group(1) if geom_max else ""),
        "solvent": solvent, "geometry_constraints": constraints,
        "restart_mode": "--restart" if re.search(r"--restart\b", command) else ("--norestart" if "--norestart" in command else "NOT_RECORDED"),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path.cwd())
    ap.add_argument("--out", type=Path, default=Path("artifacts/qm_xtb_recovery_20261009/full_recovery_ledger_v2"))
    args = ap.parse_args()
    root = args.root.resolve()
    art = root / "artifacts/qm_xtb_recovery_20261009"
    raw = art / "orca_crash_recovery_manifest.csv"
    if not raw.is_file():
        raise FileNotFoundError(f"Original 864-peptide ORCA manifest not present on this filesystem: {raw}")

    entries, membership, reports, attempts, scheduler_logs = {}, [], [], [], []

    def ensure(pid):
        return entries.setdefault(pid, {"peptide_id": pid, "groups": set(), "manifests": set(), "original_failure": "", "original_recovery_id": "", "prior_register_status": ""})

    original = list(csv_read(raw))
    if len(original) != 864 or len({r["peptide_id"].lower() for r in original}) != 864:
        raise ValueError("ORCA manifest is not the expected 864 unique peptides; review before reporting")

    # Seed all recovery manifest candidates; explicit rows are NOT actual execution evidence.
    manifest_paths = sorted(art.glob("**/*.csv"))
    for path in manifest_paths:
        try:
            rows = list(csv_read(path))
        except (OSError, UnicodeError):
            continue
        for row in rows:
            pid = row.get("peptide_id", "").strip().lower()
            if not PID.fullmatch(pid):
                continue
            ent = ensure(pid)
            group = row.get("group", "")
            if group:
                ent["groups"].add(group)
            ent["manifests"].add(path.name)
            if path == raw:
                ent["original_recovery_id"] = row.get("recovery_id", "")
            if row.get("original_xtb_failure"):
                ent["original_failure"] = row["original_xtb_failure"]
            if "accepted" in path.name or "validated" in path.name:
                if row.get("status", ""):
                    ent["prior_register_status"] = row["status"]
            membership.append({
                "peptide_id": pid, "manifest": str(path.relative_to(root)),
                "array_index": row.get("array_index", ""),
                "recovery_id": row.get("recovery_id", ""),
                "group": group,
                "manifest_status": row.get("status", row.get("recovery_status", "")),
                "manifest_start_xyz": row.get("restart_xyz", row.get("start_xyz", "")),
                "manifest_start_sha256": row.get("restart_sha256", row.get("start_sha256", "")),
            })

    # Reconstruct original xTB failure candidates independently of the old October snapshot.
    original_xtb = root / "data/qm/msa_free/xtb/gfn2_alpb_water"
    original_failed = 0
    if original_xtb.is_dir():
        for p in original_xtb.iterdir():
            if not p.is_dir() or not PID.fullmatch(p.name):
                continue
            has_success = any((p / m).exists() for m in GOOD_MARKERS)
            has_attempt = (p / "xtb_opt.out").exists() or (p / "NOT_CONVERGED").exists()
            if not has_success and has_attempt:
                original_failed += 1
                ent = ensure(p.name.lower())
                if not ent["original_failure"]:
                    ent["original_failure"] = "ORIGINAL_NO_SUCCESS_MARKER_RECHECK_OUTPUT"

    # Index all JSON reports even if the execution stage was removed or has no log.
    scan_roots = [root / "data/qm/msa_free/xtb_recovery",
                  root / "data/qm/msa_free/xtb_orca_native/crash_recovery"]
    native = root / "data/qm/msa_free/xtb_orca_native"
    if native.is_dir():
        scan_roots += sorted(x for x in native.iterdir() if x.is_dir() and "retries" in x.name)
    qm = root / "data/qm/msa_free"
    if qm.is_dir():
        scan_roots += sorted(x for x in qm.iterdir() if x.is_dir() and x.name in (
            "conformer_recovery", "exact_linear_recovery", "three_unmodified_repair_v1",
            "msa_free_terminal_clash_repair_v1"))

    report_by_path = {}
    observed_dirs = 0
    for base in scan_roots:
        if not base.is_dir():
            continue
        for parent, _, filenames in os.walk(base):
            folder = Path(parent)
            fs = set(filenames)
            pid = find_pid(folder)
            if not pid:
                continue
            ensure(pid)
            if "result.json" in fs:
                path = folder / "result.json"
                try:
                    data = json.loads(path.read_text(errors="replace"))
                    report_by_path[str(path)] = data
                    reports.append({
                        "peptide_id": pid, "report": str(path.relative_to(root)),
                        "overall_status": str(data.get("status", data.get("pipeline_status", ""))),
                        "selected_arm": str(data.get("selected_arm", data.get("selected_final", ""))),
                        "report_sha256": sha(path),
                    })
                except (ValueError, OSError) as exc:
                    reports.append({"peptide_id":pid,"report":str(path.relative_to(root)),
                                    "overall_status":"UNREADABLE:"+type(exc).__name__,
                                    "selected_arm":"","report_sha256":""})

            if not (fs & RUN_EVIDENCE):
                continue
            observed_dirs += 1
            manifest_evidence = sorted(ensure(pid)["manifests"])
            meta = meta_text(folder)
            cmd_path, control_path, inp_path = (folder / n for n in ("command.json", "xcontrol", "orca.inp"))
            command = ""
            if cmd_path.is_file():
                try:
                    obj = json.loads(cmd_path.read_text(errors="replace"))
                    cmd = obj if isinstance(obj, list) else obj.get("command", obj)
                    command = " ".join(map(str, cmd)) if isinstance(cmd, list) else str(cmd)
                except (ValueError, OSError):
                    command = "UNREADABLE_COMMAND"
            control = control_path.read_text(errors="replace") if control_path.is_file() else ""
            inp = inp_path.read_text(errors="replace") if inp_path.is_file() else ""
            info = extract_settings(command, control, inp)
            log_paths = [folder / n for n in LOG_FILES if n in fs]
            log = "\n".join(short_log(p) for p in log_paths)
            is_orca = "orca.out" in fs or "orca.inp" in fs
            normal = bool(re.search(r"ORCA TERMINATED NORMALLY" if is_orca else r"normal termination of xtb", log, re.I))
            converged = bool(re.search(r"OPTIMIZATION HAS CONVERGED" if is_orca else r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED", log, re.I))
            failure = bool(re.search(r"SCF NOT CONVERGED|self consistent charge iterator did not converge|abnormal termination|INTERNAL RATIONAL FUNCTION ERROR", log, re.I))
            has_complete_marker = "_ORCA_XTB_COMPLETE" in fs or bool(set(GOOD_MARKERS) & fs)
            has_failed_marker = "_ORCA_XTB_FAILED" in fs or "NOT_CONVERGED" in fs
            final = next((folder / n for n in ("xtbopt.xyz", "orca.xyz") if n in fs), None)
            start = folder / "input.xyz"
            rp, rep = inherited_report(folder, base)
            detail = stage_info(rep, folder.name)
            if not log_paths:
                observed = "NO_LOG_EXECUTION_UNVERIFIED"
            elif normal and converged and not failure:
                observed = "GEOMETRY_CONVERGED_LOG_ONLY"
            elif failure or has_failed_marker:
                observed = "FAILED_OR_REVIEW"
            elif normal:
                observed = "NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED"
            else:
                observed = "INCOMPLETE_OR_UNKNOWN"
            job_match = re.search(r"(?:job_|retry_)(\d{7,})", str(folder))
            job_id = (job_match.group(1) if job_match else
                      meta.get("slurm_job_id", meta.get("array_job_id", "")))
            attempted = {
                "peptide_id": pid,
                "family": str(base.relative_to(root)),
                "stage": str(folder.relative_to(base)),
                "job_id": job_id,
                "method": info["method"],
                "electronic_temp_K": info["electronic_temp_K"],
                "optimizer": info["optimizer"],
                "cycles_limit": info["cycles_limit"],
                "solvent": info["solvent"],
                "geometry_constraints": info["geometry_constraints"],
                "restart_mode": info["restart_mode"],
                "command": command,
                "input_xyz": str(start.relative_to(root)) if start.is_file() else "",
                "input_sha256": sha(start) if start.is_file() else "",
                "output_xyz": str(final.relative_to(root)) if final else "",
                "output_sha256": sha(final) if final else "",
                "log_normal_termination": normal,
                "log_geometry_converged": converged,
                "log_failure_marker": failure,
                "success_marker": has_complete_marker,
                "failure_marker": has_failed_marker,
                "execution_assessment": observed,
                "report": str(Path(rp).relative_to(root)) if rp else "",
                "report_stage_status": str(detail.get("status", "")),
                "report_stage_chemistry_qc": str(detail.get("chemistry_qc", "")),
                "report_overall_status": str(rep.get("status", rep.get("pipeline_status", ""))),
                "metadata_method": meta.get("method", ""),
                "file_mtime_utc": datetime.fromtimestamp(folder.stat().st_mtime, timezone.utc).isoformat(),
                "source_manifests": ";".join(manifest_evidence),
            }
            if attempted["method"] == "UNKNOWN" and meta.get("method"):
                attempted["method"] = meta["method"]
            attempts.append(attempted)

    # Slurm stdout/stderr may survive even when original ORCA outputs were cleaned.
    # Keep log evidence separately: a log containing a peptide name does not
    # prove that a particular QM method converged or passed chemistry QC.
    logroot = root / "logs/qm"
    original_by_index = {str(x["recovery_id"]): x["peptide_id"].lower() for x in original}
    if logroot.is_dir():
        for logfile in logroot.rglob("*.out"):
            name = logfile.name
            raw_match = re.fullmatch(r"orca_xtb_recovery_(\d+)_(\d+)\.out", name)
            if raw_match and raw_match.group(1) == "19516671":
                pid = original_by_index.get(raw_match.group(2))
                job = raw_match.group(1) + "_" + raw_match.group(2)
            else:
                pid = None
                match = re.search(r"(\d{7,})_(\d+)\.out$", name)
                job = (match.group(1) + "_" + match.group(2)) if match else ""
            try:
                log_excerpt = short_log(logfile, limit=32768)
            except OSError:
                continue
            if not pid:
                ids = sorted(set(x.lower() for x in ID_IN_TEXT.findall(log_excerpt)))
                pid = ids[0] if len(ids) == 1 else None
            if pid:
                ensure(pid)
                scheduler_logs.append({
                    "peptide_id":pid,
                    "slurm_job_hint":job,
                    "log":str(logfile.relative_to(root)),
                    "log_sha256":sha(logfile),
                    "mentions_error":bool(re.search(r"error|timeout|out of memory|failed|cancelled",log_excerpt,re.I)),
                    "mentions_success":bool(re.search(r"\bSUCCESS\b|\bCOMPLETE\b",log_excerpt,re.I)),
                    "accounting_verified":False,
                })

    # Modern independent acceptance must be kept separate from the older runner
    # status (notably AMD5852: converged geometry with a proton transfer).
    independent_audits = []
    registry = art / "gfn2_recovery5_validated_20261031.csv"
    if registry.is_file():
        for row in csv_read(registry):
            pid = row.get("peptide_id", "").lower()
            if not PID.fullmatch(pid):
                continue
            expected = row.get("sha256", "")
            xyz = root / row.get("final_xyz", "")
            valid = bool(expected and xyz.is_file() and sha(xyz) == expected)
            independent_audits.append({
                "peptide_id": pid, "audit_origin": str(registry.relative_to(root)),
                "audit_type": row.get("status", ""),
                "recovered_xyz": row.get("final_xyz", ""),
                "expected_sha256": expected,
                "recomputed_file_sha256_match": valid,
                "evidence_level": "REGISTER_AND_FILE_MATCH" if valid else "REGISTER_FILE_UNVERIFIED",
            })
            ensure(pid)

    proton_audit = art / "amd5852_proton_transfer_audit_v2.json"
    if proton_audit.is_file():
        data = json.loads(proton_audit.read_text())
        pid = data.get("peptide_id", "").lower()
        if pid != "dbaasps_5852":
            raise ValueError("Unexpected proton transfer audit peptide")
        xyz = Path(data.get("final_xyz", ""))
        if not xyz.is_absolute():
            xyz = root / xyz
        expected = data.get("final_sha256", "")
        matched = bool(xyz.is_file() and expected and sha(xyz) == expected)
        correct_status = (data.get("classification") == "CONVERGED_PROTON_TRANSFER_GEOMETRY_QC_PASS"
                          and data.get("numerical_convergence") is True
                          and data.get("final_unconstrained") is True
                          and data.get("accepted_as_original_protonation") is False)
        independent_audits.append({
            "peptide_id": pid, "audit_origin": str(proton_audit.relative_to(root)),
            "audit_type": data.get("classification", ""),
            "recovered_xyz": str(xyz.relative_to(root)) if xyz.is_relative_to(root) else str(xyz),
            "expected_sha256": expected,
            "recomputed_file_sha256_match": matched,
            "evidence_level": "INDEPENDENT_GEOMETRY_AUDIT_WITH_PROTON_TRANSFER"
                              if matched and correct_status else "AUDIT_REVIEW",
        })
        ensure(pid)

    # 18704 has a successful user-run independent audit transcript, but unlike
    # 5852 no separately persisted audit JSON in the original HPC pipeline.
    # Mark this provenance gap, without turning the prior runner's PENDING
    # state into a claimed independent machine-readable result.
    path18704 = root / ("data/qm/msa_free/xtb_recovery/amd2_final_fire_recovery_v1/"
                        "dbaasps_18704/job_20695178/unconstrained_fire/xtbopt.xyz")
    if path18704.is_file():
        expect18704 = "85593d39a17e1c2f41705c6af25a9cead1ca573c8e22311684afa381190e3d3a"
        independent_audits.append({
            "peptide_id": "dbaasps_18704",
            "audit_origin": "USER_REPORTED_INDEPENDENT_AUDIT_TRANSCRIPT_20261031",
            "audit_type": "INDEPENDENT_TECHNICAL_QC_PASS_REPORTED",
            "recovered_xyz": str(path18704.relative_to(root)),
            "expected_sha256": expect18704,
            "recomputed_file_sha256_match": sha(path18704) == expect18704,
            "evidence_level": "TRANSCRIPT_AND_FILE_MATCH_NOT_FROZEN_AUDIT",
        })
        ensure("dbaasps_18704")

    by_independent = defaultdict(list)
    for audit in independent_audits:
        by_independent[audit["peptide_id"]].append(audit)

    by_pid = defaultdict(list)
    for attempt in attempts:
        by_pid[attempt["peptide_id"]].append(attempt)
    by_rep = defaultdict(list)
    for rep in reports:
        by_rep[rep["peptide_id"]].append(rep)
    peptide_rows = []
    for pid, e in sorted(entries.items()):
        aa = by_pid[pid]
        verified = sorted({r["overall_status"] for r in by_rep[pid] if "QC_PASS" in r["overall_status"] or "AUDIT_PASS" in r["overall_status"]})
        peptide_rows.append({
            "peptide_id": pid,
            "original_orca_cohort": bool(e["original_recovery_id"]),
            "original_recovery_id": e["original_recovery_id"],
            "chemistry_groups": ";".join(sorted(e["groups"])),
            "original_failure": e["original_failure"],
            "cohort_manifests": ";".join(sorted(e["manifests"])),
            "observed_attempt_directories": len(aa),
            "observed_geometry_converged_logs": sum(a["execution_assessment"] == "GEOMETRY_CONVERGED_LOG_ONLY" for a in aa),
            "result_json_reports": len(by_rep[pid]),
            "accepted_registry_status": e["prior_register_status"],
            "independent_audit_classifications": ";".join(
                a["audit_type"] for a in by_independent[pid]),
            "independent_audit_evidence_levels": ";".join(
                a["evidence_level"] for a in by_independent[pid]),
            "historical_result_report_successes": ";".join(verified),
            "provenance_status": "ATTEMPTS_FOUND" if aa else "MANIFEST_ONLY_OR_LOG_MISSING",
        })

    out = args.out if args.out.is_absolute() else root / args.out
    out.mkdir(parents=True, exist_ok=False)
    manifest_keys = ["peptide_id", "manifest", "array_index", "recovery_id", "group", "manifest_status", "manifest_start_xyz", "manifest_start_sha256"]
    report_keys = ["peptide_id", "report", "overall_status", "selected_arm", "report_sha256"]
    attempt_keys = list(attempts[0]) if attempts else ["peptide_id", "stage"]
    write_csv(out / "recovery_manifest_memberships.csv", sorted(membership, key=lambda a:(a["peptide_id"],a["manifest"],a["array_index"])), manifest_keys)
    write_csv(out / "recovery_reports.csv", sorted(reports, key=lambda a:(a["peptide_id"],a["report"])), report_keys)
    write_csv(out / "recovery_attempts.csv", sorted(attempts, key=lambda a:(a["peptide_id"],a["job_id"],a["stage"])), attempt_keys)
    write_csv(out / "recovery_peptides.csv", peptide_rows, list(peptide_rows[0]))
    write_csv(out / "recovery_independent_audits.csv", independent_audits,
              ["peptide_id", "audit_origin", "audit_type", "recovered_xyz",
               "expected_sha256", "recomputed_file_sha256_match", "evidence_level"])
    write_csv(out / "recovery_scheduler_logs.csv", scheduler_logs, ["peptide_id","slurm_job_hint","log","log_sha256","mentions_error","mentions_success","accounting_verified"])

    # Manuscript supplement skeleton, exactly one heading per unique peptide.
    with (out / "SUPPLEMENT_ALL_RECOVERY_PEPTIDES_DRAFT.md").open("x", encoding="utf-8") as f:
        f.write("# Supplementary Table: Individual QM recovery histories (DRAFT)\n\n")
        f.write("Manifest inclusion does NOT imply execution; successful Slurm status does NOT imply chemical QC.\n")
        f.write("Ordering follows recoverable job labels and file metadata; review against sacct before publication.\n\n")
        for e in peptide_rows:
            pid = e["peptide_id"]
            f.write(f"## {pid}\n\nOriginal ORCA cohort: {e['original_orca_cohort']}; recovery ID: {e['original_recovery_id'] or 'not listed'}; original failure: {e['original_failure'] or 'not classified'}.\n\n")
            if by_independent[pid]:
                f.write("**Independent audit:** " + "; ".join(
                    a["audit_type"] + " (" + a["evidence_level"] + ")"
                    for a in by_independent[pid]) + "\n\n")
            if not by_pid[pid]:
                f.write("**Verification pending:** no executed-stage evidence found in scanned recovery roots.\n\n")
                continue
            f.write("| Recovery stage / job | Method; electronic T | Optimizer; cycle limit; restraints | Log assessment | Report QC | Output SHA256 |\n|---|---|---|---|---|---|\n")
            for a in sorted(by_pid[pid], key=lambda x:(x["job_id"], x["stage"])):
                stage = a["stage"].replace("|", "/")
                condition = f"{a['optimizer']} / {a['cycles_limit']} / {a['geometry_constraints'] or 'none recorded'}".replace("|", "/")
                f.write(f"| {stage} (job {a['job_id'] or 'not found'}) | {a['method']}; {a['electronic_temp_K'] or 'not recorded'} K | {condition} | {a['execution_assessment']} | {a['report_stage_chemistry_qc'] or 'not recorded'} | {a['output_sha256'] or 'not available'} |\n")
            f.write("\n")
    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source_original_orca_manifest": str(raw),
        "source_original_orca_manifest_sha256": sha(raw),
        "original_orca_manifest_unique_peptides": len(original),
        "original_xtb_no_success_marker_candidate_count": original_failed,
        "unique_peptide_ids_union": len(peptide_rows),
        "peptides_with_stage_evidence": sum(bool(by_pid[e["peptide_id"]]) for e in peptide_rows),
        "stage_directories_found": observed_dirs,
        "stage_rows": len(attempts),
        "result_json_files": len(reports),
        "independent_audit_records": len(independent_audits),
        "amd5852_proton_transfer_audit_present": proton_audit.is_file(),
        "manifest_memberships": len(membership),
        "scheduler_logs_with_peptide_identified": len(scheduler_logs),
        "stage_assessments": dict(Counter(a["execution_assessment"] for a in attempts)),
        "limitations": [
            "Do not sum overlapping cohorts to report unique peptides.",
            "Some original ORCA recovery scripts deleted unfinished or failed output; absence of files is not proof no job ran.",
            "Log output is sampled from head/tail only; missing convergence evidence is not a negative proof.",
            "HPC Slurm accounting is not yet joined; job IDs may represent array task IDs or SLURM_JOB_ID.",
            "NO final chemical acceptance is inferred solely from normal job termination/geometry convergence.",
            "Stages from result.json without surviving output logs are indexed in recovery_reports.csv, not fabricated as executed rows.",
            "Audit register status is separate from the original runner result.json; an audited proton-transfer product is not an unchanged-protonation result.",
            "Stage ordering within a multi-stage job requires result.json/individual stage logs verification.",
        ],
    }
    with (out / "summary.json").open("x", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
        f.write("\n")
    print(json.dumps(summary, indent=2))
    print("OUTPUT:", out)
    print("QM_FULL_RECOVERY_LEDGER_DRAFT_GENERATED")


if __name__ == "__main__":
    main()
