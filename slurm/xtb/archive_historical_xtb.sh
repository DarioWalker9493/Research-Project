#!/bin/bash
#SBATCH --job-name=xtb_archive
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=logs/qm/production/%x_%j.out
#SBATCH --error=logs/qm/production/%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

ENV_DIR="/data/users/dwalker/conda-envs/research-project"

export PATH="$ENV_DIR/bin:$PATH"
export PYTHONUNBUFFERED=1

MODE="${1:?Specify full_msa or msa_free}"
ACTION="${2:?Specify --release-originals}"

case "$MODE" in
    full_msa|msa_free) ;;
    *) echo "Invalid archive population"; exit 1 ;;
esac

test "$ACTION" = "--release-originals"

mkdir -p archive/qm/xtb

# Prevent simultaneous historical archive jobs.
exec 9>archive/qm/xtb/.archive.lock
flock -n 9

"$ENV_DIR/bin/python" -u - "$MODE" <<'PY'
import csv
import hashlib
import json
import os
import shutil
import stat
import subprocess
import sys

from datetime import datetime, timezone
from pathlib import Path

ROOT = Path.cwd()
MODE = sys.argv[1]

SOURCE = Path("data/qm") / MODE
ARCHIVE = Path("archive/qm/xtb") / MODE

QUOTA = "/usr/lpp/mmfs/bin/mmlsquota"
GIB = 1024 ** 3

TARGET = 120 * GIB
RESERVE = 300 * GIB

THREADS = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
JOB_ID = os.environ["SLURM_JOB_ID"]


def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def run(args, **kwargs):
    return subprocess.run(
        args,
        check=True,
        **kwargs,
    )


def sha(path):
    h = hashlib.sha256()

    with path.open("rb") as f:
        for chunk in iter(
            lambda: f.read(8 * 1024 * 1024),
            b"",
        ):
            h.update(chunk)

    return h.hexdigest()


def now():
    return datetime.now(timezone.utc).isoformat()


def gib(value):
    return round(value / GIB, 3)


def quota_free():
    output = subprocess.check_output(
        [QUOTA, "-u", os.environ["USER"], "fs1"],
        text=True,
    )

    for line in output.splitlines():

        fields = line.split()

        if (
            len(fields) >= 7
            and fields[0] == "fs1"
            and fields[2] == "USR"
        ):
            used = int(fields[3])
            soft = int(fields[4])
            uncertain = int(fields[6])

            return (
                soft - used - uncertain
            ) * 1024

    raise RuntimeError("Could not parse GPFS quota")


def save_json(path, record):

    temporary = path.with_suffix(".json.tmp")

    with temporary.open("w") as f:
        json.dump(record, f, indent=2)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())

    os.replace(temporary, path)


def scan(path):

    info = path.lstat()

    need(
        info.st_dev == SOURCE_DEVICE,
        f"Unexpected filesystem: {path}",
    )

    need(
        stat.S_ISREG(info.st_mode)
        or stat.S_ISDIR(info.st_mode)
        or stat.S_ISLNK(info.st_mode),
        f"Unsupported file type: {path}",
    )

    yield path, info

    if stat.S_ISDIR(info.st_mode):

        for child in sorted(path.iterdir()):

            yield from scan(child)


def estimate(paths):

    allocated = 0
    logical = 0
    count = 0

    for root in paths:

        for path, info in scan(root):

            count += 1
            allocated += info.st_blocks * 512

            if stat.S_ISREG(info.st_mode):
                logical += info.st_size

    # Conservative allowance for double GPFS
    # replication and tar/file allocation overhead.
    upper = int(
        (2 * logical + count * 8192) * 1.02
    )

    return max(allocated, upper), allocated, count


def snapshot(paths):

    h = hashlib.sha256()

    for root in sorted(paths):

        for path, info in scan(root):

            record = (
                str(path),
                info.st_mode,
                info.st_size,
                info.st_mtime_ns,
                info.st_ctime_ns,
                info.st_ino,
                info.st_dev,
                os.readlink(path)
                if stat.S_ISLNK(info.st_mode)
                else "",
            )

            h.update(
                json.dumps(record).encode("utf-8")
                + b"\n"
            )

    return h.hexdigest()


def validate_dataset():

    print("===== FROZEN DATASET PREFLIGHT =====")

    release = Path(
        "artifacts/qm_global/final_xtb_release_v1"
    )

    dataset = Path("dataset/xtb")

    need(
        (dataset / "SHA256SUMS").read_bytes()
        == (
            release / "DATASET_SHA256SUMS"
        ).read_bytes(),
        "Frozen dataset checksum manifest changed",
    )

    need(
        (dataset / "manifest.csv").read_bytes()
        == (release / "manifest.csv").read_bytes(),
        "Frozen xTB manifest changed",
    )

    manifest = Path(
        "src/qm/xTB_DFT_production/manifests/"
        "dft_production_manifest.csv"
    )

    need(
        manifest.with_suffix(
            ".sha256"
        ).read_text().split()
        == [sha(manifest), manifest.name],
        "DFT manifest checksum mismatch",
    )

    with manifest.open(newline="") as f:
        rows = list(csv.DictReader(f))

    need(len(rows) == 8982, "Unexpected DFT population")

    geometry_root = (
        dataset / "structures"
    ).resolve()

    for row in rows:

        xyz = Path(row["input_xyz"])

        need(
            xyz.is_file()
            and xyz.resolve().parent == geometry_root,
            f"Unexpected DFT input: {xyz}",
        )

        need(
            sha(xyz) == row["input_sha256"],
            f"DFT geometry checksum mismatch: {xyz}",
        )

    print("DFT_INPUT_HASH_PASS: 8982")
    print("FROZEN_DATASET_PREFLIGHT_PASS")


def groups():

    # Mirror production and recovery directories.
    # Files directly inside a parent are handled
    # separately from its child directories.

    root_files = []

    for child in sorted(SOURCE.iterdir()):

        if child.is_symlink() or not child.is_dir():
            root_files.append(child)
            continue

        if child.name in {
            "orca_native",
            "xtb",
            "xtb_orca_native",
            "xtb_recovery",
        }:

            loose = []

            for stage in sorted(child.iterdir()):

                if (
                    stage.is_dir()
                    and not stage.is_symlink()
                ):
                    yield stage, sorted(stage.iterdir())
                else:
                    loose.append(stage)

            if loose:
                yield child, loose

        else:

            # Historical DFT is handled separately.
            if child.name == "dft_archive":
                print("SKIP_HISTORICAL_DFT:", child)
                continue

            yield child, sorted(child.iterdir())

    if root_files:
        yield SOURCE, root_files


def packages(entries):

    batch = []
    size = 0

    for entry in entries:

        upper, allocated, count = estimate([entry])

        if batch and size + upper > TARGET:

            yield batch

            batch = []
            size = 0

        batch.append(entry)
        size += upper

    if batch:
        yield batch


def archive_package(group, entries):

    relative = group.relative_to(SOURCE)

    destination = ARCHIVE / relative

    destination.mkdir(
        parents=True,
        exist_ok=True,
    )

    identity = hashlib.sha256(
        "\n".join(
            str(p) for p in entries
        ).encode()
    ).hexdigest()[:16]

    name = f"part_{identity}.tar.zst"

    final = destination / name
    partial = destination / (name + ".partial")
    checksum = destination / (name + ".sha256")
    receipt = destination / (name + ".receipt.json")
    members = destination / (name + ".members.list")

    for path in (
        final,
        partial,
        checksum,
        receipt,
        members,
    ):
        need(
            not path.exists() and not path.is_symlink(),
            f"Existing archive artifact: {path}",
        )

    upper, allocated, count = estimate(entries)
    free = quota_free()

    print("\n===== NEXT ARCHIVE PACKAGE =====")
    print("GROUP:", group)
    print("ENTRIES:", len(entries))
    print("FILES_AND_DIRECTORIES:", count)
    print("SOURCE_ALLOCATED_GIB:", gib(allocated))
    print("ESTIMATED_UPPER_GIB:", gib(upper))
    print("QUOTA_FREE_GIB:", gib(free))

    need(
        free >= upper + RESERVE,
        "Insufficient quota reserve for next package",
    )

    before = snapshot(entries)

    record = {
        "population": MODE,
        "job_id": JOB_ID,
        "source_group": str(group),
        "source_entries": [
            str(p) for p in entries
        ],
        "archive": str(final),
        "source_allocated_bytes": allocated,
        "source_snapshot_sha256": before,
        "started_at": now(),
        "status": "BUILDING",
    }

    save_json(receipt, record)

    # NUL-delimited paths preserve exact filenames.
    with members.open("xb") as f:

        for path in entries:

            f.write(
                os.fsencode(str(path)) + b"\0"
            )

    print("ARCHIVE_CREATION:", partial)

    run([
        "bash", "-o", "pipefail", "-c",
        'tar --sparse --create --file=- '
        '--null --verbatim-files-from '
        '--files-from="$1" | '
        'zstd -T"$2" -3 -o "$3"',
        "_",
        str(members),
        str(THREADS),
        str(partial),
    ])

    print("ARCHIVE_COMPARISON")

    run([
        "bash", "-o", "pipefail", "-c",
        'zstd -dc "$1" | '
        'tar --compare --file=-',
        "_",
        str(partial),
    ])

    need(
        snapshot(entries) == before,
        "Source changed during archiving",
    )

    digest = sha(partial)

    os.rename(partial, final)

    checksum.write_text(
        f"{digest}  {final.name}\n"
    )

    run(
        ["sha256sum", "-c", checksum.name],
        cwd=destination,
    )

    archive_bytes = (
        final.stat().st_blocks * 512
    )

    record.update({
        "archive_sha256": digest,
        "archive_logical_bytes": final.stat().st_size,
        "archive_allocated_bytes": archive_bytes,
        "validated_at": now(),
        "status": "VALIDATED",
    })

    save_json(receipt, record)

    # Final source check immediately before deletion.
    need(
        snapshot(entries) == before,
        "Source changed before release",
    )

    need(
        final.is_file()
        and not final.is_symlink(),
        "Validated archive missing",
    )

    print("ARCHIVE_VALIDATION_PASS")
    print("RELEASING_VALIDATED_ORIGINALS")

    # Only the exact archived roots are removed.
    # Symlinks are unlinked, not followed.
    for path in entries:

        need(
            SOURCE in path.parents,
            f"Path outside archive population: {path}",
        )

        if path.is_symlink() or path.is_file():

            path.unlink()

        elif path.is_dir():

            shutil.rmtree(path)

        else:

            raise RuntimeError(
                f"Unexpected source entry: {path}"
            )

        need(
            not path.exists()
            and not path.is_symlink(),
            f"Original still present: {path}",
        )

    record.update({
        "released_at": now(),
        "status": "RELEASED",
        "estimated_net_saved_bytes": (
            allocated - archive_bytes
        ),
    })

    save_json(receipt, record)

    print("ARCHIVE_RELEASE_PASS")
    print("ARCHIVE_ALLOCATED_GIB:", gib(archive_bytes))
    print(
        "ESTIMATED_NET_SAVED_GIB:",
        gib(allocated - archive_bytes),
    )
    print("QUOTA_FREE_GIB:", gib(quota_free()))


# ===== MAIN =====

need(SOURCE.is_dir(), "Source directory missing")
need(not SOURCE.is_symlink(), "Source is a symlink")

need(
    SOURCE.resolve() == ROOT / SOURCE,
    "Unexpected source location",
)

SOURCE_DEVICE = SOURCE.stat().st_dev

ARCHIVE.mkdir(
    parents=True,
    exist_ok=True,
)

need(
    ARCHIVE.resolve() == ROOT / ARCHIVE,
    "Unexpected archive location",
)

tracked = subprocess.check_output([
    "git", "ls-files", "--", str(SOURCE)
])

need(not tracked.strip(), "Source contains tracked files")

# Interrupted packages require explicit review.
for pattern in (
    "*.partial",
    "*.receipt.json.tmp",
):

    need(
        not list(ARCHIVE.rglob(pattern)),
        f"Unresolved archive artifacts: {pattern}",
    )

for receipt in ARCHIVE.rglob("*.receipt.json"):

    record = json.loads(receipt.read_text())

    need(
        record["status"] == "RELEASED",
        f"Unresolved archive receipt: {receipt}",
    )

validate_dataset()

completed = 0

for group, entries in groups():

    for batch in packages(entries):

        archive_package(group, batch)

        completed += 1

        print("COMPLETED_PACKAGES:", completed)

# Empty historical parent directories are retained.
remaining = [
    p for p in SOURCE.rglob("*")
    if p.is_symlink() or not p.is_dir()
    if not (
        MODE == "msa_free"
        and "dft_archive"
        in p.relative_to(SOURCE).parts
    )
]

need(
    not remaining,
    f"Unarchived source entries: {remaining[:10]}",
)

print("\n===== FINAL ARCHIVE SUMMARY =====")
print("POPULATION:", MODE)
print("COMPLETED_PACKAGES:", completed)
print("QUOTA_FREE_GIB:", gib(quota_free()))
print("ARCHIVE_POPULATION_COMPLETE")
print("FINAL_DATASET_UNMODIFIED")
PY
