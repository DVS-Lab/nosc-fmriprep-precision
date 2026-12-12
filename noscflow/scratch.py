"""Verified cohort intermediates. Scientific products and receipts live outside scratch."""

from __future__ import annotations

import tarfile
import os
import re
import shutil
from pathlib import Path

from .config import ROOT, checksum, read, require, save, timestamp
from .engine import acquire, selected_jobs, verified_states
from .resources import allocated, GIB

MARKER = ".nosc-owner.json"


def downstream(job):
    """Wait for the consumer of the saved derivatives, including the actual QC."""
    stage = {
        "t1": "anatomy",
        "data": "smoke",
        "anatomy": "smoke",
        "smoke": "spatial-A",
        "minimal": "spatial-" + job.condition,
        "static": "spatial-" + job.condition,
        "full": "temporal-" + job.condition,
    }.get(job.kind)
    return job.sub + "." + stage if stage else None


def ownership(exp, job, state):
    generation = state["generation"]
    require(re.fullmatch(r"\d{8}T\d{6}\.\d{6}Z", generation), "Invalid generation")
    require(re.fullmatch(r"[0-9a-f]{16}", exp.sig), "Invalid signature")
    require(re.fullmatch(r"\d+\.[a-z]+(-[A-G])?", job.name), "Invalid cohort job")
    # A cache failure leaves the original attempt in place. Only the successful
    # recomputation can own a marker.
    if state["product"].get("cache_recomputed"):
        generation += "-recompute"
    root = Path(exp.c["paths"]["scratch"])
    path = root / exp.sig / job.name / generation
    require(root.is_absolute() and path.resolve() == path, "Unexpected scratch alias")
    require(not path.is_relative_to(ROOT) and not ROOT.is_relative_to(path), "Overlapping output root")
    st = path.lstat()
    require(path.is_dir() and st.st_uid == os.getuid(), "Unexpected scratch owner")
    return {
        "job": job.name,
        "token": exp.token,
        "checkout": str(ROOT),
        "path": str(path),
        "device": st.st_dev,
        "inode": st.st_ino,
        "generation": generation,
    }


def mark_success(exp, job, state):
    if downstream(job):
        try:
            owner = ownership(exp, job, state)
            save(Path(owner["path"]) / MARKER, owner)
        except (ValueError, OSError) as exc:
            # A nonstandard scratch path must never invalidate successful science.
            print(f"Keeping scratch for {job.name}: {exc}", flush=True)


def check_outputs(exp, owner, state, consumer):
    """Reject symlinks and receipt dependencies on scratch, including indirect ones."""
    scratch = Path(exp.c["paths"]["scratch"])
    for name in set(state["files"]) | set(consumer["files"]):
        f = Path(name)
        require(
            f.is_absolute() and f.resolve(strict=True) == f and not f.is_relative_to(scratch),
            "Receipt contains a scratch dependency or symlink",
        )
    for subtree in ("derivatives", "work", "bids"):
        base = ROOT / subtree / exp.sig / owner["job"] / owner["generation"]
        if base.exists():
            require(base.resolve() == base, "Linked product tree")
            for item in base.rglob("*"):
                require(not item.is_symlink(), "Product tree contains symbolic links")


def candidates(exp, gate_name=None):
    require("cohort" in exp.c and exp.token, "Only the preflighted cohort can inspect scratch")
    jobs = selected_jobs(exp.jobs, gate_name)
    states = verified_states(exp.base, jobs, exp.token)
    result = []
    for job in exp.jobs:
        gate = downstream(job)
        if gate is None or (gate_name and gate != gate_name):
            continue
        state, consumer = states[job.name], states[gate]
        if any(
            s["status"] != "completed"
            or s["product"].get("omitted")
            or s["product"].get("echo2_unavailable")
            or s["product"].get("unavailable_files")
            for s in (state, consumer)
        ):
            continue
        try:
            owner = ownership(exp, job, state)
            path = Path(owner["path"])
            marker = path / MARKER
            if not marker.is_file() or marker.is_symlink() or read(marker) != owner:
                continue
            check_outputs(exp, owner, state, consumer)
            result.append(
                dict(
                    **owner,
                    consumer=gate,
                    consumer_generation=consumer["generation"],
                    allocated_gib=round(allocated([path]), 4),
                )
            )
        except FileNotFoundError:
            continue
        except (ValueError, OSError) as exc:
            print(f"Kept {job.name}: {exc}", flush=True)
    return result


def history(base):
    records = [read(path) for path in (base / "scratch-history").glob("*.json")]
    cleared = [s["candidate"]["allocated_gib"] for s in records if s["status"] == "cleared"]
    return len(cleared), round(sum(cleared), 2)


def preview(exp):
    count, total = history(exp.base)
    print("Automatic verified cleanup", exp.c["cohort"]["clear_verified_scratch"])
    print(f"Cleared {count} completed attempts with {total:.2f} GiB allocated before removal.")
    print("Private receipts and archived diagnostic files", exp.base / "scratch-history")
    entries = candidates(exp)
    for row in entries:
        print(f"{row['allocated_gib']:9.3f} GiB   {row['path']}   verified by {row['consumer']}")
    print(f"{len(entries)} verified scratch directories awaiting clearance. Inspection only.")
    return entries


def check_tree(path):
    """Never traverse a mount, and require descriptor-relative symlink-safe removal."""
    require(shutil.rmtree.avoids_symlink_attacks, "This platform cannot safely remove scratch")
    require(
        path.resolve(strict=True) == path and not path.is_mount(), "Scratch root changed or mounted"
    )
    device = path.stat().st_dev

    def fail(exc):
        raise exc

    for root, dirs, _ in os.walk(path, onerror=fail, followlinks=False):
        for name in dirs:
            child = Path(root) / name
            if not child.is_symlink():
                require(child.lstat().st_dev == device and not child.is_mount(), "Nested scratch mount")
    mounts = Path("/proc/self/mountinfo")
    if mounts.is_file():
        for line in mounts.read_text().splitlines():
            mount = Path(line.split()[4].replace(r"\040", " "))
            require(not mount.is_relative_to(path), "Nested mount under scratch")


def archive_diagnostics(path, dest):
    """Retain text provenance and logs, including Nipype node reports, outside scratch."""
    with tarfile.open(dest, "x:gz", compresslevel=3) as archive:
        for item in path.rglob("*"):
            if item.is_symlink() or not item.is_file():
                continue
            name = item.name.lower()
            require(not name.startswith("crash-"), "Found a crash artifact")
            if (
                name.endswith(
                    (".rst", ".txt", ".json", ".toml", ".log", ".out", ".err", ".yaml", ".tsv", ".html")
                )
                or ".log." in name
                or "logs" in item.relative_to(path).parts
            ):
                archive.add(item, arcname=str(item.relative_to(path)), recursive=False)
    with tarfile.open(dest, "r:gz") as saved:
        require(saved.getmember(MARKER).isfile(), "Missing archived scratch identity")
        for member in saved:
            require(member.isfile() or member.islnk(), "Unexpected diagnostic entry")
    return checksum(dest)


def clear_one(exp, row):
    path = Path(row["path"])
    check_tree(path)
    folder = exp.base / "scratch-history"
    folder.mkdir(parents=True, exist_ok=True)
    record = folder / (timestamp() + "_" + row["job"] + ".json")
    archive = record.with_suffix(".tar.gz")
    archive_hash = archive_diagnostics(path, archive)
    # Revalidate both receipts after archiving. A change fails closed.
    require(row in candidates(exp, row["consumer"]), "Scratch identity or verification changed")
    st = path.lstat()
    require(
        path.resolve(strict=True) == path and (st.st_dev, st.st_ino) == (row["device"], row["inode"]),
        "Scratch identity changed",
    )
    snapshot = dict(
        candidate=row,
        archive=archive.name,
        sha256=archive_hash,
        free_before_gib=round(shutil.disk_usage(path).free / GIB, 2),
    )
    save(record, dict(**snapshot, status="started"))
    shutil.rmtree(path)
    save(
        record,
        dict(
            **snapshot,
            status="cleared",
            free_after_gib=round(shutil.disk_usage(path.parent).free / GIB, 2),
        ),
    )
    print(
        f"Cleared verified {row['job']} scratch ({row['allocated_gib']:.2f} GiB allocated) after {row['consumer']}",
        flush=True,
    )


def after_verification(exp, gate):
    """Called only from the locked scheduler for a successfully settled consumer."""
    if not exp.c.get("cohort", {}).get("clear_verified_scratch") or exp.lock_fd is None:
        return
    try:
        with acquire(exp.base / "scratch.lock"):
            for row in candidates(exp, gate):
                try:
                    clear_one(exp, row)
                except Exception as exc:
                    print(f"Scratch review needed for {row['job']}: {exc}", flush=True)
    except Exception as exc:
        print(f"Skipped automatic scratch cleanup after {gate}: {exc}", flush=True)
