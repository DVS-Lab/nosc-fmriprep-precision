"""Inspect December Linux2 scratch. Require --apply for removal and --pilot-images for the old pilot."""

from __future__ import annotations

import argparse
from contextlib import ExitStack, contextmanager, redirect_stdout
from datetime import datetime, timezone
import fcntl
import io
import os
from pathlib import Path
import shutil
import stat
import sys
from types import SimpleNamespace

from analysis.sbref import runner as sb
from analysis.transfer.inputs import SBREF
from noscflow import scratch
from noscflow.cohort import PILOT_REVISION, PILOT_SIGNATURE
from noscflow.config import ROOT, VERSION, execution_token, read, require, save, timestamp
from noscflow.engine import graph, verified_states
from . import publish

PROJECTS = Path("/ZPOOL/data/projects")
SCRATCH = Path("/ZPOOL/data/scratch/nosc-fmriprep-precision")
PILOT = "nosc-fmriprep-precision"
COHORT = PILOT + "-cohort"
STUDIES = {
    sb.SOURCE: (COHORT, sb.LEGACY_REVISIONS),
    sb.RECOVERY: (COHORT, {"27bfe7b28e67f6aaa1e483846f7140081ace676f"}),
    SBREF: ("nosc-sbref", {"28653137ba34823b3cfeb5daafa88f9af8a8032c"}),
    PILOT_SIGNATURE: (PILOT, {PILOT_REVISION}),
}


def owned(path):
    require(
        path.resolve(strict=True) == path and path.stat().st_uid == os.getuid(),
        f"Unexpected path or owner at {path}",
    )


@contextmanager
def idle():
    """Take the existing preprocessing locks without launching runners or creating files."""
    with ExitStack() as stack:
        owned(SCRATCH)
        locks = {PROJECTS / name / ".nosc/runner.lock" for name, _ in STUDIES.values()}
        for sig, (name, _) in STUDIES.items():
            base = PROJECTS / name / ".nosc" / sig
            for filename in ("prefetch.lock", "recovery.lock", "scratch.lock"):
                if (base / filename).exists():
                    locks.add(base / filename)
        readers = {
            PROJECTS / ("nosc-" + t) / ".nosc" / t / "runner.lock"
            for t in ("split-reference", "retest", "l1stats", "sharedreward")
        }
        for path in sorted(locks | readers):
            owned(path)
            fd = stack.enter_context(path.open("rb"))
            try:
                mode = fcntl.LOCK_SH if path in readers else fcntl.LOCK_EX
                fcntl.flock(fd, mode | fcntl.LOCK_NB)
            except BlockingIOError:
                raise ValueError(f"Busy, leaving scratch alone. Lock {path}") from None
        yield


def verify_results():
    """Compare fresh, in-memory receipt exports with the six final tracked files."""
    for tool in publish.EXPORTS:
        with redirect_stdout(io.StringIO()):
            name, files = publish.render(tool, publish.collect(PROJECTS, tool))
        for key in publish.EXPORTS[tool]:
            require(
                (ROOT / publish.PUBLIC / key).read_bytes() == files[key].encode(),
                f"Closeout mismatch in {key}",
            )
        print("MATCH", name, len(files), "tables", flush=True)


@contextmanager
def study(sig):
    name, revisions = STUDIES[sig]
    root = PROJECTS / name
    base = root / ".nosc" / sig
    owned(root)
    owned(base)
    owned(SCRATCH / sig)
    software = read(base / "software.json")
    require(
        software["analysis_signature"] == sig
        and software["workflow_commit"] in revisions
        and software["registration"] == "fsl-bbr"
        and software["fmriprep"] == VERSION,
        f"Unrecognized software for {sig}",
    )
    if sig == PILOT_SIGNATURE:
        cfg = read(ROOT / "config/pilot.json")
        recorded = root / "config/pilot.json"
    else:
        cfg = sb.spatial_config() if sig == SBREF else sb.config()
        recorded = base / "config.json"
        require(cfg["cohort"]["clear_verified_scratch"], "Original cohort cleanup disabled")
    require(
        cfg == read(recorded) and Path(cfg["paths"]["scratch"]) == SCRATCH,
        f"Unrecognized configuration for {sig}",
    )
    # Only the scratch helper resolves checkout-relative marker and product paths.
    # Use the frozen owner for those checks without importing or editing its code.
    previous = scratch.ROOT
    try:
        scratch.ROOT = root
        yield SimpleNamespace(
            c=cfg, base=base, sig=sig, jobs=graph(cfg), token=execution_token(sig, software)
        )
    finally:
        scratch.ROOT = previous


def pilot_attempts(exp):
    """Pilot predated ownership markers. Only consider its successful fMRIPrep image caches."""
    require(exp.sig == PILOT_SIGNATURE, "Wrong pilot")
    root = exp.base.parents[1]
    states = verified_states(exp.base, exp.jobs, exp.token)
    for job in exp.jobs:
        if job.kind not in {"anatomy", "smoke", "minimal", "full"} or job.condition == "G":
            continue
        gate = scratch.downstream(job)
        state, consumer = states[job.name], states[gate]
        if any(
            s["status"] != "completed"
            or any(s["product"].get(k) for k in ("omitted", "echo2_unavailable", "unavailable_files"))
            for s in (state, consumer)
        ):
            continue
        try:
            owner = scratch.ownership(exp, job, state)
        except FileNotFoundError:
            continue
        path = Path(owner["path"])
        gen = state["generation"]
        key = path.relative_to(SCRATCH)
        out = root / "derivatives" / key
        log = exp.base / "logs" / f"{gen}_{job.name}.log"
        record = (
            out / "nosc-anatomy.json" if job.kind == "anatomy" else root / "work" / key / "verified.json"
        )
        require(
            state["started"] == gen
            and state["log"] == str(log)
            and log.is_file()
            and state["product"]["out"] == str(out)
            and out.is_dir()
            and str(record) in state["files"]
            and (job.kind == "anatomy" or read(record) == state["product"]),
            f"Pilot identity mismatch for {job.name}",
        )
        scratch.check_outputs(exp, owner, state, consumer)
        bounds = [
            datetime.strptime(state[k], "%Y%m%dT%H%M%S.%fZ").replace(tzinfo=timezone.utc).timestamp()
            for k in ("started", "ended")
        ]
        yield dict(owner, consumer=gate, consumer_generation=consumer["generation"], interval=bounds)


def pilot_files(row, approved=None):
    """Keep reports, logs, transforms, links and other metadata in place. Never remove a directory."""
    path = Path(row["path"])
    require(
        path.parent.parent == SCRATCH / PILOT_SIGNATURE
        and path.parent.name == row["job"]
        and path.name == row["generation"],
        "Unexpected pilot path",
    )
    scratch.check_tree(path)
    owned(path)
    result = {}

    def fail(exc):
        raise exc

    with ExitStack() as stack:
        top = os.open(path, os.O_DIRECTORY | os.O_NOFOLLOW)
        stack.callback(os.close, top)
        st = os.fstat(top)
        require((st.st_dev, st.st_ino) == (row["device"], row["inode"]), "Pilot attempt changed")
        for rel, _, files, fd in os.fwalk(".", dir_fd=top, follow_symlinks=False, onerror=fail):
            require(os.fstat(fd).st_dev == st.st_dev, "Unexpected filesystem")
            require(not any(f.startswith("crash-") for f in files), f"Crash file in {path}")
            if Path(rel).parts[:2] != ("fmriprep_26_0_wf", "sub_103_wf"):
                continue
            for name in files:
                if not name.endswith((".nii", ".nii.gz")):
                    continue
                s = os.stat(name, dir_fd=fd, follow_symlinks=False)
                if (
                    not stat.S_ISREG(s.st_mode)
                    or s.st_nlink != 1
                    or s.st_uid != os.getuid()
                    or not row["interval"][0] <= s.st_mtime <= row["interval"][1]
                ):
                    continue
                key = str(Path(rel) / name)
                identity = (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_blocks * 512)
                result[key] = identity
                if approved is not None:
                    require(approved.get(key) == identity, f"Pilot image changed at {key}")
                    os.unlink(name, dir_fd=fd)
    if approved is not None:
        require(result == approved, "Pilot inventory changed during cleanup")
    return result


def plan(exp):
    if exp.sig != PILOT_SIGNATURE:
        return scratch.candidates(exp)
    rows = []
    for row in pilot_attempts(exp):
        images = pilot_files(row)
        if images:
            rows.append(dict(row, images=images, allocated_gib=sum(i[-1] for i in images.values()) / 2**30))
    return rows


def apply(exp, rows):
    require(plan(exp) == rows, f"Scratch changed after preview for {exp.sig}")
    for row in rows:
        if exp.sig == PILOT_SIGNATURE:
            pilot_files(row, row["images"])
        else:
            scratch.clear_one(exp, row)
        print("Cleaned", row["path"], flush=True)


def run(remove=False, pilot=False):
    require(os.geteuid() != 0, "Use the original Linux2 study account without sudo")
    with idle():
        actions = {}
        for sig in STUDIES:
            if (sig == PILOT_SIGNATURE and not pilot) or not (SCRATCH / sig).exists():
                continue
            print("Checking", sig, flush=True)
            with study(sig) as exp:
                rows = plan(exp)
            if rows:
                actions[sig] = rows
            for row in rows:
                print(f"{row['allocated_gib']:8.2f} GiB  {row['path']}", flush=True)
        total = sum(row["allocated_gib"] for rows in actions.values() for row in rows)
        print(f"Eligible allocation {total:.2f} GiB. Failed and interrupted attempts stay in place.")
        if not remove or not actions:
            print("No changes.")
            return
        print("Checking split and retest receipts before cleanup", flush=True)
        verify_results()
        before = shutil.disk_usage(SCRATCH).free
        receipt = ROOT / "review/cleanup" / (timestamp() + ".json")
        record = dict(actions=actions, free_before=before)
        save(receipt, dict(record, status="started"))
        print("Private inventory", receipt, flush=True)
        for sig, rows in actions.items():
            with study(sig) as exp:
                apply(exp, rows)
        verify_results()
        after = shutil.disk_usage(SCRATCH).free
        save(receipt, dict(record, status="verified", free_after=after))
        print(
            f"PASS Six tables matched before and after. Pool free space change {(after-before)/2**30:+.2f} GiB."
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="Clear the verified scratch shown in this run")
    parser.add_argument(
        "--pilot-images", action="store_true", help="Include single-link pilot NIfTI caches"
    )
    args = parser.parse_args()
    try:
        run(args.apply, args.pilot_images)
    except (ValueError, RuntimeError, KeyError, TypeError, OSError) as exc:
        sys.exit(f"Cleanup stopped. {exc}")
