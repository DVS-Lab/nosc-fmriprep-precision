"""One-time, detached handoff from the original cohort to corrected G validation."""

import argparse
import fcntl
import os
import subprocess
import sys
from pathlib import Path

import nibabel as nb

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from noscflow.cli import run_jobs
from noscflow.config import (
    ROOT,
    checksum,
    execution_token,
    read,
    require,
    runs,
    save,
    timestamp,
    validate,
)
from noscflow.engine import acquire, getstate, selected_jobs, statefile, verified_states
from noscflow.resources import limits
from noscflow.run import Experiment, verify_frame_zero

# These signatures pin the entire scientific configuration, run list and Python
# package on each side of this specific validation change. No general cache alias.
SOURCE = "0fa5c2987aea3ce6"
TARGET = "4ce90bc2e465aa6f"
REVISIONS = {"1d7d5083b7e509fd9d24de5013184689e4dca0a9", "5b422a3b00d00ff5ff523358f159f426fd6f0a1f"}


def source(exp):
    base = ROOT / ".nosc" / SOURCE
    require(exp.sig == TARGET, "Recovery is specific to the reviewed frame-zero fix")
    require((base / "software.json").is_file(), "Original Linux2 cohort required in this checkout")
    software = read(base / "software.json")
    require(
        software["analysis_signature"] == SOURCE and software["workflow_commit"] in REVISIONS,
        "Unrecognized source implementation",
    )
    require(read(base / "config.json") == exp.c, "Cohort configuration differs from original")
    return base, software


def check_fields(exp):
    """Only inspect failed artifacts. Never send them to a new fMRIPrep job."""
    base, software = source(exp)
    token = execution_token(SOURCE, software)
    total = 0
    for person in exp.c["participants"]:
        name = person["subject"] + ".static-G"
        state = getstate(base, name)
        require(
            state["status"] == "failed" and state["token"] == token, f"Unexpected state for {name}"
        )
        key = Path(SOURCE) / name / state["generation"]
        failures = read(ROOT / "work" / key / "static-errors.json")
        expected = runs(person)
        require(
            failures == {r.prefix: "G frame-zero extraction mismatch" for r in expected},
            f"{name} has a different failure pattern",
        )
        for r in expected:
            stem = r.prefix.replace("_task-", "_acq-")
            src = Path(exp.c["paths"]["scratch"]) / key / r.prefix / (stem + "_fieldmaps.nii")
            dst = ROOT / "bids" / key / r.folder.parent / "fmap" / (stem + "_fieldmap.nii.gz")
            try:
                verify_frame_zero(nb.load(src), nb.load(dst), "fieldmap")
            except (ValueError, OSError, nb.filebasedimages.ImageFileError) as exc:
                raise ValueError(f"{r.prefix}: {exc}") from exc
        print(f"{name}: verified {len(expected)} saved fieldmap extractions", flush=True)
        total += len(expected)
    return total


def import_products(exp):
    """Verify dependencies in the old tree, then reference the same files from fresh receipts."""
    base, software = source(exp)
    old_token = execution_token(SOURCE, software)
    require(execution_token(exp.sig, software) == exp.token, "Image or software versions changed")
    require(read(base / "files.json") == exp.records, "Preflight inputs differ from source cohort")
    states = verified_states(base, exp.jobs, old_token)
    reused = {}
    for job in exp.jobs:
        if job.condition == "G":
            continue
        state = states[job.name]
        require(
            state["status"] not in {"running", "stale"},
            f"Cannot transfer {job.name}: {state['status']}",
        )
        if state["status"] != "completed":
            continue
        origin = dict(
            signature=SOURCE,
            token=old_token,
            workflow_commit=software["workflow_commit"],
            receipt_sha256=checksum(statefile(base, job.name)),
        )
        reused[job.name] = dict(state, token=exp.token, imported_from=origin)

    for job in selected_jobs(exp.jobs, "G"):
        if job.condition != "G":
            require(
                job.name in reused and not reused[job.name]["product"].get("unavailable_files"),
                f"G prerequisite {job.name} not reusable",
            )
    for name, state in reused.items():
        path = statefile(exp.base, name)
        require(
            not path.exists() or read(path) == state, f"Destination already has a different {name}"
        )
    for name, state in reused.items():
        path = statefile(exp.base, name)
        if not path.exists():
            save(path, state)
    verified = verified_states(exp.base, exp.jobs, exp.token)
    require(
        all(verified[k]["status"] == "completed" for k in reused),
        "Imported products failed verification",
    )
    save(
        exp.base / "reuse.json",
        dict(
            source=SOURCE,
            target=exp.sig,
            at=timestamp(),
            jobs={k: v["imported_from"] for k, v in reused.items()},
        ),
    )
    print(f"Reverified {len(reused)} non-G jobs. Results {exp.public}", flush=True)


def recover(exp, revision):
    path = exp.base / "launch.json"
    print("Waiting for the original supervisor to release the runner lock.", flush=True)
    with (ROOT / ".nosc/runner.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        config = validate(read(ROOT / "config/cohort.json"))
        require(
            head() == revision and config == exp.c and Experiment(config).sig == TARGET,
            "Checkout changed while waiting. Recheck before recovery.",
        )
        record = read(path)
        require(record["pid"] == os.getpid(), "Recovery launch was superseded")
        base, _ = source(exp)
        exp.lock_fd = lock.fileno()
        save(exp.base / "limits.json", limits(base, exp.c["resources"]))
        exp.preflight()
        import_products(exp)
        record.pop("waiting_for", None)
        save(path, record)
        print("Starting G only. Original attempts and outputs remain in place.", flush=True)
        return run_jobs(exp, "G")


def head():
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()


def queue(exp, count):
    with acquire(exp.base / "recovery.lock") as guard:
        require(
            not (exp.base / "reuse.json").exists(),
            "Recovery already imported. Use ./nosc cohort resume --only G if needed.",
        )
        folder = exp.base / "logs"
        folder.mkdir(exist_ok=True)
        log = folder / (timestamp() + "_recover-g.log")
        # The pipe holds the worker until the launch record is durably visible.
        with log.open("x") as stream:
            proc = subprocess.Popen(
                [sys.executable, str(Path(__file__).resolve()), "--worker", head()],
                cwd=ROOT,
                stdin=subprocess.PIPE,
                stdout=stream,
                stderr=subprocess.STDOUT,
                start_new_session=True,
                pass_fds=(guard.fileno(),),
            )
            with proc.stdin:
                save(
                    exp.base / "launch.json",
                    dict(pid=proc.pid, log=str(log), waiting_for=SOURCE, verified_fields=count),
                )
                proc.stdin.write(b"start\n")
        print(f"Queued detached G recovery PID {proc.pid}. Log {log}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument(
        "--check", action="store_true", help="Inspect all saved fields without scheduling"
    )
    action.add_argument(
        "--queue", action="store_true", help="Check, detach, then wait for the existing runner"
    )
    action.add_argument("--worker", help=argparse.SUPPRESS)
    args = parser.parse_args()
    exp = Experiment(validate(read(ROOT / "config/cohort.json")))
    if args.worker:
        require(sys.stdin.buffer.readline() == b"start\n", "Missing recovery launch record")
        return recover(exp, args.worker)
    count = check_fields(exp)
    print(f"Verified {count} saved G fieldmaps. Fresh attempts will also check magnitudes.")
    if args.queue:
        queue(exp, count)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, KeyError, OSError, RuntimeError, subprocess.SubprocessError) as exc:
        sys.exit(f"G recovery stopped: {exc}")
