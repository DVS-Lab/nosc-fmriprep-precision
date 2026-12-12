"""Detached Shared Reward analysis. The preprocessing checkout is a read-only source."""

from __future__ import annotations

import argparse
import collections
import fcntl
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from analysis.fit_resources import FEAT_RAM_GIB, record_software, result_id
from noscflow.config import ROOT, atomic, read, require, save, timestamp
from noscflow.dataset import tsv
from noscflow.engine import acquire
from noscflow.platform import memory_cpu
from .inputs import RECOVERY, digest, plan, resolve, snapshot
from .jobs import fit, fsl, identity, reusable
from .reliability import summarize

HOME = ROOT / ".nosc/sharedreward"


def locked(path):
    if not path.is_file():
        return False
    with path.open("rb") as fd:
        try:
            fcntl.flock(fd, fcntl.LOCK_SH | fcntl.LOCK_NB)
        except BlockingIOError:
            return True
        return False


def upstream_active(root):
    return any(locked(root / ".nosc" / p) for p in ("runner.lock", RECOVERY + "/recovery.lock"))


def capacity(jobs, info, free_gib):
    # Yield to the preprocessing study, including its 700 GiB disk reserve.
    cpu = int(info["cpus"] - info["load"] - 16)
    memory = int((info["available_gib"] - 24) / FEAT_RAM_GIB)
    disk = int((free_gib - 800) / 8)
    return max(0, min(jobs, cpu, memory, disk))


def collect(base, tasks, source, model_id, attempted):
    sig, states, manifest = source
    inventory, records, ready = [], [], []
    for task in tasks:
        name = task["id"]
        item = dict(job=name, status="waiting", reason="", excluded_onsets="", partial_events="")
        inventory.append(item)
        try:
            data = resolve(task, states)
            event_sha = manifest[data["event_file"]]["sha256"]
        except (ValueError, OSError, KeyError) as exc:
            item.update(reason=str(exc))
            continue
        token = digest([model_id, task, data, event_sha])
        receipt = base / "jobs" / (name + ".json")
        state = read(receipt) if receipt.is_file() else {}
        if reusable(state, token):
            item.update(
                status="completed",
                excluded_onsets=state["events_excluded"],
                partial_events=state["partial_events"],
            )
            records.append(state["record"])
        elif token in attempted:
            item.update(status="failed", reason=state.get("error", "Output verification failed"))
        else:
            item.update(status="ready")
            ready.append((task, data, event_sha, token))
    return inventory, records, ready


def publish(base, inventory, records, sig, reason):
    atomic(base / "jobs.tsv", tsv(inventory, list(inventory[0])))
    counts = collections.Counter(row["status"] for row in inventory)
    result = dict(at=timestamp(), cohort=sig, counts=counts, activity=reason)
    save(base / "status.json", result)
    print(sig, dict(counts), reason, flush=True)


def report(base, records):
    qc = base / "qc"
    qc.mkdir(exist_ok=True)
    rows = summarize(records, qc)
    text = [
        "# Shared Reward held-out task maps",
        "",
        "The primary contrast is the stranger minus computer difference in reward versus punishment (COPE14). "
        "COPE11 sums reward versus punishment across partners. These are within-person spatial correlations of unthresholded T1w effects. "
        "Each paired difference uses the same four-map support, motion and nonsteady-state frame identities. "
        "Participants contribute equally after taking run medians within visits and visit medians within participants.",
        "",
        f"{len(records)} of 630 run models verified. Counts include repeated measurements. "
        "See pairs.tsv and contrasts.tsv for coverage, unavailable comparisons and reasons.",
        "",
        "|Effect|Measure|Condition or comparison|Participants|Held-out visits|Pairs|Median|Range across participants|",
        "|---|---|---|---:|---:|---:|---:|---|",
    ]
    for r in rows:
        if r["participant"] != "pooled":
            continue
        value = (
            f"{r['median']:.5f}|{r['minimum']:.5f} to {r['maximum']:.5f}"
            if r["participants"]
            else "pending|—"
        )
        text.append(
            f"|{r['cope']}|{r['metric']}|{r['contrast']}|{r['participants']}|{r['sessions']}|{r['observations']}/{r['expected']}|{value}|"
        )
    atomic(qc / "report.md", "\n".join(text) + "\n")
    print(f"Updated {qc/'report.md'}", flush=True)


def supervise(root, base, software, tasks, jobs, lock_fd):
    try:
        os.nice(10)
    except PermissionError:
        print("Host limits niceness changes. Keeping resource checks active.", flush=True)
    model_id = result_id(software)
    record_software(base, software)
    attempted = set()
    previous = None
    first = True
    failures = 0
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        while True:
            # Recheck the locks before the snapshot. An upstream completion during
            # the scan then gets another poll instead of losing the final outputs.
            watching = upstream_active(root)
            source = snapshot(root)
            inventory, records, ready = collect(base, tasks, source, model_id, attempted)
            fingerprint = digest(records)
            if fingerprint != previous and (
                previous is None or len(records) % 12 < jobs or not ready or len(records) <= 4
            ):
                report(base, records)
                previous = fingerprint
            if failures >= 3:
                publish(
                    base,
                    inventory,
                    records,
                    source[0],
                    "Stopped after repeated FEAT errors. Check jobs.tsv.",
                )
                return 1
            if not ready:
                if not watching or len(records) == len(tasks):
                    publish(base, inventory, records, source[0], "Finished available inputs")
                    return int(len(records) != len(tasks))
                publish(base, inventory, records, source[0], "Waiting for verified full outputs")
                time.sleep(120)
                continue
            free = shutil.disk_usage(base).free / 2**30
            info = memory_cpu()
            slots = capacity(jobs, info, free)
            if not slots:
                publish(
                    base,
                    inventory,
                    records,
                    source[0],
                    f"Waiting for resources. RAM {info['available_gib']:.1f} GiB, load {info['load']:.1f}, disk {free:.0f} GiB",
                )
                if free < 808 and not watching:
                    return 1
                time.sleep(60)
                continue
            batch = ready[: 1 if first else slots]
            first = False
            selected = {t["id"] for t, *_ in batch}
            for row in inventory:
                if row["job"] in selected:
                    row.update(status="running")
            publish(base, inventory, records, source[0], "Fitting " + ", ".join(sorted(selected)))
            futures = []
            for args in batch:
                attempted.add(args[-1])
                futures.append(pool.submit(fit, base, *args, software["fsl"]["feat"], lock_fd))
            for future in futures:
                failures = 0 if future.result()["status"] == "completed" else failures + 1


def launch(base, workers, software_hash):
    with acquire(HOME / "runner.lock") as lock:
        log = base / "logs" / (timestamp() + ".log")
        log.parent.mkdir(parents=True, exist_ok=True)
        with log.open("x") as out:
            child = subprocess.Popen(
                [
                    sys.executable,
                    "-m",
                    "analysis.sharedreward.runner",
                    "run",
                    "--jobs",
                    str(workers),
                ],
                cwd=ROOT,
                stdin=subprocess.DEVNULL,
                stdout=out,
                stderr=subprocess.STDOUT,
                env={**os.environ, "SR_LOCK": str(lock.fileno()), "SR_ID": software_hash},
                pass_fds=(lock.fileno(),),
                start_new_session=True,
            )
        save(HOME / "launch.json", dict(pid=child.pid, base=str(base), log=str(log)))
        print(f"Detached Shared Reward PID {child.pid}. Log {log}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "command", choices=["plan", "check", "launch", "run", "status", "log", "results"]
    )
    parser.add_argument("--jobs", type=int, choices=range(1, 5), default=2)
    args = parser.parse_args()
    if args.command in {"status", "log", "results"}:
        require((HOME / "launch.json").exists(), "No Shared Reward launch yet")
        last = read(HOME / "launch.json")
        base = Path(last["base"])
        if args.command == "log":
            print(last["log"])
        elif args.command == "results":
            print(base / "qc")
        else:
            print("Shared Reward", "active" if locked(HOME / "runner.lock") else "idle")
            if (base / "status.json").exists():
                s = read(base / "status.json")
                print(s["at"], s["cohort"], s["counts"], s["activity"])
            print("Log", last["log"])
            print("Results", base / "qc")
        return 0
    tasks = plan()
    if args.command == "plan":
        print(tsv(tasks, list(tasks[0])), end="")
        return 0
    root = Path(os.environ["NOSC_COHORT_ROOT"]).resolve()
    require(root != ROOT, "Use a separate Shared Reward checkout to keep preprocessing unchanged.")
    installation = fsl()
    software = identity(installation)
    model_id = result_id(software)
    base = HOME / model_id[:16]
    if args.command == "run":
        inherited = os.environ.pop("SR_LOCK", None)
        if inherited:
            require(os.environ.pop("SR_ID") == digest(software), "Model changed during launch")
        with (
            os.fdopen(int(inherited), "r+") if inherited else acquire(HOME / "runner.lock")
        ) as lock:
            return supervise(root, base, software, tasks, args.jobs, lock.fileno())
    source = snapshot(root)
    inventory, records, ready = collect(base, tasks, source, model_id, set())
    print(
        f"FSL {installation['version']}, cohort {source[0]}, {len(tasks)} planned, {len(ready)} ready, {len(records)} verified"
    )
    print("Results", base / "qc")
    if not ready:
        print("Upstream", dict(collections.Counter(r["reason"] for r in inventory if r["reason"])))
    if args.command == "launch":
        require(sys.platform.startswith("linux"), "Launch on Linux2. Use plan or check locally.")
        require(
            ready or upstream_active(root) or records, "No verified full jobs or active cohort."
        )
        launch(base, args.jobs, digest(software))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, KeyError, RuntimeError, subprocess.SubprocessError) as exc:
        sys.exit(f"Shared Reward: {exc}")
