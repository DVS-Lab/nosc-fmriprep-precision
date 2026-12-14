"""Compare early and late corrected reference averages without refitting fMRIPrep."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

from analysis.sharedreward.runner import locked
from noscflow.config import ROOT, read, require, save, timestamp
from noscflow.engine import acquire
from . import runner
from .experiment import KEYS, SIZES


def launch(jobs):
    with acquire(runner.LOCK) as lock:
        name = timestamp()
        log = runner.HOME / "logs" / (name + ".log")
        log.parent.mkdir(exist_ok=True, parents=True)
        status = runner.HOME / "logs" / (name + ".json")
        record = dict(log=str(log), status=str(status), jobs=jobs)
        save(status, dict(stage="Starting", at=name))
        save(runner.HOME / "launch.json", record)
        with log.open("x") as out:
            child = subprocess.Popen(
                [sys.executable, "-B", "-m", "analysis.split", "run", "--jobs", str(jobs)],
                cwd=ROOT,
                stdin=subprocess.DEVNULL,
                stdout=out,
                stderr=subprocess.STDOUT,
                start_new_session=True,
                pass_fds=(lock.fileno(),),
                env={**os.environ, "SPLIT_LOCK": str(lock.fileno())},
            )
        print(f"Detached split-reference PID {child.pid}. Log {log}")


def show(command):
    path = runner.HOME / "launch.json"
    if not path.is_file() and command == "status":
        print("No split-reference launch in this checkout")
        return
    require(path.is_file(), "No launch in this checkout")
    record = read(path)
    if command == "log":
        print(record["log"])
    elif command == "results":
        require("results" in record, "Results unavailable until preflight passes")
        print(record["results"])
    else:
        live = locked(runner.LOCK)
        state = read(record["status"])
        print("Runner", "active" if live else "idle", state["at"], state["stage"])
        if "completed" in state:
            print(f"{state['completed']}/{len(runner.plan())} matched runs verified")
        if "active" in state:
            count = 0
            for prefix, folder in state["active"].items():
                n = sum((Path(folder) / (key + ".txt")).is_file() for key in KEYS)
                count += n
                print(f"  {prefix} {n}/{len(KEYS)} transforms written")
            print(
                "Failed",
                state["failed"],
                "pending",
                state["pending"],
                "available GiB",
                state["available_gib"],
            )
            finished = state["completed"] - state["reused"]
            if live and finished >= 3:
                rate = (finished + count / len(KEYS)) / max(1, state["elapsed_seconds"])
                remaining = state["pending"] + len(state["active"]) - count / len(KEYS)
                print(
                    f"Approximate hours left at observed throughput {remaining/rate/3600:.2f}, plus final checks"
                )
        if "error" in state:
            print(state["error"])
        print("Log", record["log"])
        if "results" in record:
            print("Results", record["results"])
            if state["stage"] == "Verified":
                print((Path(record["results"]) / "report.md").read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["plan", "launch", "status", "log", "results", "run"])
    parser.add_argument("--jobs", type=int, default=6, choices=range(1, 9))
    args = parser.parse_args()
    if args.command == "plan":
        runs = runner.plan()
        print(f"{len(runs)} held-out runs, 2 time blocks, reference sizes {SIZES}")
        print(f"{len(runs)*len(KEYS)} registrations. Reuse corrected SBRef and full D.")
    elif args.command == "launch":
        launch(args.jobs)
    elif args.command == "run":
        inherited = os.environ.get("SPLIT_LOCK")
        require(inherited, "Use split-reference launch")
        with os.fdopen(int(inherited), "a+") as lock:
            runner.run(read(runner.HOME / "launch.json"), args.jobs, lock.fileno())
    else:
        show(args.command)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError) as exc:
        sys.exit(f"Split-reference stopped. {exc}")
