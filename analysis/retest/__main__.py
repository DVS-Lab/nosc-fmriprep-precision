"""Retest the original archive or read A–F and separate D/G measurements on Linux2."""

import argparse
import csv
import time
import os
from pathlib import Path
import subprocess
import sys
from . import assets
from analysis.sharedreward.runner import locked
from noscflow.config import ROOT, read, require, save, timestamp
from noscflow.engine import acquire

HOME = assets.HOME
LOCK = HOME / "runner.lock"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "command", choices=["archive", "launch", "status", "results", "log", "worker", "brief"]
    )
    p.add_argument("--jobs", type=int, choices=range(1, 9), default=4)
    args = p.parse_args()
    if args.command == "archive":
        from .archive import run

        run(HOME / "original")
        print(HOME / "original")
        return
    rec = HOME / "launch.json"
    if args.command == "launch":
        with acquire(LOCK) as lock:
            output = HOME / timestamp()
            output.mkdir(parents=True)
            log = output / "retest.log"
            save(rec, dict(results=str(output), log=str(log)))
            with log.open("x") as out:
                child = subprocess.Popen(
                    [
                        sys.executable,
                        "-B",
                        "-m",
                        "analysis.retest",
                        "worker",
                        "--jobs",
                        str(args.jobs),
                    ],
                    cwd=ROOT,
                    start_new_session=True,
                    pass_fds=(lock.fileno(),),
                    stdin=subprocess.DEVNULL,
                    env={**os.environ, "RETEST_FD": str(lock.fileno())},
                    stdout=out,
                    stderr=subprocess.STDOUT,
                )
            print(f"Detached retest PID {child.pid}. Log {log}")
    elif args.command == "worker":
        from .comparison import run

        with os.fdopen(int(os.environ["RETEST_FD"]), "a+"):
            run(Path(read(rec)["results"]), args.jobs)
            print("Finished both comparisons")
    elif args.command in ("status", "brief"):
        split = ROOT.parent / "nosc-split-reference/split-reference"
        if split.is_file():
            s = subprocess.run([str(split), "status"], capture_output=True, text=True)
            print("Split reference", *(s.stdout or s.stderr).splitlines()[:3], sep="\n")
        if rec.is_file():
            record = read(rec)
            if args.command == "brief":
                last = None
                while locked(LOCK):
                    lines = Path(record["log"]).read_text().splitlines()
                    if lines and lines[-1] != last:
                        last = lines[-1]
                        print(last, flush=True)
                    time.sleep(4)
                for group in ("ABCDEF", "DG"):
                    path = Path(record["results"]) / group
                    if not (path / "receipt.json").is_file():
                        continue
                    info = read(path / "receipt.json")
                    print(
                        group,
                        "eligible",
                        info["eligible"],
                        "paired",
                        info["paired"],
                        "complete on MRIQC",
                        info["complete_on_mriqc"],
                    )
                    with (path / "summary.tsv").open() as f:
                        rows = list(csv.DictReader(f, delimiter="\t"))
                    fields = (
                        "mean_run_icc",
                        "both_runs",
                        "session_means",
                        "person_var",
                        "visit_var",
                        "residual_var",
                        "adjusted_within_session_sd",
                    )
                    print("contrast measure strategy", *fields)
                    for row in rows:
                        if row["measure"] in ("BRS", "NAcc") and row["model"] in (
                            "motion_cosine_native_fit",
                            "workflow_comparison_native_fit",
                        ):
                            print(
                                row["contrast"],
                                row["measure"],
                                row["strategy"],
                                *(f"{float(row[k]):.4g}" if row[k] else "-" for k in fields),
                            )
            print("Retest", "active" if locked(LOCK) else "idle")
            print("\n".join(Path(record["log"]).read_text().splitlines()[-6:]))
            print("Results", record["results"])
        else:
            print("No retest launch here")
    else:
        require(rec.is_file(), "No retest launch here")
        print(read(rec)[args.command])


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError, ValueError) as exc:
        sys.exit(f"Retest stopped. {exc}")
