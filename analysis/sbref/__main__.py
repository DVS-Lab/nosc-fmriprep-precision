"""Detached minimal fMRIPrep rerun. Use ./nosc sbref in a sibling checkout."""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys

from noscflow.cli import show_status, show_utilization
from noscflow.config import ROOT, atomic, execution_token, read, require, save, timestamp
from noscflow.engine import acquire, schedule, verified_states
from noscflow.resources import Governor, process_usage
from .runner import SOURCE, RECOVERY, Study, config, imported


class SharedGovernor(Governor):
    """Keep the rerun inside the host limits alongside the other supervisor."""

    def begin(self, running, waiting=()):
        super().begin(running, waiting)
        budget = config()["resources"]
        sibling = self.exp.source / ".nosc"
        # Count the active cohort or G recovery from its private job receipts.
        # Job reservations protect against calls still starting up.
        other = []
        for sig in (SOURCE, RECOVERY):
            folder = sibling / sig
            for path in (folder / "jobs").glob("*.json"):
                j = read(path)
                if (
                    j["status"] == "running"
                    and j.get("pid")
                    and os.path.isdir("/proc/" + str(j["pid"]))
                ):
                    other.append((j["pid"], path.stem.split(".")[1].split("-")[0]))
        stages = budget["stages"]
        self.snap["other_cohort_jobs"] = len(other)
        for key in ("cpus", "memory_gib"):
            used = sum(stages[k][key] for _, k in other)
            own = sum(stages[j.kind][key] for j in running)
            self.free[key] = min(self.free[key], budget["max_" + key] - used - own)
            if key == "memory_gib":
                resident = sum(process_usage(pid)[1] for pid in {p for p, _ in other})
                self.free[key] = min(
                    self.free[key],
                    self.snap["available_gib"]
                    - self.r["reserve_gib"]
                    - max(0, used - resident)
                    - max(0, own - self.snap["cohort_anon_gib"]),
                )
        self.free["jobs"] = min(self.free["jobs"], budget["jobs"] - len(other) - len(running))


def update(exp):
    from noscflow.report import summarize

    summarize(exp)
    qc = exp.public / "qc"
    states = verified_states(exp.base, exp.jobs, exp.token)
    rows = ["participant\tcondition\trun\tused_sbref\treference_source"]
    for j in exp.jobs:
        s = states[j.name]
        if j.kind != "minimal" or s["status"] != "completed":
            continue
        for run, audit in s["product"]["sbref_audit"].items():
            rows.append(
                "\t".join([j.sub, j.condition, run, str(int(audit["used"])), audit["source"]])
            )
    atomic(qc / "reference-sources.tsv", "\n".join(rows) + "\n")
    report = qc / "report.md"
    text = report.read_text().replace(
        "G contrasts the legacy static workflow with the complete dynamic workflow.",
        "This spatial rerun verifies the shortest-echo magnitude SBRef in every A, B, C and E "
        "reference and reuses the original corrected-bold controls D and F. "
        "See reference-sources.tsv for run-level sources. G and temporal analyses remain separate.",
    )
    atomic(report, text)


def run(exp):
    inherited = os.environ.pop("NOSC_SBREF_LOCK", None)
    lock = ROOT / ".nosc/runner.lock"
    with os.fdopen(int(inherited), "r+") if inherited else acquire(lock) as fd:
        exp.lock_fd = fd.fileno()
        exp.preflight()
        governor = SharedGovernor(exp)
        governor.plan()

        def refresh():
            try:
                update(exp)
            except Exception as exc:
                print("Incremental report failed", exc, flush=True)

        ok = schedule(
            exp.base, exp.jobs, exp.token, exp, exp.c["resources"], refresh, governor=governor
        )
        update(exp)
        if ok:
            with (exp.public / "qc/summary.tsv").open() as f:
                counts = {
                    r["contrast"]: (r["participants"], r["sessions"], r["observations"])
                    for r in csv.DictReader(f, delimiter="\t")
                    if r["participant"] == "pooled"
                    and r["series"] == "reference"
                    and r["metric"] == "pearson_cross-session"
                }
            require(
                all(counts.get(k) == ("4", "12", "56") for k in exp.c["contrasts"]),
                f"Incomplete paired coverage. Inspect {exp.public}/qc/summary.tsv",
            )
        print("SBRef spatial rerun", "complete" if ok else "incomplete. Check ./nosc sbref status")
        return 0 if ok else 1


def launch(exp):
    exp.source_info()
    with acquire(ROOT / ".nosc/runner.lock") as lock:
        log = exp.base / "logs" / (timestamp() + "_sbref.log")
        log.parent.mkdir(exist_ok=True, parents=True)
        with log.open("x") as out:
            proc = subprocess.Popen(
                [sys.executable, "-m", "analysis.sbref", "run"],
                cwd=ROOT,
                stdin=subprocess.DEVNULL,
                stdout=out,
                stderr=subprocess.STDOUT,
                start_new_session=True,
                pass_fds=(lock.fileno(),),
                env={**os.environ, "NOSC_SBREF_LOCK": str(lock.fileno())},
            )
        save(exp.base / "launch.json", dict(pid=proc.pid, log=str(log)))
        print(f"Started detached SBRef supervisor PID {proc.pid}. Log {log}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "command",
        choices=["launch", "resume", "status", "utilization", "log", "results", "dry-run", "run"],
    )
    parser.add_argument("--job")
    args = parser.parse_args()
    exp = Study()
    if args.command == "run":
        return run(exp)
    if args.command in ("launch", "resume"):
        launch(exp)
    elif args.command == "dry-run":
        print("SBRef magnitude-only rerun. Source", exp.source, SOURCE)
        for j in exp.jobs:
            print(j.name, "verify and reuse" if imported(j) else "run")
        print("Results", exp.public)
    elif args.command == "results":
        print(exp.public / "qc")
    elif args.command == "log":
        if args.job:
            require(args.job in {j.name for j in exp.jobs}, "Invalid job name")
        f = exp.base / "jobs" / (args.job + ".json") if args.job else exp.base / "launch.json"
        require(f.is_file() and "log" in read(f), "No matching run yet")
        print(read(f)["log"])
    elif args.command == "utilization":
        show_utilization(exp)
    else:
        soft = exp.base / "software.json"
        if soft.is_file():
            exp.token = execution_token(exp.sig, read(soft))
        show_status(exp)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, KeyError, RuntimeError, OSError, subprocess.SubprocessError) as exc:
        sys.exit(f"SBRef rerun stopped: {exc}")
