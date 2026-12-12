from __future__ import annotations

import argparse
import collections
import os
import shlex
import subprocess
import sys
from pathlib import Path

from .config import ROOT, checksum, execution_token, read, require, runs, save, timestamp, validate
from .engine import acquire, active, schedule, selected_jobs, verified_states
from .platform import fmriprep_args
from .report import summarize
from .run import Experiment

PUBLIC = (
    "manifests/inventory.tsv",
    "manifests/sessions.tsv",
    "manifests/selection.tsv",
    "manifests/inputs.tsv",
    "manifests/snapshot.json",
    "manifests/software.json",
    "qc/metrics.tsv",
    "qc/motion.tsv",
    "qc/pairs.tsv",
    "qc/contrasts.tsv",
    "qc/jobs.tsv",
    "qc/report.md",
    "figures/figure2.png",
    "figures/figure2.pdf",
)


def plan(exp):
    c = exp.c
    print(
        f"{c['name']}  |  {c['dataset']['accession']} {c['dataset']['tag']} @ {c['dataset']['commit']}"
    )
    for p in c["participants"]:
        print(
            f"sub-{p['subject']}: {len(runs(p))} runs; T1w sessions {p['anatomical_sessions']}; held out {p['holdout_session']}"
        )
    print("ID   coregistration   MEDIC reference")
    for k in c["conditions"]:
        print(f"{k['id']:4} {k['coreg']:16} {k['reference']}")
    print("Execution order (eligible jobs may overlap):")
    for j in exp.jobs:
        print(f"  {j.name:22} needs {', '.join(j.deps) or 'pinned inventory'}")
    print("Configured per-job ceilings", c["resources"])
    for cond in c["conditions"]:
        for level in ("minimal", "full"):
            if level == "minimal" or cond["id"] in c["full"]:
                print(
                    shlex.join(
                        [
                            "fmriprep",
                            *fmriprep_args(c, c["participants"][0]["subject"], level, cond, True),
                        ]
                    )
                )


def show_status(exp):
    held = active(ROOT / ".nosc/runner.lock")
    print("Runner", "active" if held else "idle")
    states = verified_states(exp.base, exp.jobs, exp.token)
    count = collections.Counter()
    for name, s in states.items():
        status = s["status"] if s["status"] != "running" or held else "interrupted"
        count[status] += 1
        detail = s.get("error") or (", ".join(s["blocked_by"]) if "blocked_by" in s else "")
        if status in {"running", "failed", "interrupted"}:
            detail += "  " + s.get("log", "")
        print(f"{name:24} {status:12} {detail}")
    print(" | ".join(f"{k} {n}" for k, n in sorted(count.items())))
    launch = exp.base / "launch.json"
    if launch.is_file():
        print("Supervisor log", read(launch)["log"])


def launch(exp, cfg, only):
    root_lock = ROOT / ".nosc/runner.lock"
    with acquire(root_lock) as lock:
        selected_jobs(exp.jobs, only)
        folder = exp.base / "logs"
        folder.mkdir(parents=True, exist_ok=True)
        log = folder / (timestamp() + "_supervisor.log")
        env = {**os.environ, "NOSC_INHERITED_LOCK": str(lock.fileno())}
        argv = [sys.executable, "-m", "noscflow.cli", "run", "--config", str(cfg)]
        if only:
            argv += ["--only", only]
        with log.open("x") as out:
            proc = subprocess.Popen(
                argv,
                stdout=out,
                stderr=subprocess.STDOUT,
                stdin=subprocess.DEVNULL,
                start_new_session=True,
                pass_fds=(lock.fileno(),),
                env=env,
                cwd=ROOT,
            )
        save(exp.base / "launch.json", {"pid": proc.pid, "log": str(log)})
        print(f"Started detached supervisor PID {proc.pid}. Log {log}")
        return proc


def main(argv=None):
    parser = argparse.ArgumentParser(description="Night Owls fMRIPrep precision experiment")
    parser.add_argument(
        "command",
        choices=[
            "dry-run",
            "preflight",
            "run",
            "launch",
            "resume",
            "status",
            "log",
            "summarize",
            "review",
            "stage-results",
        ],
    )
    parser.add_argument("--config", type=Path, default=ROOT / "config/pilot.json")
    parser.add_argument(
        "--only", help="Resume one condition or a fully qualified job and its prerequisites"
    )
    parser.add_argument("--job", help="Print the private log path of a specific job")
    args = parser.parse_args(argv)
    c = validate(read(args.config))
    exp = Experiment(c)
    if args.command == "dry-run":
        plan(exp)
        return 0
    soft = exp.base / "software.json"
    if soft.is_file():
        exp.token = execution_token(exp.sig, read(soft))
    if args.command == "status":
        show_status(exp)
    elif args.command == "log":
        if args.job:
            require(args.job in {j.name for j in exp.jobs}, "Invalid job name")
            f = exp.base / "jobs" / (args.job + ".json")
        else:
            f = exp.base / "launch.json"
        require(f.is_file() and "log" in read(f), "No execution log yet for this selection")
        print(read(f)["log"])
    elif args.command in {"launch", "resume"}:
        launch(exp, args.config.resolve(), args.only)
    elif args.command in {"preflight", "run"}:
        inherited = os.environ.pop("NOSC_INHERITED_LOCK", None)
        lock = os.fdopen(int(inherited), "r+") if inherited else acquire(ROOT / ".nosc/runner.lock")
        with lock:
            exp.lock_fd = lock.fileno()
            exp.preflight()
            if args.command == "run":
                jobs = selected_jobs(exp.jobs, args.only)

                def refresh():
                    try:
                        summarize(exp)
                    except Exception as exc:
                        if "report.lock" not in str(exc):
                            print(
                                f"Incremental report failed: {exc}. Processing continues.",
                                file=sys.stderr,
                            )

                ok = schedule(exp.base, jobs, exp.token, exp, c["resources"], refresh)
                summarize(exp)
                return 0 if ok else 1
    elif args.command == "summarize":
        require(soft.is_file(), "Run Linux2 preflight first")
        n = summarize(exp)
        print(f"Wrote qc/report.md with {n} matched estimates. Private Figure 1 is under {exp.base}.")
    else:
        require(
            soft.is_file() and (ROOT / "qc/report.md").is_file(),
            "Generate the Linux2 summary before staging",
        )
        with acquire(ROOT / ".nosc/report.lock"):
            receipt = ROOT / ".nosc/current-summary.json"
            require(
                receipt.is_file()
                and read(receipt)["token"] == exp.token
                and execution_token(exp.sig, read(ROOT / "manifests/software.json")) == exp.token
                and read(ROOT / "manifests/software.json")["analysis_signature"] == exp.sig,
                "The public summary and provenance must belong to this configuration. Run its preflight and summarize.",
            )
            candidates = []
            for rel in PUBLIC:
                path = ROOT / rel
                if path.is_file():
                    require(
                        not path.is_symlink() and path.stat().st_size < 5 * 1024**2,
                        "Unexpected public file type/size: " + rel,
                    )
                    candidates.append(rel)
            review = exp.base / "review.json"
            digests = {f: checksum(ROOT / f) for f in candidates}
            if args.command == "review":
                save(review, digests)
                print("\n".join(candidates))
            else:
                require(
                    review.is_file() and read(review) == digests,
                    "Results changed or no review snapshot exists. Run ./nosc review and inspect the listed files.",
                )
                staged = (
                    subprocess.check_output(["git", "diff", "--cached", "--name-only", "-z"], cwd=ROOT)
                    .decode()
                    .split("\0")
                )
                require(
                    set(filter(None, staged)) <= set(candidates),
                    "Unrelated changes already staged; commit them separately",
                )
                subprocess.run(["git", "add", "--", *candidates], cwd=ROOT, check=True)
                print("Staged the reviewed compact files. Inspect git diff --cached before committing.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError, RuntimeError, subprocess.SubprocessError) as err:
        print(f"Night Owls: {err}", file=sys.stderr)
        sys.exit(1)
