from __future__ import annotations

import argparse
import collections
import os
import shlex
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from .config import (
    ROOT,
    checksum,
    execution_token,
    holdouts,
    public_root,
    read,
    require,
    runs,
    save,
    timestamp,
    validate,
)
from .engine import acquire, active, schedule, selected_jobs, verified_states
from .platform import fmriprep_args
from .run import Experiment
from .resources import Governor, LIMITS, limits, validate_limits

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
    "qc/summary.tsv",
    "qc/omissions.tsv",
    "qc/report.md",
    "figures/figure2.png",
    "figures/figure2.pdf",
)


def summarize(exp):
    # Defer Matplotlib's first font scan until the report worker needs it.
    from .report import summarize as render_summary

    return render_summary(exp)


def plan(exp):
    c = exp.c
    print(
        f"{c['name']}  |  {c['dataset']['accession']} {c['dataset']['tag']} @ {c['dataset']['commit']}"
    )
    for p in c["participants"]:
        print(
            f"sub-{p['subject']}: {len(runs(p))} runs; T1w sessions {p['anatomical_sessions']}; held out {sorted(holdouts(p))}"
        )
    print("ID   coregistration   MEDIC reference")
    for k in c["conditions"]:
        print(f"{k['id']:4} {k['coreg']:16} {k['reference']}")
    print("Execution order (eligible jobs may overlap):")
    for j in exp.jobs:
        print(f"  {j.name:22} needs {', '.join(j.deps) or 'pinned inventory'}")
    print("Configured per-job ceilings", c["resources"])
    print("Shared anatomy and registration", exp.registration)
    print("Result directory", exp.public)
    for cond in c["conditions"]:
        for level in ("minimal", "full"):
            if level == "minimal" or cond["id"] in c["full"]:
                print(
                    shlex.join(
                        [
                            "fmriprep",
                            *fmriprep_args(
                                {
                                    **c,
                                    "resources": {
                                        **c["resources"],
                                        **c["resources"].get("stages", {}).get(level, {}),
                                    },
                                },
                                c["participants"][0]["subject"],
                                level,
                                cond,
                                True,
                            ),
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
        if status == "completed" and "cohort" in exp.c:
            product = s.get("product", {})
            if "verified_images" in product:
                detail = (
                    f"{product['verified_images']} images verified, "
                    f"{product['unavailable_files']} files unavailable, "
                    f"{len(product['omitted'])} unplanned run omissions"
                )
            elif "cache_hits" in product:
                detail = f"verified reuse {product['cache_hits']}"
            elif product.get("omitted"):
                detail = f"{len(product['omitted'])} omissions, see qc/omissions.tsv"
        print(f"{name:24} {status:12} {detail}")
    print(" | ".join(f"{k} {n}" for k, n in sorted(count.items())))
    launch = exp.base / "launch.json"
    if launch.is_file():
        print("Supervisor log", read(launch)["log"])
    if "cohort" in exp.c:
        print("Results", exp.public)
        show_utilization(exp)


def show_utilization(exp):
    print("Admission limits", limits(exp.base, exp.c["resources"]))
    path = exp.base / "utilization.json"
    if path.is_file():
        s = read(path)
        print(
            f"Sample {s['at']}  host CPU {s['cpu_percent']}%  cohort {s['cohort_cores']} cores  "
            f"available {s['available_gib']} GiB RAM  load {s['load']}"
        )
        print("Active", s["active_count"], " ".join(s["active"]), "waiting", s["waiting"])
        print(
            "Pilot active",
            s["pilot_active"],
            "pilot cores",
            s.get("pilot_cores"),
            "remaining capacity",
            s["remaining"],
        )
        print(
            "Storage GiB",
            s["storage_gib"],
            "free project/scratch GiB",
            s["project_free_gib"],
            s["scratch_free_gib"],
        )
        print("Storage estimates calibrated for", s["calibrated_stages"])
        if s.get("stage_observations"):
            print("Completed jobs by stage", s["stage_observations"])
        from .scratch import history

        count, total = history(exp.base)
        print(
            f"Cleared verified scratch for {count} attempts ({total:.2f} GiB allocated before removal)"
        )
    else:
        print("Waiting for the first scheduler sample")


def launch(exp, cfg, only):
    root_lock = ROOT / ".nosc/runner.lock"
    with acquire(root_lock) as lock:
        require(
            not (root_lock.parent / "retiring.json").exists(),
            "A previous pilot is retiring. Use switch-pilot to finish the transition.",
        )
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


def detached_runner(receipt, cfg, procfs):
    record = read(receipt)
    pid = record["pid"]
    proc = procfs / str(pid)
    log = Path(record["log"])
    try:
        args = (proc / "cmdline").read_bytes().decode().rstrip("\0").split("\0")
        if (
            pid <= 1
            or proc.stat().st_uid != os.getuid()
            or os.getsid(pid) != pid
            or os.getpgid(pid) != pid
            or (proc / "cwd").resolve() != ROOT.resolve()
            or args[1:5] != ["-m", "noscflow.cli", "run", "--config"]
            or len(args) < 6
            or Path(args[5]).resolve() != cfg
            or log.parent != receipt.parent / "logs"
            or not (proc / "fd/1").samefile(log)
        ):
            return None
        lock = ROOT / ".nosc/runner.lock"
        if any(os.path.realpath(fd) == str(lock.resolve()) for fd in (proc / "fd").iterdir()):
            return pid
    except (FileNotFoundError, ProcessLookupError, PermissionError):
        pass
    return None


def process_info(directory):
    try:
        # Linux proc(5): comm may contain spaces and parentheses.
        if directory.stat().st_uid == os.getuid():
            fields = (directory / "stat").read_text().rsplit(")", 1)[1].split()
            if fields[0] not in {"Z", "X"}:
                return int(fields[1]), int(fields[2]), int(fields[3]), int(fields[19])
    except (FileNotFoundError, ProcessLookupError, PermissionError):
        pass
    return None


def switch_pilot(exp, cfg, procfs=Path("/proc")):
    state = ROOT / ".nosc"
    lock = state / "runner.lock"
    retirement = state / "retiring.json"
    with acquire(state / "switch.lock"):
        matches = []
        if active(lock):
            matches = [
                (receipt.parent, pid)
                for receipt in state.glob("*/launch.json")
                if (pid := detached_runner(receipt, cfg, procfs)) is not None
            ]
            require(
                len(matches) == 1 or (not matches and retirement.is_file()),
                "Could not identify one detached runner for this checkout and config. Check its supervisor log.",
            )
        if matches:
            generation, pid = matches[0]
            if generation == exp.base:
                print(f"Current pilot is already running under PID {pid}.")
                return
            processes = {
                int(p.name): info
                for p in procfs.glob("[0-9]*")
                if (info := process_info(p)) is not None
            }
            require(pid in processes, "Supervisor exited during inspection. Retry the switch.")
            family = {p for p, (_, _, sid, _) in processes.items() if sid == pid}
            while descendants := {p for p, info in processes.items() if info[0] in family} - family:
                family.update(descendants)
            require(
                detached_runner(generation / "launch.json", cfg, procfs) == pid,
                "Supervisor identity changed during inspection. Retry the switch.",
            )
            save(retirement, {str(p): processes[p][3] for p in family})
            print(
                f"Stopping previous pilot PID {pid} and its workers. Inputs and attempt directories are retained.",
                flush=True,
            )
            os.killpg(pid, signal.SIGTERM)
            for child in family:
                # Some container workers start a separate process group or session.
                info = process_info(procfs / str(child))
                if info and info[1] != pid and info[3] == processes[child][3]:
                    try:
                        os.kill(child, signal.SIGTERM)
                    except ProcessLookupError:
                        pass
        if retirement.is_file():
            recorded = read(retirement)
            until = time.monotonic() + 45
            while True:
                alive = any(
                    (info := process_info(procfs / pid)) and info[3] == start
                    for pid, start in recorded.items()
                )
                if not alive and not active(lock):
                    break
                require(
                    time.monotonic() < until,
                    "Previous pilot is still exiting. Run switch-pilot again to continue waiting.",
                )
                time.sleep(0.25)
            retirement.unlink()
        launch(exp, cfg, None)


def run_jobs(exp, only):
    """Schedule under the caller's runner lock after preflight and any verified imports."""
    c = exp.c
    jobs = selected_jobs(exp.jobs, only)

    def refresh():
        try:
            summarize(exp)
        except Exception as exc:
            if "report.lock" not in str(exc):
                print(
                    f"Incremental report failed: {exc}. Processing continues.",
                    file=sys.stderr,
                )

    governor = Governor(exp) if "cohort" in c else None
    # Keep one incremental report in progress and at most one queued.
    # Rendering a large cohort must not stall admission or telemetry.
    with ThreadPoolExecutor(max_workers=1) as reports:
        latest = None

        def request_refresh():
            nonlocal latest
            if latest is None or latest.done() or latest.running():
                latest = reports.submit(refresh)

        ok = schedule(
            exp.base,
            jobs,
            exp.token,
            exp,
            c["resources"],
            request_refresh if governor else refresh,
            governor=governor,
        )
    summarize(exp)
    return 0 if ok else 1


def main(argv=None):
    parser = argparse.ArgumentParser(description="Night Owls fMRIPrep precision experiment")
    parser.add_argument(
        "command",
        choices=[
            "dry-run",
            "audit",
            "preflight",
            "run",
            "launch",
            "resume",
            "switch-pilot",
            "status",
            "utilization",
            "scratch",
            "tune",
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
    for key in LIMITS:
        parser.add_argument("--" + key.replace("_", "-"), type=int)
    args = parser.parse_args(argv)
    c = validate(read(args.config))
    exp = Experiment(c)
    # A new verification version may wait for hours on the old runner.
    # Keep monitoring the active study until its receipts have transferred.
    launch_file = exp.base / "launch.json"
    if "cohort" in c:
        original = "0fa5c2987aea3ce6"
        previous = ROOT / ".nosc" / original
        record = read(launch_file) if launch_file.is_file() else {}
        waiting = record.get("waiting_for") == original
        monitor = args.command in {"status", "utilization", "tune"} or (
            args.command == "log" and (args.job or not record)
        )
        if (
            monitor
            and exp.sig != original
            and (
                waiting
                or (
                    not record
                    and not (exp.base / "software.json").exists()
                    and (previous / "software.json").is_file()
                    and read(previous / "config.json") == c
                )
            )
        ):
            if args.command != "log":
                if waiting:
                    state = "queued" if active(exp.base / "recovery.lock") else "stopped"
                    print(f"G recovery {state}. Log {record['log']}")
                print(f"Showing source cohort {original}.")
            exp.sig, exp.base, exp.public = original, previous, public_root(c, original)
        if args.command in {"launch", "resume", "preflight", "run"}:
            require(
                not waiting, "G recovery has not transferred the source cohort yet. Check its log."
            )
    updates = {key: getattr(args, key) for key in LIMITS if getattr(args, key) is not None}
    require(not updates or args.command == "tune", "Use tune for admission limits")
    if args.command in {"utilization", "tune"}:
        require("cohort" in c, "Use ./nosc cohort for adaptive resource control")
        if args.command == "tune":
            require(updates, "Set --jobs, --max-cpus or --max-memory-gib")
            with acquire(exp.base / "limits.lock"):
                settings = {**limits(exp.base, c["resources"]), **updates}
                validate_limits(settings, c["resources"])
                save(exp.base / "limits.json", settings)
        show_utilization(exp)
        return 0
    if args.command == "dry-run":
        plan(exp)
        return 0
    if args.command == "audit":
        from .cohort import audit_headers
        from .dataset import catalog

        require("cohort" in c, "Use ./nosc cohort audit")
        audit = exp.base / "audits" / timestamp()
        audit_headers(c, catalog(audit, c["dataset"]), audit)
        return 0
    soft = exp.base / "software.json"
    if soft.is_file():
        exp.token = execution_token(exp.sig, read(soft))
    if args.command == "scratch":
        from .scratch import preview

        require("cohort" in c and exp.token, "Run cohort preflight first")
        preview(exp)
    elif args.command == "status":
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
    elif args.command == "switch-pilot":
        require("cohort" not in c, "Use cohort launch from the cohort checkout")
        require(not args.only, "switch-pilot starts the complete configured pilot")
        switch_pilot(exp, args.config.resolve())
    elif args.command in {"preflight", "run"}:
        inherited = os.environ.pop("NOSC_INHERITED_LOCK", None)
        lock = os.fdopen(int(inherited), "r+") if inherited else acquire(ROOT / ".nosc/runner.lock")
        with lock:
            exp.lock_fd = lock.fileno()
            exp.preflight()
            if args.command == "run":
                return run_jobs(exp, args.only)
    elif args.command == "summarize":
        require(soft.is_file(), "Run Linux2 preflight first")
        n = summarize(exp)
        print(
            f"Wrote {exp.public}/qc/report.md with {n} matched estimates. Private Figure 1 is under {exp.base}."
        )
    else:
        require(
            soft.is_file() and (exp.public / "qc/report.md").is_file(),
            "Generate the Linux2 summary before staging",
        )
        with acquire(exp.base / "report.lock"):
            receipt = exp.base / "current-summary.json"
            require(
                receipt.is_file()
                and read(receipt)["token"] == exp.token
                and execution_token(exp.sig, read(exp.public / "manifests/software.json")) == exp.token
                and read(exp.public / "manifests/software.json")["analysis_signature"] == exp.sig,
                "The public summary and provenance must belong to this configuration. Run its preflight and summarize.",
            )
            candidates = []
            for rel in PUBLIC:
                path = exp.public / rel
                if path.is_file():
                    require(
                        not path.is_symlink() and path.stat().st_size < 5 * 1024**2,
                        "Unexpected public file type/size: " + rel,
                    )
                    candidates.append(str(path.relative_to(ROOT)))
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
                subprocess.run(["git", "add", "--force", "--", *candidates], cwd=ROOT, check=True)
                print("Staged the reviewed compact files. Inspect git diff --cached before committing.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BrokenPipeError:
        sys.exit(0)
    except (OSError, ValueError, KeyError, RuntimeError, subprocess.SubprocessError) as err:
        print(f"Night Owls: {err}", file=sys.stderr)
        sys.exit(1)
