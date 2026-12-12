"""Run native first-level fits and compare corrected registrations on fixed images."""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

from analysis.fit_resources import FEAT_RAM_GIB, record_software, result_id
from analysis.sbref.runner import config
from analysis.sharedreward.inputs import digest
from analysis.sharedreward.jobs import fsl, identity
from analysis.sharedreward.runner import locked
from noscflow.config import ROOT, atomic, checksum, read, require, save, timestamp
from noscflow.dataset import tsv
from noscflow.engine import acquire
from noscflow.platform import memory_cpu
from . import inputs, jobs, report

HOME = ROOT / ".nosc/l1stats"
LOCK = HOME / "runner.lock"
RAM_GIB = {"mean": 2, "project": 2, "fit": FEAT_RAM_GIB, "combine": 12}


def software(series):
    result = identity(fsl())
    paths = [*sorted(Path(__file__).parent.glob("*.py")), ROOT / "l1stats", jobs.l1.MID_TEMPLATE]
    result["files"].update({str(p.relative_to(ROOT)): checksum(p) for p in paths})
    result.update(series=series, registrations=inputs.SBREF, source=inputs.ORIGINAL)
    if series == "optcom":
        require(
            shutil.which("apptainer"), "Apptainer required for the pinned t2smap implementation"
        )
    return result


def check_image(root, ctx):
    image = Path(config()["paths"]["container"])
    s = image.stat()
    record = root / ".nosc" / inputs.ORIGINAL / "container.json"
    key = [str(image), s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns]
    cached = read(record) if record.is_file() else {}
    actual = cached["sha256"] if key == cached.get("identity") else checksum(image)
    require(actual == ctx.software["image_sha256"], "Combination container differs from full-A")


def admission(queue, rows, active, info, free, limit, first):
    """Keep a lightweight lane available, including while the first FEAT fit runs."""
    active = list(active)

    result = []
    ram = info["available_gib"] - 24
    cpu = min(info["cpus"] - 16 - info["load"], info["cpus"] - 16 - len(active))
    disk = free - 800
    fits = sum(rows[j.name]["work"] in {"combine", "fit"} for j in active)
    light = len(active) - fits
    primary_pending = any(j.kind == "primary" for j in [*active, *queue])
    for j in queue:
        if j.kind == "sensitivity" and primary_pending:
            continue
        work = rows[j.name]["work"]
        is_fit = work in {"combine", "fit"}
        ram_gib = RAM_GIB[work]
        disk_gib = 12 if is_fit else 2
        if cpu < 1 or ram < ram_gib or disk < disk_gib:
            continue
        if is_fit:
            if fits >= (1 if first else limit):
                continue
            fits += 1
        else:
            if light >= 2:
                continue
            light += 1
        cpu -= 1
        ram -= ram_gib
        disk -= disk_gib
        result.append(j)
    return result


def totals(rows):
    counts = {}
    for kind in ("mean", "primary", "sensitivity"):
        group = [r for r in rows.values() if r["kind"] == kind]
        if group:
            counts[kind] = dict(
                native=sum(r["native"] for r in group),
                planned=len(group),
                projections=sum(len(r["records"]) for r in group),
                expected=len(report.CONDITIONS) * len(group),
                unavailable=sum(bool(r["missing"]) for r in group),
                errors=sum(bool(r["errors"]) for r in group),
            )
    return counts


def publish(base, rows, active, message):
    counts = totals(rows)
    save(
        base / "status.json",
        dict(at=timestamp(), counts=counts, active=[j.name for j in active], activity=message),
    )
    print(timestamp(), message, counts, flush=True)
    inventory = []
    for row in rows.values():
        qc = row["diagnostic"] or {}
        inventory.append(
            dict(
                job=row["job"],
                native=int(row["native"]),
                registered="".join(r["condition"] for r in row["records"]),
                missing=" | ".join(row["missing"]),
                error=" | ".join(row["errors"]),
                warnings=" | ".join(qc.get("warnings", [])),
                rank=qc.get("rank", ""),
                **{
                    k: qc.get("unwhitened_variance_ratio_vs_task_only", {}).get(k, "")
                    for k in ("cope14", "cope11", "cope7", "cope8")
                },
            )
        )
    atomic(base / "jobs.tsv", tsv(inventory, list(inventory[0])))


def summarize(output, rows, args):
    def collect(kinds):
        return [m for r in rows.values() if r["kind"] in kinds for m in r["records"]]

    primary = collect({"mean", "primary"})
    report.summarize(primary, output, series=args.series, mid=args.mid)
    if args.sensitivity:
        other = collect({"mean", "sensitivity"})
        report.summarize(
            other,
            output / "acompcor",
            series=args.series,
            model="motion-dct-acompcor",
            mid=args.mid,
        )
        report.nuisance_comparison(primary, other, output, mid=args.mid)
    print("Updated", output / "report.md", flush=True)


def supervise(base, output, roots, sw, tasks, args, fd):
    try:
        os.nice(10)
    except PermissionError:
        pass
    record_software(base, sw)
    failed = {}
    first = True
    last_report = None
    pause = set()
    with ThreadPoolExecutor(max_workers=args.jobs + 2) as pool:
        while True:
            watching = locked(roots[1] / ".nosc/runner.lock")
            ctx = inputs.snapshot(*roots)
            if args.series == "optcom":
                check_image(roots[0], ctx)
            rows = {j.name: jobs.evaluate(base, ctx, j, args.series) for j in tasks}
            for name, errors in failed.items():
                rows[name]["errors"] = errors

            def signature():
                return digest([r["records"] for r in rows.values()])

            queue = [
                j
                for j in tasks
                if rows[j.name]["ready"] and j.name not in failed and j.kind not in pause
            ]
            if not queue:
                complete = all(r["native"] and len(r["records"]) == 6 for r in rows.values())
                if signature() != last_report:
                    summarize(output, rows, args)
                    last_report = signature()
                if (
                    complete
                    or not watching
                    or pause
                    or not any(r["missing"] for r in rows.values())
                ):
                    publish(
                        base,
                        rows,
                        [],
                        (
                            "Complete"
                            if complete
                            else "Incomplete. See jobs.tsv for unavailable inputs or failures."
                        ),
                    )
                    return int(not complete)
                publish(base, rows, [], "Waiting for verified SBRef registrations")
                time.sleep(90)
                continue
            active = {}
            streak = Counter()
            refreshed = time.monotonic()
            last_status = last_write = 0
            finished = 0
            while active or queue:
                now = time.monotonic()
                if now - refreshed > 600 and watching:
                    queue.clear()  # Refresh SBRef receipts after current workers return.
                free = shutil.disk_usage(base).free / 2**30
                info = memory_cpu()
                selected = admission(queue, rows, active.values(), info, free, args.jobs, first)
                for j in selected:
                    queue.remove(j)
                    print("Starting", j.name, flush=True)
                    future = pool.submit(
                        jobs.evaluate,
                        base,
                        ctx,
                        j,
                        args.series,
                        sw["fsl"]["feat"],
                        fd,
                        True,
                        admitted=rows[j.name]["work"],
                    )
                    active[future] = j
                if (
                    finished >= 16 or not active or now - last_write > 240
                ) and signature() != last_report:
                    summarize(output, rows, args)
                    last_report = signature()
                    last_write = time.monotonic()
                    finished = 0
                if now - last_status > 45 or not active:
                    msg = "Processing" if active else "Waiting for resources"
                    publish(
                        base,
                        rows,
                        active.values(),
                        f"{msg}. {info['available_gib']:.1f} GiB RAM, load {info['load']:.1f}, {free:.0f} GiB disk free",
                    )
                    last_status = now
                if not active:
                    if queue:
                        if free < 802 or (
                            free < 812
                            and all(j.kind != "mean" and not rows[j.name]["native"] for j in queue)
                        ):
                            return 1
                        time.sleep(30)
                    continue
                done, _ = wait(active, timeout=20, return_when=FIRST_COMPLETED)
                for future in done:
                    j = active.pop(future)
                    row = rows[j.name] = future.result()
                    finished += 1
                    if j.kind == "primary" and row["native"]:
                        first = False
                    print(j.name, len(row["records"]), "projections", row["errors"], flush=True)
                    if row["errors"]:
                        failed[j.name] = row["errors"]
                        streak[j.kind] += 1
                        if streak[j.kind] >= 3:
                            pause.add(j.kind)
                            if j.kind == "primary":
                                pause.add("sensitivity")
                            queue = [k for k in queue if k.kind not in pause]
                            print("Paused after consecutive errors", sorted(pause), flush=True)
                    else:
                        streak[j.kind] = 0
            # Always revalidate and reload every required source before finalizing.


def launch(base, output, sw, args):
    with acquire(LOCK) as lock:
        log = base / "logs" / (timestamp() + ".log")
        log.parent.mkdir(parents=True, exist_ok=True)
        argv = [
            sys.executable,
            "-m",
            "analysis.transfer.runner",
            "run",
            "--jobs",
            str(args.jobs),
            "--series",
            args.series,
        ]
        if args.mid:
            argv.append("--mid")
        if args.sensitivity:
            argv.append("--sensitivity")
        with log.open("x") as out:
            child = subprocess.Popen(
                argv,
                cwd=ROOT,
                stdin=subprocess.DEVNULL,
                stdout=out,
                stderr=subprocess.STDOUT,
                start_new_session=True,
                pass_fds=(lock.fileno(),),
                env={**os.environ, "L1_LOCK": str(lock.fileno()), "L1_ID": digest(sw)},
            )
        save(
            HOME / "launch.json",
            dict(pid=child.pid, base=str(base), log=str(log), results=str(output)),
        )
        print(f"Detached L1stats PID {child.pid}. Log {log}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "command", choices=["plan", "check", "launch", "run", "status", "log", "results"]
    )
    p.add_argument("--series", choices=["optcom", "echo2"], default="optcom")
    p.add_argument("--mid", action="store_true", help="Also fit the monetary incentive delay task")
    p.add_argument(
        "--sensitivity", action="store_true", help="Also add six aCompCor terms in separate fits"
    )
    p.add_argument("--jobs", type=int, choices=range(1, 5), default=2)
    args = p.parse_args()
    if args.command in {"status", "log", "results"}:
        require((HOME / "launch.json").is_file(), "No L1stats launch yet")
        last = read(HOME / "launch.json")
        if args.command != "status":
            print(last[args.command])
            return 0
        print("L1stats", "active" if locked(LOCK) else "idle")
        state = Path(last["base"]) / "status.json"
        if state.is_file():
            s = read(state)
            print(s["at"], s["activity"])
            for name, v in s["counts"].items():
                print(
                    f"{name}  {v['native']}/{v['planned']} native  {v['projections']}/{v['expected']} projections  {v['errors']} errors  {v['unavailable']} awaiting inputs"
                )
            print("Active", *s["active"])
        print("Log", last["log"])
        print("Results", last["results"])
        return 0
    tasks = jobs.plan(args.mid, args.sensitivity)
    print("Native measurements", dict(Counter((t.kind, t.task) for t in tasks)))
    print(
        "Task series",
        args.series,
        "Registrations",
        report.CONDITIONS,
        "Cross-visit pairs",
        len(report.planned_pairs()),
    )
    if args.command == "plan":
        return 0
    roots = tuple(Path(os.environ[k]).resolve() for k in ("NOSC_COHORT_ROOT", "NOSC_SBREF_ROOT"))
    require(ROOT.resolve() not in roots, "Use a separate checkout for L1stats")
    sw = software(args.series)
    base = HOME / result_id(sw)[:16]
    output = base / ("qc-both" if args.mid else "qc-sharedreward")
    if args.sensitivity:
        output = output.with_name(output.name + "-sensitivity")
    if args.command == "run":
        fd = os.environ.pop("L1_LOCK", None)
        if fd:
            require(os.environ.pop("L1_ID") == digest(sw), "Analysis changed during launch")
        with os.fdopen(int(fd), "r+") if fd else acquire(LOCK) as lock:
            return supervise(base, output, roots, sw, tasks, args, lock.fileno())
    ctx = inputs.snapshot(*roots)
    if args.series == "optcom":
        check_image(roots[0], ctx)
    available = Counter()
    missing = []
    for task in tasks:
        try:
            inputs.resolve(ctx, task.prefix)
            if task.kind != "mean" and args.series == "optcom":
                inputs.echoes(ctx, task.prefix)
            available[task.kind] += 1
        except (KeyError, ValueError, OSError) as exc:
            missing.append(str(exc))
    print("FSL", sw["fsl"]["version"], "Verified native inputs", dict(available))
    print(
        "Verified registrations",
        dict(
            Counter(
                k[-1]
                for k, v in ctx.spatial.items()
                if ".minimal-" in k and v["status"] == "completed"
            )
        ),
    )
    if missing:
        print(len(missing), "missing inputs. First", missing[0])
    print("Results", output)
    require(available["mean"], "No verified native echo 2 runs. Inspect the full-A receipts.")
    if args.command == "check":
        return int(bool(missing))
    if args.command == "launch":
        require(sys.platform.startswith("linux"), "Launch on Linux2")
        launch(base, output, sw, args)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, KeyError, RuntimeError, OSError, subprocess.SubprocessError) as exc:
        sys.exit(f"L1stats: {exc}")
