"""A small dependency scheduler. Each successful generation has a verified file receipt."""

from __future__ import annotations

import concurrent.futures
import fcntl
import os
import time
import traceback
from dataclasses import dataclass
from pathlib import Path

from .config import read, require, save, timestamp
from .platform import memory_cpu, slots


@dataclass(frozen=True)
class Job:
    name: str
    kind: str
    sub: str
    deps: tuple = ()
    condition: str = ""
    heavy: bool = False
    after: tuple = ()


def graph(c):
    jobs = []
    cohort = "cohort" in c
    for p in c["participants"]:
        sub = p["subject"]

        def add(key, kind, deps=(), condition="", heavy=False, after=()):
            name = sub + "." + key
            jobs.append(
                Job(
                    name,
                    kind,
                    sub,
                    tuple(sub + "." + k for k in deps),
                    condition,
                    heavy,
                    tuple(sub + "." + k for k in after),
                )
            )

        add("t1", "t1")
        add("anatomy", "anatomy", ["t1"], heavy=True)
        add("data", "data", ["t1"])
        add("smoke", "smoke", ["anatomy", "data"], heavy=True)

        def minimal(condition):
            i = condition["id"]
            static = condition["reference"] == "static-first"
            if static:
                add(
                    "static-" + i,
                    "static",
                    ["data"],
                    i,
                    True,
                    (
                        []
                        if cohort
                        else [
                            "minimal-" + k["id"]
                            for k in c["conditions"]
                            if k["reference"] != "static-first"
                        ]
                    ),
                )
            extra = ["static-" + i] if static else ["smoke"]
            after = (
                ["minimal-" + c["baseline"]] if i != c["baseline"] and (cohort or not static) else []
            )
            if cohort and i in ("B", "C"):
                after = ["minimal-" + key for key in "ADEF"]
            add(
                "minimal-" + i,
                "minimal",
                ["anatomy", "data", *extra],
                i,
                True,
                after,
            )
            add("spatial-" + i, "spatial", ["anatomy", "minimal-" + i], i)

        static = {k["id"]: k for k in c["conditions"] if k["reference"] == "static-first"}
        for condition in c["conditions"]:
            if condition["id"] not in static:
                minimal(condition)
        for i in c["full"]:
            if i in static:
                minimal(static.pop(i))
            # Wait for this participant's primary spatial comparisons, even if some
            # fail. A delay elsewhere in the cohort never blocks a ready participant.
            after = ["spatial-" + key for key in "ADEF"] if cohort else []
            add("full-" + i, "full", ["anatomy", "data", "minimal-" + i], i, True, after)
            add("temporal-" + i, "temporal", ["anatomy", "full-" + i], i, True)
        for condition in static.values():
            minimal(condition)
    if cohort:
        # Round-robin across people at the same stage. Independent static estimation
        # may use otherwise idle capacity while the shared anatomy is being built.
        def priority(j):
            stage = {
                "t1": 0,
                "anatomy": 1,
                "data": 2,
                "smoke": 3,
                "minimal": 4,
                "static": 4,
                "spatial": 4,
                "full": 5,
                "temporal": 5,
            }[j.kind]
            rank = "ADEFGBC".index(j.condition) if j.condition else 0
            step = {"static": 0, "minimal": 1, "spatial": 2, "full": 1, "temporal": 2}.get(j.kind, 0)
            return stage, rank, step

        jobs.sort(key=priority)
    return jobs


def statefile(base, name):
    return base / "jobs" / (name + ".json")


def getstate(base, name):
    f = statefile(base, name)
    return read(f) if f.is_file() else {"status": "pending"}


def stamps(paths):
    result = {}
    for f in set(map(Path, paths)):
        stat = f.stat()
        require(f.is_file(), f"Expected regular output: {f}")
        result[str(f)] = [stat.st_size, stat.st_mtime_ns]
    require(result, "A successful job must verify at least one output")
    return result


def valid(state, token, deps):
    if state.get("status") != "completed" or state.get("token") != token or state.get("deps") != deps:
        return False
    try:
        return stamps(state["files"]) == state["files"]
    except (OSError, ValueError, KeyError):
        return False


def acquire(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    f = path.open("a+")
    try:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        f.close()
        raise RuntimeError(
            f"Workflow lock is held ({path.name}); use status to inspect the active job"
        ) from None
    return f


def active(path):
    try:
        acquire(path).close()
        return False
    except RuntimeError:
        return True


def execute(base, job, token, deps, action):
    stamp = timestamp()
    logdir = base / "logs"
    logdir.mkdir(parents=True, exist_ok=True)
    log = logdir / f"{stamp}_{job.name}.log"
    path = statefile(base, job.name)
    state = {
        "status": "running",
        "started": stamp,
        "generation": stamp,
        "token": token,
        "deps": deps,
        "log": str(log),
        "pid": os.getpid(),
    }
    save(path, state)
    start = time.monotonic()
    try:
        log.touch()
        product, paths = action(job, stamp, log)
        if "cohort" in getattr(action, "c", {}):
            from .resources import attempt_usage

            state["storage"] = attempt_usage(action.c, action.sig, job, stamp)
            state["resources"] = action.c["resources"]["stages"][job.kind]
        state.update(files=stamps(paths), product=product, status="completed")
        if "cohort" in getattr(action, "c", {}):
            from .scratch import mark_success

            mark_success(action, job, state)
    except Exception as exc:
        with log.open("a") as fd:
            traceback.print_exc(file=fd)
        state.update(status="failed", error=f"{type(exc).__name__}: {exc}")
    state.update(ended=timestamp(), seconds=round(time.monotonic() - start, 1))
    usage = [log.with_suffix(".usage")]
    if "cohort" in getattr(action, "c", {}) and job.kind == "static":
        from .config import ROOT

        usage.extend((ROOT / "work" / action.sig / job.name / stamp).glob("*.usage"))
    cpu = []
    rss = []
    for report in usage:
        if not report.is_file():
            continue
        for line in report.read_text().splitlines():
            row = line.split()
            if len(row) in {2, 4} and row[1].isdigit():
                rss.append(int(row[1]))
                if len(row) == 4:
                    try:
                        cpu.append(sum(float(v.replace(",", ".")) for v in row[2:]))
                    except ValueError:
                        pass
    if rss:
        state["max_child_rss_kib"] = max(rss)
    if cpu and state["seconds"]:
        state["mean_child_cores"] = round(sum(cpu) / state["seconds"], 2)
    save(path, state)
    return state


def selected_jobs(jobs, only):
    if not only:
        return jobs
    names = {j.name for j in jobs if j.name == only or j.condition == only}
    require(names, f"No job or condition named {only}")
    changed = True
    while changed:
        old = len(names)
        names.update(dep for j in jobs if j.name in names for dep in j.deps)
        changed = len(names) != old
    return [j for j in jobs if j.name in names]


def schedule(base, jobs, token, action, resources, changed=lambda: None, capacity=None, governor=None):
    settled, waiting, running = {}, {j.name: j for j in jobs}, {}
    names = {j.name for j in jobs}
    current_capacity = capacity or (lambda active_count: slots(resources, memory_cpu(), active_count))
    workers = 32 if governor else resources["jobs"] + 1
    from .scratch import after_verification, downstream

    cleanup = getattr(action, "c", {}).get("cohort", {}).get("clear_verified_scratch")
    gates = {downstream(j) for j in jobs} if cleanup else set()
    clearing = []
    executor = concurrent.futures.ThreadPoolExecutor
    with executor(max_workers=workers) as pool, executor(max_workers=1) as reclaimer:

        def verified(name):
            if name in gates and settled[name]["status"] == "completed":
                clearing.append(reclaimer.submit(after_verification, action, name))

        while waiting or running:
            advance = False
            for f in list(running):
                if f.done():
                    job = running.pop(f)
                    settled[job.name] = f.result()
                    verified(job.name)
                    print(job.name, settled[job.name]["status"], flush=True)
                    if (
                        not governor
                        or job.kind in {"spatial", "temporal", "data"}
                        or settled[job.name]["status"] == "failed"
                    ):
                        changed()
                    advance = True
            heavy = sum(j.heavy for j in running.values())
            light = len(running) - heavy
            if governor:
                governor.begin(list(running.values()), list(waiting.values()))
            else:
                free = current_capacity(heavy) if any(j.heavy for j in waiting.values()) else 0
            for name, j in list(waiting.items()):
                if any(d not in settled for d in (*j.deps, *(a for a in j.after if a in names))):
                    continue
                failed = [d for d in j.deps if settled[d]["status"] != "completed"]
                if failed:
                    state = {
                        "status": "blocked",
                        "blocked_by": failed,
                        "token": token,
                        "ended": timestamp(),
                    }
                    save(statefile(base, name), state)
                    settled[name] = state
                else:
                    deps = {d: settled[d]["generation"] for d in j.deps}
                    prior = getstate(base, name)
                    retry_missing = governor and prior.get("product", {}).get("unavailable_files", 0)
                    if valid(prior, token, deps) and not retry_missing:
                        settled[name] = prior
                        verified(name)
                    elif governor and not governor.admit(j):
                        continue
                    elif not governor and ((j.heavy and free < 1) or (not j.heavy and light >= 1)):
                        continue
                    else:
                        if not governor and j.heavy:
                            free -= 1
                        elif not governor:
                            light += 1
                        print("Starting", name, flush=True)
                        running[pool.submit(execute, base, j, token, deps, action)] = j
                del waiting[name]
                advance = True
            if governor:
                governor.record()
            if running:
                concurrent.futures.wait(
                    running,
                    timeout=min(30, resources["poll_seconds"]),
                    return_when=concurrent.futures.FIRST_COMPLETED,
                )
            elif waiting and not advance:
                require(
                    any(all(d in settled for d in j.deps) for j in waiting.values()),
                    "Dependency cycle in workflow",
                )
                if governor and set(governor.blocked) == {"disk"}:
                    if clearing:
                        concurrent.futures.wait(clearing)
                        clearing.clear()
                        governor.last_storage = 0
                        continue
                    print(
                        "Pending work exceeds free space after reservations. Resume when space is available.",
                        flush=True,
                    )
                    changed()
                    return False
                print("Waiting for resource headroom", flush=True)
                time.sleep(resources["poll_seconds"])
    if governor and clearing:
        governor.last_storage = 0
        governor.begin([])
        governor.record()
    changed()
    return all(s["status"] == "completed" for s in settled.values())


def verified_states(base, jobs, token):
    """Expose only current products whose required upstream generations still verify."""
    result = {}
    for job in jobs:
        state = getstate(base, job.name)
        if state["status"] == "completed":
            deps = {
                d: result[d].get("generation") for d in job.deps if result[d]["status"] == "completed"
            }
            if len(deps) != len(job.deps) or not valid(state, token, deps):
                state = {**state, "status": "stale"}
        result[job.name] = state
    return result
