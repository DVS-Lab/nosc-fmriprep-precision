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
                    ["minimal-" + k["id"] for k in c["conditions"] if k["reference"] != "static-first"],
                )
            extra = ["static-" + i] if static else ["smoke"]
            add(
                "minimal-" + i,
                "minimal",
                ["anatomy", "data", *extra],
                i,
                True,
                ["minimal-" + c["baseline"]] if i != c["baseline"] and not static else [],
            )
            add("spatial-" + i, "spatial", ["anatomy", "minimal-" + i], i)

        static = {k["id"]: k for k in c["conditions"] if k["reference"] == "static-first"}
        for condition in c["conditions"]:
            if condition["id"] not in static:
                minimal(condition)
        for i in c["full"]:
            if i in static:
                minimal(static.pop(i))
            add("full-" + i, "full", ["anatomy", "data", "minimal-" + i], i, True)
            add("temporal-" + i, "temporal", ["anatomy", "full-" + i], i, True)
        for condition in static.values():
            minimal(condition)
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
        state.update(files=stamps(paths), product=product, status="completed")
    except Exception as exc:
        with log.open("a") as fd:
            traceback.print_exc(file=fd)
        state.update(status="failed", error=f"{type(exc).__name__}: {exc}")
    state.update(ended=timestamp(), seconds=round(time.monotonic() - start, 1))
    usage = log.with_suffix(".usage")
    if usage.is_file():
        rss = [
            int(l.split()[1])
            for l in usage.read_text().splitlines()
            if len(l.split()) == 2 and l.split()[1].isdigit()
        ]
        if rss:
            state["max_child_rss_kib"] = max(rss)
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


def schedule(base, jobs, token, action, resources, changed=lambda: None, capacity=None):
    settled, waiting, running = {}, {j.name: j for j in jobs}, {}
    names = {j.name for j in jobs}
    current_capacity = capacity or (lambda active_count: slots(resources, memory_cpu(), active_count))
    with concurrent.futures.ThreadPoolExecutor(max_workers=resources["jobs"] + 1) as pool:
        while waiting or running:
            advance = False
            for f in list(running):
                if f.done():
                    job = running.pop(f)
                    settled[job.name] = f.result()
                    print(job.name, settled[job.name]["status"], flush=True)
                    changed()
                    advance = True
            heavy = sum(j.heavy for j in running.values())
            light = len(running) - heavy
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
                    if valid(prior, token, deps):
                        settled[name] = prior
                    elif (j.heavy and free < 1) or (not j.heavy and light >= 1):
                        continue
                    else:
                        if j.heavy:
                            free -= 1
                        else:
                            light += 1
                        print("Starting", name, flush=True)
                        running[pool.submit(execute, base, j, token, deps, action)] = j
                del waiting[name]
                advance = True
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
                print("Waiting for CPU and memory headroom", flush=True)
                time.sleep(resources["poll_seconds"])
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
