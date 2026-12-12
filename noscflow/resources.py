"""Admission accounting and private utilization history for the Linux2 cohort."""

from __future__ import annotations

import fcntl
import json
import math
import os
import shutil
import time
from collections import Counter, defaultdict
from pathlib import Path

from .config import ROOT, read, require, runs, save, timestamp
from .platform import memory_cpu

GIB = 2**30
LIMITS = ("jobs", "max_cpus", "max_memory_gib")
# Planning estimates per run, replaced with measured allocated bytes after jobs finish.
# Both components can be live together until downstream verification.
ESTIMATES = {
    "t1": (0.2, 0.1),
    "data": (1.2, 0.1),
    "anatomy": (2, 8),
    "smoke": (3, 6),
    "minimal": (0.7, 2),
    "static": (0.1, 1.2),
    "full": (3, 6),
    "spatial": (0.01, 0.01),
    "temporal": (0.01, 0.01),
}


def limits(base, resources):
    settings = {key: resources[key] for key in LIMITS}
    path = base / "limits.json"
    if path.exists():
        settings.update(read(path))
    validate_limits(settings, resources)
    return settings


def validate_limits(settings, resources):
    require(
        set(settings) == set(LIMITS)
        and all(type(n) is int and n > 0 for n in settings.values())
        and settings["jobs"] <= 32,
        "Set positive limits with at most 32 jobs",
    )
    for key, field in (("max_cpus", "cpus"), ("max_memory_gib", "memory_gib")):
        require(
            settings[key] >= max(s[field] for s in resources["stages"].values()),
            f"{key} must fit at least one job of every stage",
        )


def remaining(settings, r, snap, costs, own_cpu, own_mem, other_cpu=0, other_mem=0):
    """Subtract only the unused part of a reservation from currently free resources."""
    cpus = sum(cost["cpus"] for cost in costs)
    mem = sum(cost["memory_gib"] for cost in costs)
    host_cpu = snap["cpus"] - r["reserve_cpus"] - max(0, snap["busy_cpus"] - own_cpu)
    host_mem = snap["available_gib"] - r["reserve_gib"] + min(mem, own_mem)
    return {
        "jobs": settings["jobs"] - len(costs),
        "cpus": math.floor(min(settings["max_cpus"], host_cpu - other_cpu) - cpus),
        "memory_gib": round(min(settings["max_memory_gib"], host_mem - other_mem) - mem, 2),
    }


def cpu_ticks():
    allowed = os.sched_getaffinity(0)
    idle = total = 0
    for row in Path("/proc/stat").read_text().splitlines():
        label, *fields = row.split()
        if label.startswith("cpu") and label[3:].isdigit() and int(label[3:]) in allowed:
            values = list(map(int, fields[:8]))
            total += sum(values)
            idle += sum(values[3:5])
    return total, idle, len(allowed)


def process_usage(pid):
    """Account for the supervisor and descendants, including workers in container sessions."""
    todo = [pid]
    seen = set()
    ticks = anon_kib = 0
    while todo:
        current = todo.pop()
        if current in seen:
            continue
        seen.add(current)
        proc = Path("/proc") / str(current)
        try:
            fields = (proc / "stat").read_text().rsplit(")", 1)[1].split()
            ticks += sum(map(int, fields[11:15]))
            for children in (proc / "task").glob("*/children"):
                todo.extend(map(int, children.read_text().split()))
            for line in (proc / "smaps_rollup").read_text().splitlines():
                if line.startswith("Pss_Anon:"):
                    anon_kib += int(line.split()[1])
                    break
        except (OSError, IndexError, ValueError):
            # Exited or unreadable processes receive no credit against their reservation.
            continue
    return ticks, anon_kib / 2**20


def allocated(paths, seen=None):
    """Count physical blocks once across hard-linked views on the same device."""
    if seen is None:
        seen = set()
    total = 0
    for root in paths:
        for directory, _, names in os.walk(root):
            for name in names:
                try:
                    st = (Path(directory) / name).lstat()
                except FileNotFoundError:
                    continue
                key = (st.st_dev, st.st_ino)
                if key not in seen:
                    total += st.st_blocks * 512
                    seen.add(key)
    return total / GIB


def attempt_usage(c, sig, job, stamp, root=ROOT):
    key = Path(sig) / job.name
    seen = set()

    def measure(folder):
        return allocated((folder / key / (stamp + suffix) for suffix in ("", "-recompute")), seen)

    outputs = measure(root / "derivatives")
    scratch = measure(Path(c["paths"]["scratch"]))
    return {"derivative_gib": round(outputs, 4), "scratch_gib": round(scratch, 4)}


def pilot_usage(root):
    """Read the original detached pilot without acquiring its exclusive runner lock."""
    from .cohort import PILOT_SIGNATURE

    lock = root / ".nosc/runner.lock"
    folder = root / ".nosc" / PILOT_SIGNATURE
    if not lock.is_file() or not (folder / "launch.json").is_file():
        return 0, 0, None, 0
    with lock.open("rb") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_SH | fcntl.LOCK_NB)
            return 0, 0, None, 0
        except BlockingIOError:
            pass
    pid = read(folder / "launch.json")["pid"]
    active = [f.stem for f in (folder / "jobs").glob("*.json") if read(f).get("status") == "running"]
    count = min(
        4,
        max(
            1,
            sum(
                any(k in job for k in ("anatomy", "smoke", "minimal", "full", "temporal", "static"))
                for job in active
            ),
        ),
    )
    ticks, used = process_usage(pid)
    return count * 24, max(0, count * 32 - used), pid, ticks


class Governor:
    def __init__(self, exp):
        self.exp = exp
        self.r = exp.c["resources"]
        self.pilot = Path(exp.c["cohort"]["pilot_root"])
        self.counts = {p["subject"]: len(runs(p)) for p in exp.c["participants"]}
        self.raw = defaultdict(float)
        for key, item in exp.records.items():
            if key.startswith("sub-"):
                self.raw[(key[4:].split("/")[0], "t1" if "/anat/" in key else "data")] += (
                    item["bytes"] / GIB
                )
        self.scratch = Path(exp.c["paths"]["scratch"])
        self.shared = ROOT.stat().st_dev == self.scratch.stat().st_dev
        self.last = None
        self.rates = defaultdict(list)
        self.measured = set()
        self.observations = defaultdict(list)
        self.protected = [0, 0]
        self.last_reason = ""
        self.last_storage = 0
        self.usage = {}
        self.refresh_rates()

    def refresh_rates(self):
        from .cohort import PILOT_SIGNATURE

        n_before = len(self.measured)
        for root, sig in [(self.pilot, PILOT_SIGNATURE), (ROOT, self.exp.sig)]:
            for file in (root / ".nosc" / sig / "jobs").glob("*.json"):
                if not any(
                    kind in file.stem for kind in ("anatomy", "minimal", "smoke", "full", "static")
                ):
                    continue
                entry = read(file)
                key = (file, entry.get("generation"))
                if key in self.measured or entry["status"] != "completed":
                    continue
                self.measured.add(key)
                stage = file.stem.split(".", 1)[-1].split("-")[0]
                if stage not in {"anatomy", "minimal", "smoke", "full", "static"}:
                    continue
                if sig == self.exp.sig and "mean_child_cores" in entry:
                    self.observations[stage].append(
                        (entry["mean_child_cores"], entry.get("max_child_rss_kib", 0) / 2**20)
                    )
                n = len(entry["product"].get("runs", {})) or 1
                if stage == "static":
                    n = 8 if sig == PILOT_SIGNATURE else self.counts[file.stem.split(".")[0]]
                usage = entry.get("storage")
                if usage is None:
                    from .engine import Job

                    usage = attempt_usage(
                        self.exp.c, sig, Job(file.stem, stage, ""), entry["generation"], root
                    )
                if usage["derivative_gib"] or usage["scratch_gib"]:
                    self.rates[stage].append((usage["derivative_gib"] / n, usage["scratch_gib"] / n))
        return len(self.measured) > n_before

    def estimate(self, job):
        size = 1 if job.kind in {"t1", "anatomy", "smoke"} else self.counts[job.sub]
        output, temp = ESTIMATES[job.kind]
        if (job.sub, job.kind) in self.raw:
            return self.raw[job.sub, job.kind] * 1.05, temp
        samples = self.rates.get(job.kind)
        if samples:
            # Include safety factors for compression, run lengths and transient work.
            output = max(output * 0.25, 1.35 * max(o for o, _ in samples))
            temp = max(temp * 0.5, 1.6 * max(t for _, t in samples))
        return size * output, size * temp

    def plan(self, announce=True):
        estimates = {job.name: self.estimate(job) for job in self.exp.jobs}
        retained = sum(v[0] for v in estimates.values())
        scratch = sum(v[1] for v in estimates.values())
        budget = limits(self.exp.base, self.r)
        peak = sum(sorted((v[1] for v in estimates.values()), reverse=True)[: budget["jobs"]])
        report = dict(
            project_gib=round(retained, 1),
            scratch_without_cleanup_gib=round(scratch, 1),
            concurrent_scratch_gib=round(peak, 1),
            clear_verified_scratch=self.exp.c["cohort"]["clear_verified_scratch"],
            active_scenario_with_reserve_gib=round(retained + peak + self.r["free_disk_gib"], 1),
            calibrated_stages=sorted(self.rates),
            reserve_gib=self.r["free_disk_gib"],
            job_estimates=estimates,
        )
        save(self.exp.base / "storage-plan.json", report)
        if not announce:
            return
        print(
            f"Projected project files {retained:.0f} GiB, scratch if all retained {scratch:.0f} GiB "
            f"(up to {peak:.0f} GiB active plus scratch awaiting verification), "
            f"reserve {self.r['free_disk_gib']} GiB. Measured stages {sorted(self.rates)}.",
            flush=True,
        )
        if (
            self.shared
            and retained + scratch + self.r["free_disk_gib"] > shutil.disk_usage(ROOT).free / GIB
        ):
            print(
                "Retaining every scratch attempt would exceed current free space. Prioritizing spatial QC and checking disk at each admission.",
                flush=True,
            )

    def begin(self, running, waiting=()):
        if self.refresh_rates():
            self.plan(announce=False)
        self.settings = limits(self.exp.base, self.r)
        snap = memory_cpu()
        now = time.monotonic()
        total, idle, logical = cpu_ticks()
        ticks, mem = process_usage(os.getpid())
        pilot_cpu, pilot_mem, pid, pilot_ticks = pilot_usage(self.pilot)
        self.pilot_active = pid is not None
        own_cpu = 0
        pilot_busy = 0
        busy = min(logical, snap["load"])
        if self.last:
            then, t0, i0, p0, previous_pid, previous_ticks = self.last
            if total > t0 and now > then:
                busy = logical * (1 - (idle - i0) / (total - t0))
                own_cpu = min(busy, max(0, (ticks - p0) / os.sysconf("SC_CLK_TCK") / (now - then)))
                if pid and pid == previous_pid:
                    pilot_busy = min(
                        busy - own_cpu,
                        max(
                            0, (pilot_ticks - previous_ticks) / os.sysconf("SC_CLK_TCK") / (now - then)
                        ),
                    )
        self.last = now, total, idle, ticks, pid, pilot_ticks
        snap["busy_cpus"] = round(busy, 2)
        snap["cpu_percent"] = round(100 * busy / logical, 1)
        # CPU samples already contain running pilot processes. Reserve the pilot's
        # remaining potential conservatively inside the combined CPU budget.
        self.free = remaining(
            self.settings,
            self.r,
            snap,
            [self.r["stages"][j.kind] for j in running],
            own_cpu,
            mem,
            max(0, pilot_cpu - pilot_busy),
            pilot_mem,
        )
        project_free = shutil.disk_usage(ROOT).free / GIB
        scratch_free = shutil.disk_usage(self.scratch).free / GIB
        self.disk = [project_free - self.r["free_disk_gib"], scratch_free - self.r["free_disk_gib"]]
        # Do not spend the forecast for unstarted spatial work on early full series.
        self.protected = [0, 0]
        for job in waiting:
            if job.kind not in {"full", "temporal"}:
                output, temp = self.estimate(job)
                self.protected[0] += output + temp if self.shared else output
                self.protected[1] += temp
        self.blocked = Counter()
        self.admitted = []
        self.names = [j.name for j in running]
        for job in running:
            self.reserve_disk(job)
        if now - self.last_storage > 180 or not self.usage:
            seen = set()
            self.usage = {}
            for key, folder in [
                ("source", self.exp.src),
                ("derivatives", ROOT / "derivatives" / self.exp.sig),
                ("scratch", self.scratch / self.exp.sig),
                ("work", ROOT / "work" / self.exp.sig),
                ("staging", ROOT / "bids" / self.exp.sig),
                ("provenance", self.exp.base),
            ]:
                self.usage[key] = round(allocated([folder], seen), 2)
            self.last_storage = now
        self.snap = dict(
            snap,
            at=timestamp(),
            cohort_cores=round(own_cpu, 2),
            cohort_anon_gib=round(mem, 2),
            pilot_active=self.pilot_active,
            pilot_cores=round(pilot_busy, 2),
            project_free_gib=round(project_free, 1),
            scratch_free_gib=round(scratch_free, 1),
            storage_gib=self.usage,
            limits=self.settings,
            stage_observations={
                key: dict(
                    jobs=len(values),
                    mean_child_cores=round(sum(x for x, _ in values) / len(values), 1),
                    max_child_rss_gib=round(max(y for _, y in values), 2),
                )
                for key, values in self.observations.items()
            },
        )

    def reserve_disk(self, job):
        out, temp = self.estimate(job)
        self.disk[0] -= out + temp if self.shared else out
        self.disk[1] -= temp

    def admit(self, job):
        cost = self.r["stages"][job.kind]
        needs = {"jobs": 1, "cpus": cost["cpus"], "memory_gib": cost["memory_gib"]}
        for key, amount in needs.items():
            if amount > self.free[key]:
                self.blocked[key] += 1
                return False
        output, temp = self.estimate(job)
        project = output + temp if self.shared else output
        protected = self.protected if job.kind == "full" else [0, 0]
        if project + protected[0] > self.disk[0] or temp + protected[1] > self.disk[1]:
            self.blocked["disk"] += 1
            return False
        for key, amount in needs.items():
            self.free[key] -= amount
        self.reserve_disk(job)
        if job.kind not in {"full", "temporal"}:
            self.protected[0] -= project
            self.protected[1] -= temp
        self.admitted.append(job.name)
        return True

    def record(self):
        active = self.names + self.admitted
        sample = dict(
            self.snap,
            active=active,
            active_count=len(active),
            waiting=dict(self.blocked),
            remaining=self.free,
            calibrated_stages=sorted(self.rates),
        )
        save(self.exp.base / "utilization.json", sample)
        with (self.exp.base / "utilization.jsonl").open("a") as stream:
            print(json.dumps(sample, sort_keys=True), file=stream)
        reason = str(dict(self.blocked))
        if self.admitted or reason != self.last_reason:
            print(
                f"CPU {sample['cpu_percent']}% across host, cohort {sample['cohort_cores']} cores, "
                f"{sample['available_gib']} GiB available, {len(active)} active, waiting {reason}",
                flush=True,
            )
            self.last_reason = reason
