"""Read existing Linux2 receipts and revalidate their dependencies without launching jobs."""

from __future__ import annotations

from collections import Counter
from functools import lru_cache
import os
from pathlib import Path
import re
import shutil
import subprocess
import time

from analysis.fit_resources import result_id
from analysis.sbref import runner as sb
from analysis.sharedreward import inputs as shared
from analysis.sharedreward.runner import collect, locked
from analysis.transfer import inputs, jobs, report
from noscflow.config import ROOT, execution_token, read, require, timestamp
from noscflow.engine import graph, verified_states
from noscflow.platform import memory_cpu

PROJECTS = Path(os.environ.get("NOSC_PROJECTS", ROOT.parent)).resolve()
COHORT = Path(
    os.environ.get("NOSC_COHORT_ROOT", PROJECTS / "nosc-fmriprep-precision-cohort")
).resolve()
SPATIAL = Path(os.environ.get("NOSC_SBREF_ROOT", PROJECTS / "nosc-sbref")).resolve()
L1 = Path(os.environ.get("NOSC_L1_ROOT", PROJECTS / "nosc-l1stats")).resolve()
CATCH = (OSError, ValueError, KeyError, TypeError, IndexError, RuntimeError)
LABEL = {sb.SOURCE: "original", sb.RECOVERY: "G recovery", inputs.SBREF: "corrected SBRef"}


def optional(path):
    return read(path) if path.is_file() else {}


def revision(root):
    # No git status or index refresh in the source checkouts.
    command = ["git", "-C", str(root), "rev-parse", "--verify", "HEAD"]
    result = subprocess.run(command, capture_output=True, text=True)
    return result.stdout.strip() if result.returncode == 0 else "unknown"


def counts(states):
    return dict(sorted(Counter(states.values()).items()))


def live(record):
    pid = record.get("pid")
    if not isinstance(pid, int) or pid < 1:
        return False
    try:
        cmd = (Path("/proc") / str(pid) / "cmdline").read_bytes()
        return any(s in cmd for s in (b"noscflow.cli", b"recover_g.py", b"analysis."))
    except OSError:
        return False


def verified_label(state, active):
    status = state.get("status", "pending")
    if status == "completed":
        return "verified"
    if status == "running" and not active:
        return "interrupted"
    if status == "pending" and not active:
        return "missing"
    return status


def preprocess(base):
    launch = optional(base / "launch.json")
    active = live(launch)
    waiting = bool(launch.get("waiting_for"))
    result = dict(supervisor="queued" if waiting and active else "active" if active else "idle")
    if base.name == sb.RECOVERY:
        result["handoff"] = (base / "reuse.json").is_file()
    config = optional(base / "config.json")
    software = optional(base / "software.json")
    if not config or not software:
        result["preflight"] = "incomplete"
        if base.name != sb.RECOVERY:
            return result
        config = sb.config()
    if software:
        require(software["analysis_signature"] == base.name, "Wrong software signature")
    plan = graph(config)
    states = verified_states(base, plan, execution_token(base.name, software))
    items = {}
    omissions = {}
    for job in plan:
        if base.name == sb.RECOVERY and job.condition != "G":
            continue
        state = states[job.name]
        items[job.name] = verified_label(state, active)
        product = state.get("product", {})
        for name in ("omitted", "unavailable_files", "echo2_unavailable"):
            if product.get(name):
                value = product[name]
                omissions.setdefault(job.name, {})[name] = (
                    value if isinstance(value, int) else len(value)
                )
    if base.name == sb.SOURCE:
        result["A-F and prerequisites"] = counts(
            {k: v for k, v in items.items() if not k.endswith("-G")}
        )
        result["original G"] = counts({k: v for k, v in items.items() if k.endswith("-G")})
    else:
        result["stages"] = counts(items)
    result["outstanding"] = {k: v for k, v in items.items() if v != "verified"}
    result["omissions"] = omissions
    return result


def check_analysis(base):
    software = read(base / "software.json")
    require(result_id(software)[:16] == base.name, "Software and result identity disagree")
    return software


def l1_base(root=L1):
    home = root / ".nosc/l1stats"
    launch = optional(home / "launch.json")
    base = Path(launch.get("base", home / "3b880b418c4d3750")).resolve()
    require(base.parent == home.resolve(), "L1 launch points outside the selected checkout")
    sw = check_analysis(base)
    require(
        sw["series"] == "optcom"
        and sw["source"] == sb.SOURCE
        and sw["registrations"] == inputs.SBREF,
        "Expected the corrected optcom study",
    )
    return base


@lru_cache(maxsize=1)
def context():
    return inputs.snapshot(COHORT, SPATIAL)


def inspect_fit(base, task):
    # The native and projection calls return only receipts with the current
    # source token and matching file stamps when execute is false.
    return jobs.evaluate(base, context(), task, "optcom", execute=False)


def fit_label(base, name, verified, active, blocked=False):
    if verified:
        return "verified"
    state = optional(base / "jobs" / (name + ".json"))
    if state.get("status") == "completed":
        return "stale"
    if not state and blocked:
        return "blocked"
    return verified_label(state, active)


def fit_inventory(base):
    software = check_analysis(base)
    home = base.parent
    launch = optional(home / "launch.json")
    current = launch.get("base") == str(base)
    active = current and locked(home / "runner.lock")
    result = dict(supervisor="active" if active else "idle")
    items = {}
    if home.name == "l1stats":
        require(
            software["source"] == sb.SOURCE and software["registrations"] == inputs.SBREF,
            "Unrecognized L1 study",
        )
        result["series"] = software["series"]
        for task in jobs.plan(True, True):
            row = jobs.evaluate(base, context(), task, software["series"], execute=False)
            good = {rec["condition"] for rec in row["records"]}
            items[task.name] = fit_label(
                base, task.name, row["native"], active, bool(row["missing"])
            )
            for cond in report.CONDITIONS:
                key = task.name + "." + cond
                blocked = not row["native"] or any(s.startswith(cond + ":") for s in row["missing"])
                items[key] = fit_label(base, key, cond in good, active, blocked)
            if row["errors"]:
                result.setdefault("errors", {})[task.name] = row["errors"]
        for name in ("mean", "primary", "sensitivity"):
            result[name] = counts({k: v for k, v in items.items() if k.endswith("." + name)})
            result[name + " projections"] = counts(
                {k: v for k, v in items.items() if "." + name + "." in k}
            )
    else:
        inventory, _, _ = collect(
            base, shared.plan(), shared.snapshot(COHORT), result_id(software), set()
        )
        for item in inventory:
            name, state = item["job"], item["status"]
            items[name] = fit_label(base, name, state == "completed", active, state == "waiting")
        result["legacy fits"] = counts(items)
    result["outstanding"] = {k: v for k, v in items.items() if v != "verified"}
    return result


def host():
    def counters():
        times = list(map(int, Path("/proc/stat").read_text().splitlines()[0].split()[1:9]))
        return sum(times), times[3] + times[4]

    info = memory_cpu()
    if Path("/proc/stat").exists():
        total, idle = counters()
        time.sleep(0.5)
        end, rest = counters()
        info["host_cpu_percent"] = round(100 * (1 - (rest - idle) / max(1, end - total)), 1)
    for name, path in (("projects", PROJECTS), ("scratch", Path(sb.config()["paths"]["scratch"]))):
        if path.exists():
            usage = shutil.disk_usage(path)
            info[name] = {f"{k}_gib": round(v / 2**30, 1) for k, v in usage._asdict().items()}
    return info


def checkout(root):
    if not root.is_dir():
        return {"missing": True}
    jobs_by_id = {}
    state = root / ".nosc"
    bases = set(state.glob("*")) if state.is_dir() else set()
    if root == COHORT:
        bases.update([state / sb.SOURCE, state / sb.RECOVERY])
    if root == SPATIAL:
        bases.add(state / inputs.SBREF)
    if root == L1:
        bases.add(state / "l1stats")
    if root == PROJECTS / "nosc-sharedreward":
        bases.add(state / "sharedreward")
    for base in sorted(bases):
        if base.name in ("l1stats", "sharedreward"):
            children = sorted(p for p in base.glob("*") if re.fullmatch("[0-9a-f]{16}", p.name))
            if not children:
                jobs_by_id[base.name] = {"missing": "no fit receipts"}
            for child in children:
                key = base.name + " " + child.name
                try:
                    jobs_by_id[key] = fit_inventory(child)
                except CATCH as error:
                    jobs_by_id[key] = {"unverified": str(error)}
        elif re.fullmatch("[0-9a-f]{16}", base.name):
            key = LABEL.get(base.name, "preprocessing") + " " + base.name
            try:
                jobs_by_id[key] = preprocess(base) if base.is_dir() else {"missing": True}
            except CATCH as error:
                jobs_by_id[key] = {"unverified": str(error)}
    return dict(revision=revision(root), analyses=jobs_by_id)


STUDY_NAME = re.compile(
    r"nosc-(?:fmriprep-precision|l1stats|sharedreward|sbref|validation)(?:[-_.].*)?"
)


def inventory():
    """Discover sibling checkouts, including extra clones and superseded attempts."""
    result = dict(at=timestamp(), host=host(), checkouts={})
    expected = {
        COHORT,
        SPATIAL,
        L1,
        PROJECTS / "nosc-sharedreward",
        PROJECTS / "nosc-fmriprep-precision",
    }
    extra = os.environ.get("NOSC_VALIDATION_CHECKOUTS", "").split(os.pathsep)
    expected.update(Path(x).expanduser().absolute() for x in extra if x)
    # Filter directory entry names before *any* metadata lookup under a sibling.
    roots = set(expected)
    try:
        roots.update(PROJECTS / name for name in os.listdir(PROJECTS) if STUDY_NAME.fullmatch(name))
    except OSError as error:
        result["discovery_warning"] = str(error)
    for root in sorted(roots):
        key = root.name if root.name not in result["checkouts"] else str(root)
        try:
            if root.is_symlink():
                result["checkouts"][key] = {"unverified": "Skipped symlink"}
                continue
            if root not in expected and not (root / "noscflow/config.py").is_file():
                continue
            result["checkouts"][key] = checkout(root)
        except OSError as error:
            result["checkouts"][key] = {"unverified": str(error)}
    return result


def display(snapshot):
    print(snapshot["at"], snapshot["host"])
    if "discovery_warning" in snapshot:
        print("Using configured roots only.", snapshot["discovery_warning"])
    for root, info in snapshot["checkouts"].items():
        if "unverified" in info:
            print(root, "unverified", info["unverified"])
            continue
        print(root, info.get("revision", "missing")[:9])
        for name, study in info.get("analyses", {}).items():
            print(" ", name, {k: v for k, v in study.items() if k not in ("outstanding", "errors")})
            missing = study.get("outstanding", {})
            show = [
                k + " " + v
                for k, v in missing.items()
                if v not in ("missing", "blocked", "pending")
            ]
            if show:
                print("   ", ", ".join(show[:12]), "…" if len(show) > 12 else "")
