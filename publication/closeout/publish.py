"""Export one completed Linux2 study. Use --push to publish verified, aggregate-only results."""

import argparse
from collections import defaultdict
import fcntl
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from noscflow.config import ROOT, atomic, read
from noscflow.dataset import tsv
from . import check_linux2 as audit
from .reconcile import EXPORTS, check, verify_export

ORIGIN = "https://github.com/DVS-Lab/nosc-fmriprep-precision.git"
PUBLIC = Path("publication/closeout")


def collect(projects, tool):
    """Wait on the analysis lock. Never run a wrapper or fall back to a previous result."""
    root = projects / ("nosc-" + tool)
    home = root / ".nosc" / tool
    check(
        root.is_dir() and root.stat().st_uid == os.getuid() and home.resolve() == home,
        "Check the study directory and owner",
    )
    launch = home / "launch.json"
    initial = read(launch)
    print("Waiting for the analysis lock", tool, flush=True)
    with (home / "runner.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_SH)
        state = read(launch)
        check(state["log"] == initial["log"], "The launch changed while waiting")
        q = Path(state["results"])
        check(q.resolve(strict=True) == q and audit.STAMP.fullmatch(q.name), "Invalid result path")
        if tool == "split-reference":
            check(
                q.parent.name == "reports"
                and q.parents[2] == home
                and re.fullmatch("[0-9a-f]{16}", q.parents[1].name),
                "Wrong split directory",
            )
            status = home / "logs" / (q.name + ".json")
            check(
                Path(state["status"]) == status
                and read(status)["stage"] == "Verified"
                and (q / "verified.json").is_file(),
                "Split run is not verified",
            )
            return audit.split(q, projects)
        check(
            q.parent == home and all((q / g / "receipt.json").is_file() for g in ("ABCDEF", "DG")),
            "Both retest receipts are required",
        )
        tables = defaultdict(list)
        for group in ("ABCDEF", "DG"):
            for key, values in audit.retest(q / group, group, publish=True).items():
                tables[key].extend(values)
        return dict(tables)


def render(tool, tables):
    verify_export(tool, tables)
    files = {k: tsv(tables[k], list(tables[k][0])) for k in EXPORTS[tool]}
    identity = hashlib.sha256()
    for name, content in files.items():
        identity.update(name.encode() + b"\0" + content.encode() + b"\0")
    return tool + "-" + identity.hexdigest()[:16], files


def git(base, *args):
    env = dict(os.environ, GIT_TERMINAL_PROMPT="0")
    for k in ("GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE", "GIT_COMMON_DIR", "GIT_OBJECT_DIRECTORY"):
        env.pop(k, None)
    return subprocess.run(
        ["git", "-c", "user.useConfigOnly=true", *args],
        cwd=base,
        env=env,
        check=True,
        stdout=subprocess.PIPE,
        text=True,
        stdin=subprocess.DEVNULL,
        timeout=180,
    ).stdout


def push(tool, tables):
    """Create a clean, fast-forward commit. Do not overwrite a reviewed result or stage a working tree."""
    name, files = render(tool, tables)
    # Two different studies may finish together. Recheck the latest main once on a race.
    for _ in range(2):
        commit = publish_once(tool, name, files)
        if commit:
            return commit
    raise RuntimeError("Remote head changed twice. Verified export retained.")


def publish_once(tool, name, files):
    with tempfile.TemporaryDirectory(prefix="nosc-publish-") as tmp:
        repo = Path(tmp).resolve()
        git(repo, "clone", "--quiet", "--depth", "1", "--branch", "main", "--no-tags", ORIGIN, ".")
        parent = git(repo, "rev-parse", "HEAD").strip()
        target = PUBLIC / "runs" / name
        for folder in (PUBLIC, target):
            base = repo / folder
            check(base.resolve() == base, "Unexpected export directory")
            if all(
                (base / k).is_file() and not (base / k).is_symlink() and (base / k).read_text() == content
                for k, content in files.items()
            ):
                print("Already published", folder, parent)
                return parent
        (repo / target).mkdir(parents=True, exist_ok=False)
        paths = {str(target / k): content for k, content in files.items()}
        for path, content in paths.items():
            (repo / path).write_text(content)
        git(repo, "add", "--", *paths)
        git(repo, "commit", "--quiet", "-m", "Publish verified Night Owls " + tool + " aggregates")
        commit = git(repo, "rev-parse", "HEAD").strip()
        changed = git(repo, "diff", "--name-only", parent, commit).splitlines()
        check(
            set(changed) == set(paths)
            and all(git(repo, "show", commit + ":" + p) == v for p, v in paths.items()),
            "Commit differs from the verified export",
        )
        try:
            git(repo, "push", "origin", "HEAD:refs/heads/main")
        except subprocess.CalledProcessError:
            if git(repo, "ls-remote", "origin", "refs/heads/main").split()[0] == parent:
                raise
            return None
        if git(repo, "ls-remote", "origin", "refs/heads/main").split()[0] != commit:
            return None
        print("Published", target, commit)
        return commit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=tuple(EXPORTS))
    parser.add_argument("--push", action="store_true", help="Commit and push a new snapshot to main")
    args = parser.parse_args()
    projects = Path(os.environ.get("NOSC_PROJECTS", ROOT.parent)).resolve()
    tables = collect(projects, args.study)
    name, files = render(args.study, tables)
    folder = ROOT / "review" / "closeout" / name
    for key, content in files.items():
        atomic(folder / key, content)
    print("Verified local export", folder, flush=True)
    if args.push:
        push(args.study, tables)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, TypeError, RuntimeError, subprocess.SubprocessError) as exc:
        sys.exit(f"Publication stopped. {exc}")
