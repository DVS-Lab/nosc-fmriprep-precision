"""Resumable registration-only experiment in a private sibling checkout."""

from __future__ import annotations

from collections import defaultdict
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from itertools import zip_longest
import os
from pathlib import Path
import shutil
import sys
import time
import traceback

import nibabel as nb
import numpy as np
import scipy

from analysis.sbref.runner import config
from analysis.sharedreward.inputs import digest
from analysis.transfer import inputs
from analysis.transfer.report import planned_pairs
from analysis.transfer.runner import check_image
from analysis.validation.sources import COHORT, SPATIAL, revision
from noscflow.config import ROOT, checksum, read, require, save, timestamp
from noscflow.engine import stamps
from noscflow.platform import apptainer, invoke, memory_cpu
from . import experiment as exp, report

HOME = ROOT / ".nosc/split-reference"
LOCK = HOME / "runner.lock"
SCRIPT = Path(__file__).with_name("register.py")


def plan():
    # Rotate through participants instead of completing one person's visits first.
    groups = defaultdict(list)
    for prefix, _ in planned_pairs():
        groups[prefix.split("_")[0]].append(prefix)
    return [r for row in zip_longest(*groups.values()) for r in row if r]


def preflight():
    require(shutil.which("apptainer"), "Launch on Linux2 with Apptainer available")
    require(ROOT.resolve() not in {COHORT, SPATIAL}, "Use a new sibling checkout")
    ctx = inputs.snapshot(COHORT, SPATIAL)
    check_image(COHORT, ctx)
    paths = config()["paths"]
    tf = Path(paths["templateflow"]) / "tpl-MNI152NLin2009cAsym"
    templates = [
        tf / ("tpl-MNI152NLin2009cAsym_res-02_desc-" + s + ".nii.gz")
        for s in ("brain_mask", "fMRIPrep_boldref")
    ]
    for path in [Path(paths["license"]), *templates]:
        require(path.is_file() and path.stat().st_size > 0, f"Missing required file {path}")
    code = [ROOT / "split-reference", inputs.MANIFEST, ROOT / "config/cohort.json"]
    for folder in ("analysis", "noscflow"):
        code.extend(sorted((ROOT / folder).rglob("*.py")))
    runs = {prefix: exp.resolve(ctx, prefix) for prefix in plan()}
    identity = dict(
        code={str(p.relative_to(ROOT)): checksum(p) for p in code},
        cohort=inputs.ORIGINAL,
        spatial=inputs.SBREF,
        image=ctx.software["image_sha256"],
        templates={str(p): checksum(p) for p in templates},
        host=[sys.version, nb.__version__, np.__version__, scipy.__version__],
        runs={prefix: digest(source) for prefix, source in runs.items()},
    )
    return runs, identity


def check_source(source):
    for group in [source["data"], source["echoes"], *source["controls"].values()]:
        require(stamps(group["stamps"]) == group["stamps"], "An input changed during analysis")


def register(folder, anatomy, fd):
    c = config()
    c["resources"]["omp"] = 1
    mounts = [(folder, "/work", "rw"), (SCRIPT, "/register.py", "ro")]
    for key in ("t1", "mask", "dseg"):
        p = Path(anatomy[key]).resolve(strict=True)
        require(p.name.endswith(".nii.gz"), f"Expected gzipped anatomical image {p}")
        mounts.append((p, f"/split-anat/{key}.nii.gz", "ro"))
    argv = apptainer(c, "exec", mounts, ["python", "-I", "/register.py", *exp.KEYS])
    invoke(argv, folder / "registration.log", lock_fd=fd)


def process(base, folder, source, fd):
    start = time.monotonic()
    data = source["data"]
    prefix = data["prefix"]
    folder.mkdir(parents=True, exist_ok=False)
    check_source(source)
    save(folder / "inputs.json", source)
    frames = exp.prepare(folder, data, source["echoes"])
    save(folder / "frames.json", frames)
    register(folder, data["anatomy"], fd)
    result = exp.evaluate(folder, data, source["controls"])
    check_source(source)
    save(folder / "scores.json", result)
    products = [p for p in folder.iterdir() if p.name.endswith((".nii.gz", ".txt", ".json"))]
    save(
        base / "jobs" / (prefix + ".json"),
        dict(
            source=digest(source),
            path=str(folder),
            products=stamps(products),
            scores=checksum(folder / "scores.json"),
            finished=timestamp(),
            seconds=time.monotonic() - start,
        ),
    )
    return result


def completed(base, runs):
    done = {}
    for prefix, source in runs.items():
        file = base / "jobs" / (prefix + ".json")
        if not file.is_file():
            continue
        try:
            receipt = read(file)
            scores = Path(receipt["path"]) / "scores.json"
            if (
                receipt["source"] == digest(source)
                and stamps(receipt["products"]) == receipt["products"]
                and checksum(scores) == receipt["scores"]
            ):
                check_source(source)
                done[prefix] = read(scores)
        except (ValueError, KeyError, OSError, TypeError):
            continue
    return done


def slots(limit, active, info, free):
    # At most one single-threaded workflow per run. Leave room for other work
    # and for active workflows to grow into their registration steps.
    return max(
        0,
        min(
            limit - active,
            int(info["cpus"] - 16 - info["load"] - active),
            int((info["available_gib"] - 24) / 6) - active,
            int((free - 700) / 4) - active,
        ),
    )


def schedule(base, output, runs, limit, fd, status):
    done = completed(base, runs)
    queue = [name for name in runs if name not in done]
    active, errors = {}, {}
    planned = list(runs)
    started = time.monotonic()
    reused = len(done)
    report.write(output, planned, done)
    with ThreadPoolExecutor(max_workers=limit) as workers:
        while active or queue:
            info = memory_cpu()
            free = shutil.disk_usage(base).free / 2**30
            count = slots(limit if done else 1, len(active), info, free)
            for _ in range(min(count, len(queue))):
                prefix = queue.pop(0)
                folder = base / "work" / prefix / timestamp()
                print(f"Starting {prefix} in {folder}", flush=True)
                future = workers.submit(process, base, folder, runs[prefix], fd)
                active[future] = (prefix, folder)
            status(
                "Fitting" if active else "Waiting for resources",
                completed=len(done),
                reused=reused,
                pending=len(queue),
                active={p: str(d) for p, d in active.values()},
                failed=list(errors),
                available_gib=info["available_gib"],
                free_gib=round(free, 1),
                elapsed_seconds=round(time.monotonic() - started, 1),
            )
            if not active:
                time.sleep(20)
                continue
            finished, _ = wait(active, timeout=20, return_when=FIRST_COMPLETED)
            for future in finished:
                prefix, folder = active.pop(future)
                try:
                    done[prefix] = future.result()
                    print(f"Verified {prefix} ({len(done)}/{len(runs)})", flush=True)
                except Exception as exc:
                    traceback.print_exc()
                    errors[prefix] = dict(error=str(exc), attempt=str(folder))
                    save(folder / "failure.json", errors[prefix])
                    if not done:
                        raise RuntimeError(f"First run failed. See {folder}") from exc
            if finished:
                report.write(output, planned, done)
    require(not errors, f"Failed runs {list(errors)}. Inspect the log before resuming.")
    return done


def run(launch, limit, fd):
    path = Path(launch["status"])

    def status(stage, **kw):
        save(path, dict(at=timestamp(), stage=stage, **kw))

    try:
        try:
            os.nice(10)
        except PermissionError:
            print(
                "Process priority is fixed by the host. Resource limits remain active.", flush=True
            )
        status("Checking receipts, saved echoes and container")
        print("Reading full-A echoes and verified SBRef and whole-run transforms", flush=True)
        runs, identity = preflight()
        base = HOME / digest(identity)[:16]
        output = base / "reports" / path.stem
        launch.update(base=str(base), results=str(output))
        save(HOME / "launch.json", launch)
        save(base / "inputs.json", identity)
        done = schedule(base, output, runs, limit, fd, status)
        status("Verifying all sources and outputs", completed=len(done))
        current, after = preflight()
        require(
            identity == after and completed(base, current) == done and set(done) == set(runs),
            "Final validation detected missing or changed data",
        )
        report.write(output, list(runs), done, final=True)
        outputs = [
            output / f
            for f in (
                "summary.tsv",
                "visits.tsv",
                "runs.tsv",
                "directions.tsv",
                "report.md",
                "split.png",
            )
        ]
        save(
            output / "verified.json",
            dict(
                at=timestamp(),
                revision=revision(ROOT),
                runs=len(done),
                inputs=digest(identity),
                outputs={p.name: checksum(p) for p in outputs},
            ),
        )
        status("Verified", completed=len(done))
        print((output / "report.md").read_text(), flush=True)
    except Exception as exc:
        status("Stopped", error=str(exc)[-1500:])
        raise
