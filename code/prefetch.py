"""Optional, detached read-ahead of pinned images while the cohort is waiting."""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from noscflow import dataset as ds
from noscflow.config import ROOT, read, require, save, signature, timestamp, validate
from noscflow.engine import acquire, active
from noscflow.platform import memory_cpu


def inputs(c, base, catalog):
    """Take identities from preflight. Independently resolve the versioned download URLs."""
    d = c["dataset"]
    require(
        ds.git(catalog, "rev-parse", d["tag"] + "^{commit}").decode().strip() == d["commit"],
        "Catalog pin mismatch",
    )
    entries = ds.tree(catalog, d["commit"])
    frozen = read(base / "files.json")
    keys = [k for k in frozen if k.endswith(".nii.gz")]
    require(
        keys
        and all(k in entries and not Path(k).is_absolute() and ".." not in Path(k).parts for k in keys),
        "Unexpected image path in preflight",
    )
    records = ds.file_records(catalog, entries, keys)
    require(
        all(
            (v["sha256"], v["bytes"]) == (frozen[k]["sha256"], frozen[k]["bytes"])
            for k, v in records.items()
        ),
        "Preflight and annex content disagree",
    )
    return records


def missing(records, source, prior):
    # The supervisor handles existing files and its own pilot imports. Never race
    # the pilot-link path, even if the original file is still being checked.
    return sorted(
        (k for k in records if not os.path.lexists(source / k) and not os.path.lexists(prior / k)),
        key=lambda k: (not k.endswith("_T1w.nii.gz"), k),
    )


def idle(base):
    if not active(ROOT / ".nosc/runner.lock"):
        return False
    for p in (base / "jobs").glob("*.json"):
        if read(p)["status"] == "running":
            return False
    return True


def fetch_one(k, records, src, tmp, sources, catalog, ready):
    if not ready() or os.path.lexists(src / k):
        return 0
    # fetch_one streams to a unique temporary file and checks size and SHA-256.
    # A hard link publishes a complete, read-only file, only if still absent.
    f = ds.fetch_one(tmp, records[k], sources, k, catalog)
    try:
        if not ready():
            return 0
        dest = src / k
        dest.parent.mkdir(exist_ok=True, parents=True)
        try:
            os.link(f, dest)
        except FileExistsError:
            return 0
        return records[k]["bytes"]
    finally:
        f.unlink(missing_ok=True)


def hold_reason(snapshot, r, free_gib):
    if snapshot["available_gib"] < r["reserve_gib"] + 16:
        return "RAM"
    if free_gib < r["free_disk_gib"] + 4:
        return "disk"
    if snapshot["load"] + 4 > snapshot["cpus"] - r["reserve_cpus"]:
        return "CPU"
    return ""


def run(c, base):
    os.nice(10)
    pin = c["dataset"]["commit"]
    source = ROOT / "bids_source" / pin
    catalog = source.parent / ("catalog-" + pin + ".git")
    prior = Path(c["cohort"]["pilot_root"]) / "bids_source" / pin
    source.mkdir(parents=True, exist_ok=True)
    records = inputs(c, base, catalog)
    todo = missing(records, source, prior)
    r = c["resources"]
    n = min(4, r["downloads"])
    print(f"Prefetching up to {len(todo)} missing images with {n} streams. T1w first.", flush=True)
    done = total = failed = 0
    report_at = 0
    with tempfile.TemporaryDirectory(
        prefix=".read-ahead-", dir=source.parent
    ) as temp, ThreadPoolExecutor(max_workers=n) as pool:
        tmp = Path(temp)
        require(
            tmp.stat().st_dev == source.stat().st_dev, "Source must support same-device publication"
        )

        def ready():
            return idle(base)

        for start in range(0, len(todo), n):
            if not ready():
                print(
                    "Cohort is active or no longer running. Leaving all acquisition to the supervisor."
                )
                break
            if time.monotonic() >= report_at:
                reason = hold_reason(memory_cpu(), r, shutil.disk_usage(source).free / 2**30)
                while reason and ready():
                    print(f"Prefetch paused for {reason} headroom.", flush=True)
                    time.sleep(15)
                    reason = hold_reason(memory_cpu(), r, shutil.disk_usage(source).free / 2**30)
                report_at = time.monotonic() + 2
            batch = {
                k: pool.submit(
                    fetch_one, k, records, source, tmp, c["paths"]["sources"], catalog, ready
                )
                for k in todo[start : start + n]
            }
            for k, task in batch.items():
                try:
                    size = task.result()
                except (OSError, ValueError, RuntimeError) as exc:
                    failed += 1
                    print(f"Leaving {k} for the supervisor: {exc}", flush=True)
                    continue
                if size:
                    done += 1
                    total += size
                    if done == 1 or done % 25 == 0:
                        print(
                            f"Verified {done} new images, {total/2**30:.2f} GiB. Latest {k}", flush=True
                        )
            require(failed < 8, "Repeated transfer failures. Leaving retries to the supervisor.")
    print(
        f"Finished prefetch. Verified {done} images, {total/2**30:.2f} GiB. {failed} transfer errors.",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--log", action="store_true")
    parser.add_argument("--worker-fd", type=int, help=argparse.SUPPRESS)
    args = parser.parse_args()
    c = validate(read(ROOT / "config/cohort.json"))
    sig = signature(c)
    base = ROOT / ".nosc" / sig
    receipt = base / "prefetch.json"
    if args.log:
        require(receipt.is_file(), "No prefetch log yet")
        print(read(receipt)["log"])
        return
    require(sys.platform.startswith("linux"), "Prefetch is for Linux2 only")
    require(
        (base / "software.json").is_file()
        and read(base / "software.json")["analysis_signature"] == sig
        and (base / "files.json").is_file()
        and (base / "utilization.json").is_file(),
        "Wait for cohort preflight and its first scheduler sample",
    )
    if args.worker_fd is not None:
        with os.fdopen(args.worker_fd, "r+"):
            run(c, base)
        return
    if not idle(base):
        print("Prefetch skipped. The cohort has started work or the supervisor is idle.")
        return
    with acquire(base / "prefetch.lock") as lock:
        log = base / "logs" / (timestamp() + "_prefetch.log")
        with log.open("x") as out:
            p = subprocess.Popen(
                [
                    sys.executable,
                    "-u",
                    str(Path(__file__).resolve()),
                    "--worker-fd",
                    str(lock.fileno()),
                ],
                stdin=subprocess.DEVNULL,
                stdout=out,
                stderr=subprocess.STDOUT,
                start_new_session=True,
                pass_fds=(lock.fileno(),),
                cwd=ROOT,
            )
        save(receipt, {"pid": p.pid, "log": str(log)})
        print(f"Detached prefetch PID {p.pid}. Log {log}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, RuntimeError, subprocess.SubprocessError) as exc:
        sys.exit(f"Prefetch: {exc}")
