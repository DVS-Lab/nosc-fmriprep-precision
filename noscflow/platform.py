from __future__ import annotations

import json
import os
import platform
import shlex
import shutil
import subprocess
from pathlib import Path

from .config import ROOT, VERSION, checksum, read, require, save


CONTAINER_CHECK = "/nosc-container-check.py"


def container_check_args(*args):
    # Keep sibling files and host Python paths out of imports in the image.
    return ["python", "-I", CONTAINER_CHECK, *args]


def memory_cpu():
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    meminfo = Path("/proc/meminfo")
    if not meminfo.exists():
        return {"cpus": cpus, "available_gib": 0, "load": os.getloadavg()[0], "workloads": {}}
    available = (
        int(
            next(
                l.split()[1] for l in meminfo.read_text().splitlines() if l.startswith("MemAvailable:")
            )
        )
        * 1024
    )
    ceiling = (
        int(next(l.split()[1] for l in meminfo.read_text().splitlines() if l.startswith("MemTotal:")))
        * 1024
    )
    # Respect cgroup v2 ancestors (including tasks in a nested allocation).
    cg = Path("/sys/fs/cgroup")
    for line in Path("/proc/self/cgroup").read_text().splitlines():
        num, controllers, name = line.split(":", 2)
        if num == "0":
            node = cg / name.lstrip("/")
            for parent in [node, *node.parents]:
                if cg not in parent.parents and parent != cg:
                    continue
                mem, used, cpu = (parent / k for k in ("memory.max", "memory.current", "cpu.max"))
                if mem.exists() and mem.read_text().strip() != "max":
                    ceiling = min(ceiling, int(mem.read_text()))
                    available = min(available, int(mem.read_text()) - int(used.read_text()))
                if cpu.exists():
                    quota, period = cpu.read_text().split()
                    if quota != "max":
                        cpus = min(cpus, max(1, int(quota) // int(period)))
        else:
            for c in controllers.split(","):
                root = cg / c
                node = root / name.lstrip("/")
                for parent in (node, *node.parents):
                    if root not in parent.parents and root != parent:
                        continue
                    m, u = parent / "memory.limit_in_bytes", parent / "memory.usage_in_bytes"
                    if c == "memory" and m.exists():
                        ceiling = min(ceiling, int(m.read_text()))
                        available = min(available, int(m.read_text()) - int(u.read_text()))
                    quota, period = parent / "cpu.cfs_quota_us", parent / "cpu.cfs_period_us"
                    if c == "cpu" and quota.exists() and int(quota.read_text()) > 0:
                        cpus = min(cpus, max(1, int(quota.read_text()) // int(period.read_text())))
    workloads = {}
    for proc in Path("/proc").glob("[0-9]*/comm"):
        try:
            name = proc.read_text().strip()
        except OSError:
            continue
        if name in {
            "antsRegistration",
            "fmriprep",
            "mri_robust_temp",
            "recon-all",
            "wk-medic",
            "mriqc",
            "mcflirt",
        }:
            workloads[name] = workloads.get(name, 0) + 1
    return {
        "cpus": cpus,
        "memory_limit_gib": round(ceiling / 2**30, 2),
        "available_gib": round(max(0, available) / 2**30, 2),
        "load": round(os.getloadavg()[0], 2),
        "workloads": workloads,
    }


def slots(r, snapshot, active):
    # The second terms also reserve cores and RAM for just-launched jobs whose load is not yet visible.
    cpu = (
        min(snapshot["cpus"] - snapshot["load"], snapshot["cpus"] - active * r["cpus"])
        - r["reserve_cpus"]
    )
    mem = snapshot["available_gib"] - r["reserve_gib"] - active * r["memory_gib"]
    return max(0, min(r["jobs"] - active, int(cpu // r["cpus"]), int(mem // r["memory_gib"])))


def apptainer(c, mode, binds, args):
    p = c["paths"]
    mounts = [
        (p["templateflow"], "/tf", "ro"),
        (p["license"], "/opt/fs-license.txt", "ro"),
        (ROOT / "noscflow/container_check.py", CONTAINER_CHECK, "ro"),
        *binds,
    ]
    omp = c["resources"]["omp"]
    cmd = [
        "apptainer",
        mode,
        "--cleanenv",
        "--no-home",
        "--pwd",
        "/work",
        "--env",
        f"HOME=/work,XDG_CACHE_HOME=/work/.cache,FSLOUTPUTTYPE=NIFTI_GZ,MPLCONFIGDIR=/work/mpl,TEMPLATEFLOW_HOME=/tf,FS_LICENSE=/opt/fs-license.txt,OMP_NUM_THREADS={omp},OPENBLAS_NUM_THREADS=1,"
        f"MKL_NUM_THREADS=1,JULIA_NUM_THREADS={omp},ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={omp}",
    ]
    for src, dest, perms in mounts:
        cmd.extend(["-B", f"{Path(src).absolute()}:{dest}:{perms}"])
    return [*cmd, p["container"], *args]


def fmriprep_args(c, sub, stage, cond=None, cache=False):
    r = c["resources"]
    argv = [
        "/bids",
        "/out",
        "participant",
        "--participant-label",
        sub,
        "--subject-anatomical-reference",
        "unbiased",
        "--fs-license-file",
        "/opt/fs-license.txt",
        "--output-spaces",
        "T1w",
        "--nprocs",
        str(r["cpus"]),
        "--omp-nthreads",
        str(r["omp"]),
        "--mem",
        f'{r["memory_gib"] * 1024}M',
        "--random-seed",
        str(c["random_seed"]),
        "--skull-strip-fixed-seed",
        "--notrack",
        "-v",
        "--skip-bids-validation",
        "--stop-on-first-crash",
        "-w",
        "/work",
    ]
    if c.get("registration", "freesurfer-bbr") == "fsl-bbr":
        argv.append("--fs-no-reconall")
    else:
        argv += ["--fs-subjects-dir", "/fs"]
    if stage == "anatomy":
        return [*argv, "--anat-only"]
    argv += ["--derivatives", "anat=/anat"]
    if cache:
        # rc1's ToDict action replaces the entire mapping on a repeated option.
        argv.append("prior=/prior")
    argv += [
        "--hmc-method",
        "mcflirt",
        "--bold-coreg-level",
        cond["coreg"],
        "--level",
        stage,
        "--force",
        "bbr",
        "--ignore",
        "fmap-jacobian",
    ]
    if cond["reference"] == "static-first":
        argv += ["medic"]
    else:
        argv += ["--medic-boldref", cond["reference"]]
    if stage == "full":
        argv += ["--me-output-echos"]
    return argv


def invoke(argv, logfile, lock_fd=None, capture=None):
    with logfile.open("a") as log:
        print("$ " + shlex.join(map(str, argv)), file=log, flush=True)
        output_start = log.tell()
        cmd = list(map(str, argv))
        measure = Path("/usr/bin/time").is_file() and platform.system() == "Linux"
        if measure:
            cmd = [
                "/usr/bin/time",
                "-a",
                "-o",
                str(logfile.with_suffix(".usage")),
                "-f",
                "%e %M %U %S",
                *cmd,
            ]
        try:
            if capture:
                with capture.open("w") as out:
                    subprocess.run(
                        cmd,
                        stdout=out,
                        stderr=log,
                        check=True,
                        stdin=subprocess.DEVNULL,
                        pass_fds=() if lock_fd is None else (lock_fd,),
                    )
            else:
                subprocess.run(
                    cmd,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    check=True,
                    stdin=subprocess.DEVNULL,
                    pass_fds=() if lock_fd is None else (lock_fd,),
                )
        except subprocess.CalledProcessError as exc:
            with logfile.open("rb") as recorded:
                recorded.seek(max(output_start, logfile.stat().st_size - 8192))
                tail = recorded.read().decode(errors="replace").strip().splitlines()[-32:]
            detail = "\n" + "\n".join(tail) if tail else ""
            locations = f"{logfile} and {capture}" if capture else str(logfile)
            raise RuntimeError(f"Command exited {exc.returncode}. See {locations}.{detail}") from exc


def copy_subjects(source, dest):
    """Give each consumer its own writable reconstruction, using copy-on-write when available."""
    dest.mkdir(parents=True, exist_ok=True)
    if platform.system() == "Linux":
        subprocess.run(["cp", "-a", "--reflink=auto", str(source) + "/.", str(dest)], check=True)
    else:
        shutil.copytree(source, dest, dirs_exist_ok=True)


def host_check(c, private, raw_gib):
    require(
        platform.system() == "Linux",
        "Run preflight on Linux2. The Mac supports dry-run and synthetic tests.",
    )
    for name in ["git", "apptainer", "cp"]:
        require(shutil.which(name), f"Missing {name} on PATH. Load the Linux2 lab environment.")
    import nibabel, numpy, scipy, matplotlib

    p, r = c["paths"], c["resources"]
    for key in ("license", "container"):
        f = Path(p[key])
        require(
            f.is_file() and f.stat().st_size and os.access(f, os.R_OK), f"Check readable {key}: {f}"
        )
    require(Path(p["templateflow"]).is_dir(), f"Missing TemplateFlow cache {p['templateflow']}")
    disks = {}
    for base in [ROOT, Path(p["scratch"])]:
        base.mkdir(exist_ok=True, parents=True)
        require(os.access(base, os.W_OK | os.X_OK), f"Output path not writable: {base}")
        free = shutil.disk_usage(base).free / 2**30
        disks[str(base)] = round(free, 1)
    # Initial headroom estimates in addition to the reserve, counted once per filesystem.
    roots = [ROOT, Path(p["scratch"])]
    estimates = [
        raw_gib * (3 + len(c["conditions"]) + len(c["full"])),
        raw_gib * 2 * (1 + len(c["conditions"]) + len(c["full"])),
    ]
    if "cohort" in c:
        # The stage-specific forecast is calculated with observed pilot measurements.
        estimates = [raw_gib, 0]
    for device in {x.stat().st_dev for x in roots}:
        parts = [(b, e) for b, e in zip(roots, estimates) if b.stat().st_dev == device]
        print(
            f"Initial storage estimate {sum(e for _,e in parts):.1f} GiB plus {r['free_disk_gib']} GiB reserve on {parts[0][0]}"
        )
        require(
            disks[str(parts[0][0])] > r["free_disk_gib"],
            f"Available storage below reserve at {parts[0][0]}",
        )
        if disks[str(parts[0][0])] < sum(e for _, e in parts) + r["free_disk_gib"]:
            print(
                "Estimated complete-experiment storage exceeds current headroom. Stages check free space at launch."
            )
    snap = memory_cpu()
    require(
        snap["cpus"] >= r["cpus"] + r["reserve_cpus"],
        "CPU allocation smaller than job plus reserve; lower config resources",
    )
    require(
        snap["memory_limit_gib"] >= r["memory_gib"] + r["reserve_gib"],
        "Memory allocation smaller than job plus reserve; adjust config/resources",
    )
    image = Path(p["container"])
    stat = image.stat()
    identity = [str(image), stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns]
    receipt = private / "container.json"
    prior = read(receipt) if receipt.is_file() else {}
    print("Checking fMRIPrep image identity", flush=True)
    digest = prior["sha256"] if prior.get("identity") == identity else checksum(image)
    save(receipt, {"identity": identity, "sha256": digest})
    private.mkdir(parents=True, exist_ok=True)
    log = private / "preflight.log"
    binds = [(private, "/check", "rw"), (p["scratch"], "/scratchcheck", "rw"), (private, "/work", "rw")]
    print("Checking software and mounts inside the fMRIPrep image", flush=True)
    registration = c.get("registration", "freesurfer-bbr")
    invoke(apptainer(c, "exec", binds, container_check_args("environment", registration)), log)
    software = read(private / "environment.json")
    require(software["fmriprep"] == VERSION, f"Expected {VERSION}, found {software['fmriprep']}")
    software.update(
        image_sha256=digest,
        host_python=platform.python_version(),
        host_numpy=numpy.__version__,
        host_scipy=scipy.__version__,
        host_nibabel=nibabel.__version__,
        host_matplotlib=matplotlib.__version__,
    )
    print("Active workloads and resources", json.dumps(snap))
    if "cohort" not in c:
        print("available heavy-job slots", slots(r, snap, 0))
    print(
        "Free GiB",
        disks,
        "configured read-only data roots present",
        [s for s in p["sources"] if Path(s).is_dir()],
    )
    return software
