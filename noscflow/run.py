from __future__ import annotations

import csv
import json
import platform
import shutil
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor
from copy import copy
from pathlib import Path

import nibabel as nib
import numpy as np

from . import dataset as ds
from .config import (
    ROOT,
    VERSION,
    atomic,
    checksum,
    execution_token,
    holdouts,
    link_input,
    public_root,
    read,
    require,
    runs,
    save,
    signature,
)
from .derivatives import (
    anatomy,
    entities,
    field_products,
    files,
    find_func,
    fs_files,
    hmc_products,
    one,
    project,
    registration,
    reusable,
    sidecar,
    verify_members,
)
from .engine import getstate, graph, verified_states
from .headers import check_headers, describe, probe_all
from .metrics import itk_matrices, qc_stage
from .platform import apptainer, container_check_args, copy_subjects, fmriprep_args, host_check, invoke


def public_manifest(c, inv, records, infos, headers, entries, root=ROOT):
    selected = {r: p for p in c["participants"] for r in runs(p)}
    exclusions = c.get("cohort", {}).get("exclusions", {})
    rows = []
    for r, parts in sorted(inv.items()):
        rows.append(
            dict(
                participant=r.sub,
                session=r.ses,
                task=r.task,
                run=r.number,
                magnitude_echoes=",".join(str(n) for n, t in sorted(parts) if t == "mag"),
                phase_echoes=",".join(str(n) for n, t in sorted(parts) if t == "phase"),
                decision=(
                    "selected" if r in selected else exclusions.get(r.prefix, "outside frozen pilot")
                ),
            )
        )
    atomic(root / "manifests/inventory.tsv", ds.tsv(rows, list(rows[0])))
    chosen = []
    for r, p in selected.items():
        h, m = headers[r.prefix], infos[r.prefix]
        chosen.append(
            dict(
                run=r.prefix,
                role="held-out" if r.ses in holdouts(p) else "training",
                shape="x".join(map(str, h["shape"])),
                voxel_mm="x".join(f"{z:.3f}" for z in h["zooms"]),
                orientation=h["orientation"],
                ped=m["ped"],
                tr_s=m["tr"],
                readout_s=m["readout"],
                echo_times_s=",".join(map(str, m["tes"])),
                anatomy_sessions=",".join(p["anatomical_sessions"]),
            )
        )
    atomic(root / "manifests/selection.tsv", ds.tsv(chosen, list(chosen[0])))
    atomic(
        root / "manifests/inputs.tsv",
        ds.tsv(
            [
                {"file": k, "bytes": v["bytes"], "sha256": v["sha256"]}
                for k, v in sorted(records.items())
            ],
            ["file", "bytes", "sha256"],
        ),
    )
    directories = {
        tuple(Path(k).parts[:2])
        for k in entries
        if k.startswith("sub-") and len(Path(k).parts) > 2 and Path(k).parts[1].startswith("ses-")
    }
    session_rows = []
    for sub, ses in sorted(directories):
        rr = [r for r in inv if "sub-" + r.sub == sub and "ses-" + r.ses == ses]
        anat_count = sum(
            k.startswith(sub + "/" + ses + "/anat/") and k.endswith("_T1w.nii.gz") for k in entries
        )
        session_rows.append(
            dict(
                participant=sub[4:],
                session=ses[4:],
                bold_runs=len(rr),
                t1w_images=anat_count,
                selected_runs=sum(r in selected for r in rr),
            )
        )
    atomic(root / "manifests/sessions.tsv", ds.tsv(session_rows, list(session_rows[0])))
    save(
        root / "manifests/snapshot.json",
        {
            **c["dataset"],
            "acquired_sessions": len(directories),
            "bold_sessions": len({(r.sub, r.ses) for r in inv}),
            "participants": len({r.sub for r in inv}),
            "bold_runs": len(inv),
            "selected_runs": len(chosen),
            **({"excluded_runs": exclusions, "acquisition_runs": len(inv)} if exclusions else {}),
            "selected_bytes": sum(v["bytes"] for v in records.values()),
        },
    )


def prepare_catalog(c, cat, base, offline_headers=None, root=None):
    d = c["dataset"]
    require(
        ds.git(cat, "rev-parse", d["tag"] + "^{commit}").decode().strip() == d["commit"],
        "Dataset pin mismatch",
    )
    entries = ds.tree(cat, d["commit"])
    inv = ds.inventory(entries)
    people = c["participants"]
    cohort = "cohort" in c
    if cohort:
        from .cohort import acquisition_plan

        people, frozen = acquisition_plan(c, inv, entries)
    paths = sorted({path for p in people for path in ds.selected_paths(entries, inv, p, c["sbref"])})
    records = ds.file_records(cat, entries, paths)
    cache = base / "headers.json"
    headers = offline_headers
    if headers is None and not cohort:
        sources = [ROOT / "bids_source" / d["commit"], *c["paths"]["sources"]]
        headers = read(cache) if cache.is_file() else probe_all(records, sources)
    h, info = {}, {}
    blobs = ds.git_blobs(
        cat, [v["blob"] for k, v in records.items() if "blob" in v and k.endswith(".json")]
    )
    for p in c["participants"]:
        if headers is not None:
            h.update(check_headers(headers, p))
        for r in runs(p):
            metadata = {}
            inherited = json.loads(blobs[records[f"task-{r.task}_bold.json"]["blob"]])
            for echo in range(1, 5):
                for part in ("mag", "phase"):
                    rel = str(r.folder / f"{r.prefix}_echo-{echo}_part-{part}_bold.json")
                    md = {**inherited, **json.loads(blobs[records[rel]["blob"]])}
                    metadata[echo, part] = ds.b0_metadata(md, r, part)
            info[r.prefix] = ds.validate_sidecars(r, metadata)
            if cohort:
                row = frozen[r.prefix]
                require(info[r.prefix] == row["acquisition"], f"Frozen metadata mismatch: {r.prefix}")
                if headers is None:
                    h[r.prefix] = row
    if headers is not None:
        save(cache, headers)
    save(base / "files.json", records)
    public_manifest(c, inv, records, info, h, entries, root or public_root(c, signature(c)))
    return records


class FunctionalCacheError(RuntimeError):
    """A projected functional derivative could not be consumed as expected."""


def verify_frame_zero(src, out, kind):
    """Check one fslroi extraction against the original first volume."""
    require(kind in {"fieldmap", "magnitude"}, "Unknown G extraction type")
    label = f"G {kind} frame-zero"
    grid = src.shape[:3]
    require(
        len(src.shape) == 4 and src.shape[3] > 0 and out.shape in (grid, grid + (1,)),
        f"{label} shape mismatch: {src.shape} -> {out.shape}",
    )
    require(np.allclose(out.affine, src.affine, atol=1e-4, rtol=0), f"{label} affine mismatch")
    expected = np.asarray(src.dataobj[..., 0])
    actual = np.asarray(out.dataobj).reshape(grid)
    require(np.isfinite(expected).all() and np.isfinite(actual).all(), f"{label} nonfinite values")
    if np.array_equal(actual, expected):
        return

    # Warpkit stores Hz as scaled uint16. FSL can round the product before
    # adding the intercept, losing relative precision near zero. Reproduce
    # the two possible float32 decodings without loading the other volumes.
    slope = getattr(src.dataobj, "slope", 1.0)
    intercept = getattr(src.dataobj, "inter", 0.0)
    if (
        kind == "fieldmap"
        and src.get_data_dtype().type == np.uint16
        and actual.dtype.type == np.float32
        and (slope, intercept) != (1.0, 0.0)
    ):
        codes = np.rint((expected.astype(np.float64) - intercept) / slope)
        require(np.array_equal(codes * slope + intercept, expected), f"{label} scaling mismatch")
        separate = codes.astype(np.float32) * np.float32(slope) + np.float32(intercept)
        # Vectorized and scalar instructions can round differently in one image.
        if np.all((actual == separate) | (actual == expected.astype(np.float32))):
            return
    delta = np.max(np.abs(expected.astype(np.float64) - actual))
    raise ValueError(f"{label} value mismatch (max absolute difference {delta:.9g})")


class Experiment:
    def __init__(self, c, lock_fd=None):
        self.c = c
        self.registration = c.get("registration", "freesurfer-bbr")
        self.surfaces = self.registration == "freesurfer-bbr"
        self.sig = signature(c)
        self.public = public_root(c, self.sig)
        self.base = ROOT / ".nosc" / self.sig
        self.lock_fd = lock_fd
        self.src = ROOT / "bids_source" / c["dataset"]["commit"]
        self.cat = ROOT / "bids_source" / ("catalog-" + c["dataset"]["commit"] + ".git")
        self.jobs = graph(c)
        self.records = {}
        self.software = {}
        self.token = ""
        if "cohort" in c:
            self.download_slots = threading.BoundedSemaphore(c["resources"]["downloads"])
            self.file_locks = [threading.Lock() for _ in range(64)]

    def preflight(self):
        require(
            platform.system() == "Linux", "Linux2 preflight requires Linux. Use dry-run on the Mac."
        )
        self.base.mkdir(parents=True, exist_ok=True)
        r = self.c["resources"]
        print(f"{self.c['name']} registration {self.registration}. Resource budgets {r}", flush=True)
        print("Checking the pinned Night Owls catalog and selected input headers", flush=True)
        self.cat = ds.catalog(ROOT / "bids_source", self.c["dataset"])
        self.records = prepare_catalog(self.c, self.cat, self.base, root=self.public)
        size = sum(v["bytes"] for v in self.records.values()) / 2**30
        self.software = host_check(self.c, self.base, size)
        if "cohort" in self.c:
            from .resources import Governor

            Governor(self).plan()
        self.software["workflow_commit"] = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
        ).strip()
        self.software["analysis_signature"] = self.sig
        self.software["registration"] = self.registration
        self.token = execution_token(self.sig, self.software)
        print(
            f"Selected {len(self.records)} objects, {size:.2f} GiB; snapshot {self.c['dataset']['commit']}."
        )
        save(self.base / "software.json", self.software)
        save(self.public / "manifests/software.json", self.software)
        save(self.base / "config.json", self.c)
        for root in self.c["paths"]["anatomical_candidates"]:
            if Path(root).is_dir():
                print(
                    "Anatomical candidate",
                    root,
                    "requires a matching input/image receipt and content digests",
                )
        if not self.software["static_cli"]:
            print("G unavailable: wk-medic or fslroi missing in this container. A–F can proceed.")
        return self

    def product(self, name):
        state = getstate(self.base, name)
        require(
            state["status"] == "completed" and state["token"] == self.token,
            f"Prerequisite is incomplete: {name}",
        )
        return state["product"]

    def __call__(self, job, stamp, log):
        if "cohort" in self.c:
            # Threads get private argument dictionaries while sharing read-only receipts.
            worker = copy(self)
            r = self.c["resources"]
            worker.c = {**self.c, "resources": {**r, **r["stages"][job.kind]}}
            return worker.execute_job(job, stamp, log)
        return self.execute_job(job, stamp, log)

    def execute_job(self, job, stamp, log):
        p = next(p for p in self.c["participants"] if p["subject"] == job.sub)
        runlist = runs(p)
        key = Path(self.sig) / job.name / stamp
        out = ROOT / "derivatives" / key
        view = ROOT / "bids" / key
        local = ROOT / "work" / key
        scratch = Path(self.c["paths"]["scratch"]) / key
        for path in (out, local, scratch):
            path.mkdir(parents=True, exist_ok=True)
        for path in (ROOT, scratch):
            require(
                shutil.disk_usage(path).free / 2**30 >= self.c["resources"]["free_disk_gib"],
                f"Disk below reserve at {path}. Add space before resume.",
            )

        def get(name):
            return self.product(job.sub + "." + name)

        def call(mode, extra, argv, capture=None, worker_dir=None):
            work = worker_dir or scratch
            job_log = log if worker_dir is None else local / (worker_dir.name + ".log")
            invoke(
                apptainer(self.c, mode, [(local, "/check", "rw"), (work, "/work", "rw"), *extra], argv),
                job_log,
                self.lock_fd,
                capture,
            )

        cond = next((v for v in self.c["conditions"] if v["id"] == job.condition), {})
        if "cohort" in self.c and job.kind in {"t1", "data"}:
            from .cohort import acquire_inputs

            return acquire_inputs(self, job, p, view, local, log, call)
        if "cohort" in self.c and job.kind not in {"t1", "anatomy", "data"}:
            selected = set(get("data")["runs"])
            runlist = [r for r in runlist if r.prefix in selected]
            p = {
                **p,
                "functional": [{"session": r.ses, "task": r.task, "runs": [r.number]} for r in runlist],
            }
        if job.kind in {"t1", "data"}:
            entries = {
                k: v
                for k, v in self.records.items()
                if not k.startswith("sub-") or k.startswith("sub-" + job.sub + "/")
            }
            wanted = {
                k: v
                for k, v in entries.items()
                if job.kind == "data"
                or "/anat/" in k
                or k in {"dataset_description.json", "README"}
                or k.endswith("_scans.tsv")
                or k == "scans.json"
            }
            # Data and anatomy stages never write the same source object concurrently.
            image_count = sum(k.endswith(".nii.gz") for k in wanted)
            done = 0
            with log.open("a", buffering=1) as acquisition_log:

                def progress(message):
                    print(message, file=acquisition_log)
                    print(f"{job.name} {message}", flush=True)

                progress(
                    f"Checking local inputs and fetching missing images from OpenNeuro S3 ({image_count} images)"
                )
                for k, v in wanted.items():
                    ds.fetch_one(self.src, v, self.c["paths"]["sources"], k, self.cat, progress)
                    if k.endswith(".nii.gz"):
                        done += 1
                        progress(f"Verified image {done}/{image_count}: {Path(k).name}")
            selected = [] if job.kind == "t1" else runlist
            ds.stage_view(self.src, view, wanted, p, selected, holdouts(p))
            audit = self.validate_view(view, p, selected, "dynamic", local, call)
            paths = [*view.rglob("*"), *audit]
            if job.kind == "data":
                # Separate one-run view includes the same anatomical inputs, with its own database.
                smoke = view.parent / (stamp + "-smoke")
                ds.stage_view(self.src, smoke, wanted, p, runlist[:1], holdouts(p))
                paths += [*smoke.rglob("*")]
            else:
                smoke = None
            return {"view": str(view), "smoke": str(smoke) if smoke else None}, [
                f for f in paths if f.is_file()
            ]
        if job.kind == "static":
            require(self.software["static_cli"], "G needs wk-medic and fslroi in the specified image")
            source = Path(get("data")["view"])
            view, runlist, omitted = self.static_view(source, view, p, local, scratch, call)
            audit = self.validate_view(view, p, runlist, "static", local, call)
            product = {"view": str(view), "available": [r.prefix for r in runlist], "omitted": omitted}
            return product, [f for f in view.rglob("*") if f.is_file()] + audit
        if "cohort" in self.c and cond.get("reference") == "static-first":
            available = set(get("static-" + job.condition)["available"])
            runlist = [r for r in runlist if r.prefix in available]
        if job.kind in {"spatial", "temporal"}:
            name = ("minimal-" if job.kind == "spatial" else "full-") + job.condition
            paths = qc_stage(get(name), get("anatomy")["anatomy"], p, local)
            packet = read(local / "metrics.json")
            return {"qc": str(local), "omitted": packet.get("omitted", {})}, paths
        if job.kind == "anatomy":
            view = Path(get("t1")["view"])
            fs = out / "sourcedata/freesurfer"
            identity = {
                "registration": self.registration,
                "container": self.software["image_sha256"],
                "templates": self.software["template_sha256"],
                "threads": [self.c["resources"]["cpus"], self.c["resources"]["omp"]],
                "fmriprep": VERSION,
                "reference": "unbiased",
                "seed": self.c["random_seed"],
                "output_spaces": ["T1w"],
                "subject": job.sub,
                "inputs": {
                    k: v["sha256"]
                    for k, v in self.records.items()
                    if k.startswith("sub-" + job.sub + "/") and "/anat/" in k
                },
            }
            candidate = self.external_anatomy(identity, log)
            if candidate:
                # Copy the derivative inventory verified for this registration backend.
                inventory = read(candidate / "nosc-anatomy.json")["digests"]
                for rel in inventory:
                    dest = out / rel
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    subprocess.run(
                        ["cp", "--reflink=auto", "-L", str(candidate / rel), str(dest)], check=True
                    )
            else:
                binds = [(view, "/bids", "ro"), (out, "/out", "rw")]
                if self.surfaces:
                    fs.mkdir(parents=True)
                    binds.append((fs, "/fs", "rw"))
                call("run", binds, fmriprep_args(self.c, job.sub, "anatomy"))
            products = anatomy(out, job.sub, self.surfaces)
            relevant = [f for f in (out / ("sub-" + job.sub)).glob("**/anat/*") if f.is_file()]
            expected = fs_files(fs, job.sub) if self.surfaces else []
            t1s = sorted(view.glob("sub-*/ses-*/anat/*_T1w.nii.gz"))
            require(t1s, "No anatomical inputs")
            if len(t1s) == 1:
                with log.open("a") as f:
                    print(
                        "Single-T1w fallback; there is no repeated-acquisition unbiased template",
                        file=f,
                    )
            else:
                # sMRIPrep 0.21 emits one raw-to-reference realignment per accepted T1w.
                # Its preproc T1w sidecar does not enumerate raw inputs.
                xfms = files(out, job.sub, "anat", "_xfm.txt", **{"from": "orig", "to": "T1w"})
                source_entities = ("sub", "ses", "acq", "rec", "run")

                def acquisition(path):
                    ent = entities(path)
                    return tuple(ent.get(k) for k in source_entities)

                require(
                    sorted(map(acquisition, xfms), key=str) == sorted(map(acquisition, t1s), key=str),
                    "Expected one raw-to-common T1w transform per selected anatomical acquisition",
                )
            reuse_files = relevant + [out / "dataset_description.json"]
            if self.surfaces:
                reuse_files.extend(f for f in fs.rglob("*") if f.is_file())
            save(
                out / "nosc-anatomy.json",
                {
                    "identity": identity,
                    "digests": {str(f.relative_to(out)): checksum(f) for f in reuse_files},
                },
            )
            return {
                "out": str(out),
                "registration": self.registration,
                "fs": str(fs) if self.surfaces else None,
                "n_t1w": len(t1s),
                "anatomy": {k: str(v) for k, v in products.items()},
            }, [*reuse_files, *expected, out / "nosc-anatomy.json"]
        try:
            return self.process(job, p, cond, runlist, out, local, log, call, get)
        except FunctionalCacheError as exc:
            # The same validated anatomy remains mandatory. Preserve the first attempt
            # and build a clean Nipype graph without any functional derivatives.
            with log.open("a") as f:
                print(f"Functional cache could not be verified ({exc}). Recomputing once.", file=f)
            out, local, scratch = [v.with_name(v.name + "-recompute") for v in (out, local, scratch)]
            for path in (out, local, scratch):
                path.mkdir(parents=True)
                require(
                    shutil.disk_usage(path).free / 2**30 >= self.c["resources"]["free_disk_gib"],
                    f"Disk below reserve at {path}. Add space before resume.",
                )
            return self.process(job, p, cond, runlist, out, local, log, call, get, allow_cache=False)

    def external_anatomy(self, identity, log):
        local_receipts = sorted(
            (ROOT / "derivatives").glob(f"*/{identity['subject']}.anatomy/*/nosc-anatomy.json"),
            reverse=True,
        )
        for candidate in [
            *map(Path, self.c["paths"]["anatomical_candidates"]),
            *(p.parent for p in local_receipts),
        ]:
            receipt = candidate / "nosc-anatomy.json"
            if not receipt.is_file():
                continue
            rec = read(receipt)
            original = rec.get("identity", {})
            if {"registration": "freesurfer-bbr", **original} != identity:
                continue
            sub = identity["subject"]
            expected = {
                str(f.relative_to(candidate))
                for f in (candidate / ("sub-" + sub)).glob("**/anat/*")
                if f.is_file()
            }
            fs = candidate / "sourcedata/freesurfer"
            if self.surfaces:
                expected.update(str(f.relative_to(candidate)) for f in fs.rglob("*") if f.is_file())
            expected.add("dataset_description.json")
            if expected == set(rec.get("digests", {})) and all(
                checksum(candidate / k) == rec["digests"][k] for k in expected
            ):
                if self.surfaces:
                    fs_files(fs, sub)
                anatomy(candidate, sub, self.surfaces)
                return candidate
            with log.open("a") as f:
                print(
                    "Skipped anatomical candidate with an incomplete or mismatched receipt",
                    candidate,
                    file=f,
                )
        return None

    def validate_view(self, view, p, runlist, mode, local, call):
        # Inspect every payload header, consistency of scaled phase values, and all indexed B0 associations.
        audit = {}
        for r in runlist:
            if mode == "static":
                continue
            md = ds.metadata_for(view, r)
            audit[r.prefix] = ds.validate_sidecars(r, md)
            for echo in range(1, 5):
                path = view / r.folder / f"{r.prefix}_echo-{echo}_part-phase_bold.nii.gz"
                im = nib.load(path)
                values = np.asarray(im.dataobj[..., 0], dtype=float)
                require(
                    np.isfinite(values).all() and np.ptp(values) > 0,
                    f"Invalid stored/scaled phase at {path}",
                )
                if md[echo, "phase"]["Units"] == "rad":
                    require(
                        np.ptp(values) <= 2 * np.pi + 0.1,
                        f"Phase range inconsistent with radians: {path}",
                    )
                audit[r.prefix][f"phase_range_{echo}"] = [float(values.min()), float(values.max())]
        if mode == "dynamic" and runlist:
            headers = {
                str(path.relative_to(view)): describe(nib.load(path).header)
                for path in view.rglob("*_bold.nii.gz")
            }
            check_headers(
                headers,
                {
                    **p,
                    "functional": [
                        {"session": r.ses, "task": r.task, "runs": [r.number]} for r in runlist
                    ],
                },
            )
        save(local / "metadata-audit.json", audit)
        # Validator outputs may contain private metadata. All errors block; warnings remain in the local JSON.
        report = local / "bids-validator.json"
        try:
            call("exec", [(view, "/bids", "ro")], ["bids-validator", "/bids", "--json"], report)
        except RuntimeError:
            if not report.is_file() or not report.stat().st_size:
                raise
            errors = read(report).get("issues", {}).get("errors", [])
            if not errors:
                raise
            raise ValueError(
                f"BIDS validation errors {sorted({e.get('key') for e in errors})}. Inspect {report}"
            ) from None
        issues = read(report).get("issues", {})
        require(
            "errors" in issues and not issues["errors"], f"BIDS validation failed, inspect {report}"
        )
        verified = [report, local / "metadata-audit.json"]
        if runlist:
            plan = [
                {
                    **vars(r),
                    "id": r.field_id(mode == "static"),
                    "membership": "n/a" if r.ses in holdouts(p) else "include",
                }
                for r in runlist
            ]
            save(local / "runs.json", plan)
            call(
                "exec",
                [(view, "/bids", "ro")],
                container_check_args("associations", p["subject"], mode),
            )
            verified.append(local / "associations.json")
        return verified

    def static_view(self, source, view, p, local, scratch, call):
        def copy_staged(src, dst):
            return (
                shutil.copyfile(src, dst)
                if str(src).endswith((".json", ".tsv"))
                else link_input(src, dst)
            )

        shutil.copytree(
            source,
            view,
            copy_function=copy_staged,
            ignore=shutil.ignore_patterns("*_part-phase_*", "*_scans.tsv"),
        )

        def estimate(r):
            run_work = scratch / r.prefix
            run_work.mkdir()
            d = view / r.folder
            stem = f"sub-{r.sub}_ses-{r.ses}_acq-{r.task}_run-{r.number}"
            fmap = d.parent / "fmap"
            fmap.mkdir(exist_ok=True)
            prefix = "/work/" + stem
            base = "/dynamic/" + str(r.folder / r.prefix)
            cmd = [
                "wk-medic",
                "--n-cpus",
                str(self.c["resources"]["omp"]),
                "--magnitude",
                *[f"{base}_echo-{i}_part-mag_bold.nii.gz" for i in range(1, 5)],
                "--phase",
                *[f"{base}_echo-{i}_part-phase_bold.nii.gz" for i in range(1, 5)],
                "--metadata",
                *[f"{base}_echo-{i}_part-phase_bold.json" for i in range(1, 5)],
                "--out-prefix",
                prefix,
            ]
            binds = [(source, "/dynamic", "ro"), (view, "/static", "rw")]
            call("exec", binds, cmd, worker_dir=run_work)
            dest = "/static/" + str(fmap.relative_to(view) / stem)
            for infile, suffix in [
                (prefix + "_fieldmaps.nii", "fieldmap"),
                (base + "_echo-1_part-mag_bold.nii.gz", "magnitude"),
            ]:
                call(
                    "exec",
                    binds,
                    ["fslroi", infile, dest + "_" + suffix + ".nii.gz", "0", "1"],
                    worker_dir=run_work,
                )
                out = nib.load(fmap / (stem + "_" + suffix + ".nii.gz"))
                src = nib.load(
                    run_work / (stem + "_fieldmaps.nii")
                    if suffix == "fieldmap"
                    else source / r.folder / (r.prefix + "_echo-1_part-mag_bold.nii.gz")
                )
                verify_frame_zero(src, out, suffix)
            targets = []
            for file in sorted(d.glob(r.prefix + "_echo-*_part-mag_bold.json")):
                md = read(file)
                md.pop("B0FieldIdentifier")
                md["B0FieldSource"] = r.field_id(True)
                save(file, md)
                targets.append(
                    str(
                        (file.parent / (file.name[:-5] + ".nii.gz")).relative_to(
                            view / ("sub-" + r.sub)
                        )
                    )
                )
            for suffix, part in [("fieldmap", "phase"), ("magnitude", "mag")]:
                md = read(source / r.folder / (r.prefix + f"_echo-1_part-{part}_bold.json"))
                for k in (
                    "B0FieldIdentifier",
                    "B0FieldSource",
                    "EchoTime1",
                    "EchoTime2",
                    "IntendedFor",
                    "Units",
                ):
                    md.pop(k, None)
                if suffix == "fieldmap":
                    md.update(Units="Hz", B0FieldIdentifier=r.field_id(True), IntendedFor=targets)
                save(fmap / (stem + "_" + suffix + ".json"), md)

        limits = self.c["resources"]
        workers = limits["cpus"] // limits["omp"] if "cohort" in self.c else 1
        runlist = runs(p)
        failures = {}
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(estimate, r): r for r in runlist}
            for future, r in futures.items():
                try:
                    future.result()
                except (RuntimeError, OSError, ValueError, nib.filebasedimages.ImageFileError) as exc:
                    if "cohort" not in self.c:
                        raise
                    failures[r.prefix] = str(exc)
        if failures:
            save(local / "static-errors.json", failures)
            runlist = [r for r in runlist if r.prefix not in failures]
            require(runlist, f"All static estimates failed. Inspect {local}/static-errors.json")
            # Retain every partial result. Publish a second, filtered read-only
            # input view so no incomplete field can enter fMRIPrep.
            rejected = tuple(name + "_" for k in failures for name in (k, k.replace("_task-", "_acq-")))
            clean = view.with_name(view.name + "-accepted")
            shutil.copytree(
                view,
                clean,
                copy_function=copy_staged,
                ignore=lambda _, names: [name for name in names if name.startswith(rejected)],
            )
            view = clean
        for scans in source.glob("sub-*/ses-*/*_scans.tsv"):
            session = view / scans.parent.relative_to(source)
            with scans.open() as f:
                reader = csv.DictReader(f, delimiter="\t")
                rows = [row for row in reader if (session / row["filename"]).is_file()]
                cols = reader.fieldnames
            for path in sorted((session / "fmap").glob("*.nii.gz")):
                rows.append({**dict.fromkeys(cols, "n/a"), "filename": str(path.relative_to(session))})
            atomic(session / scans.name, ds.tsv(rows, cols))
        return view, runlist, {key: "G static estimation or extraction failed" for key in failures}

    def process(self, job, p, cond, runlist, out, local, log, call, get, allow_cache=True):
        anat = get("anatomy")
        smoke = job.kind == "smoke"
        level = "full" if smoke or job.kind == "full" else "minimal"
        if smoke:
            cond = {"id": "smoke", "coreg": "run", "reference": "mean-field"}
            runlist = runlist[:1]
        static = cond["reference"] == "static-first"
        data = get("data")
        view = Path(
            get("static-" + cond["id"])["view"] if static else data["smoke" if smoke else "view"]
        )
        if smoke:
            self.validate_view(view, p, runlist, "dynamic", local, call)
        prior = local / "prior"
        states = verified_states(self.base, self.jobs, self.token)
        candidates = []
        if allow_cache and job.kind == "full":
            candidates.append(get("minimal-" + cond["id"]))
        if allow_cache and not smoke:
            for suffix in ["minimal-" + v["id"] for v in self.c["conditions"]] + ["smoke"]:
                s = states.get(job.sub + "." + suffix, {})
                if s.get("status") == "completed":
                    candidates.append(s["product"])
        if allow_cache and "cohort" in self.c and not static and job.kind in {"smoke", "minimal"}:
            from .cohort import pilot_candidates

            if not any(all(r.prefix in item["runs"] for r in runlist) for item in candidates):
                with log.open("a") as stream:
                    try:
                        candidates.extend(pilot_candidates(self, job.sub, runlist, view, stream))
                    except (OSError, KeyError, ValueError) as exc:
                        print(f"Pilot cache unavailable, estimating locally: {exc}", file=stream)
        pairs = []
        by_relative = set()
        hits = {"hmc": 0, "field": 0}
        hit_ids = set()
        donors = {}
        for r in runlist:
            supplied = set()
            for candidate in candidates:
                if r.prefix not in candidate.get("runs", {}) or (
                    not static and candidate["reference"] == "static-first"
                ):
                    continue
                donors[r.prefix] = {
                    k: candidate[k] for k in ("condition", "reference", "coreg", "level", "out")
                }
                for f in reusable(candidate, r, static, cond["id"], level):
                    root = next(
                        ancestor.parent for ancestor in f.parents if ancestor.name == "sub-" + job.sub
                    )
                    rel = f.relative_to(root)
                    if rel not in by_relative:
                        pairs.append((root, f))
                        by_relative.add(rel)
                    if "_desc-hmc_xfm" in f.name:
                        supplied.add("hmc")
                    if "_desc-preproc_fieldmap" in f.name:
                        supplied.add("field")
                        hit_ids.add(r.field_id())
                break
            for h in supplied:
                hits[h] += 1
        save(local / "reuse.json", donors)
        if pairs:
            project(prior, pairs, VERSION)
        # Project only anatomical derivative files, excluding any unrelated functional or scans tables.
        anat_base = Path(anat["out"])
        anat_view = local / "anat"
        project(
            anat_view,
            [(anat_base, f) for f in (anat_base / ("sub-" + job.sub)).glob("**/anat/*") if f.is_file()],
            VERSION,
        )
        binds = [
            (view, "/bids", "ro"),
            (out, "/out", "rw"),
            (anat_view, "/anat", "ro"),
        ]
        if self.surfaces:
            fs = local / "fs"
            copy_subjects(Path(anat["fs"]), fs)
            binds.append((fs, "/fs", "rw"))
        if pairs:
            binds.append((prior, "/prior", "ro"))
        start = 0 if allow_cache else log.stat().st_size
        try:
            call("run", binds, fmriprep_args(self.c, job.sub, level, cond, bool(pairs)))
        except RuntimeError as exc:
            if pairs:
                raise FunctionalCacheError(str(exc)) from exc
            raise
        with log.open("rb") as stream:
            stream.seek(start)
            logs = stream.read().decode(errors="replace")
        require(
            "ANAT Found preprocessed T1w" in logs
            and "ANAT Found discrete segmentation" in logs
            and "ANAT Found brain mask" in logs,
            f"Could not confirm common anatomy reuse in {log}",
        )
        if hits["hmc"] and (
            logs.count("Found motion correction transforms") < hits["hmc"]
            or logs.count("Found HMC boldref") < hits["hmc"]
        ):
            raise FunctionalCacheError("HMC reuse was requested but not confirmed")
        if hits["field"]:
            messages = [
                line
                for line in logs.splitlines()
                if "Precomputed B0 field inhomogeneity maps found" in line
            ]
            if not all(any(repr(fid) in line for line in messages) for fid in hit_ids):
                raise FunctionalCacheError("MEDIC cache IDs were not confirmed by the workflow log")
        if not static:
            require(
                logs.count("Coregistration reference for MEDIC: " + cond["reference"]) >= len(runlist),
                "The image did not report the requested dynamic MEDIC reference for every run",
            )
        if static:
            require(
                logs.count("Stage 3: Adding fieldmap reconstruction workflow") >= len(runlist),
                "G static reconstruction was not confirmed in the fMRIPrep log",
            )
        if (
            job.kind == "full"
            and pairs
            and not static
            and (logs.count("Found coregistration reference - skipping Stage 4") < len(runlist))
        ):
            raise FunctionalCacheError("Same-condition minimal reference reuse was not confirmed")
        record = {
            "condition": cond["id"],
            "reference": cond["reference"],
            "coreg": cond["coreg"],
            "registration": self.registration,
            "level": level,
            "runs": {},
            "cache_hits": hits,
            "cache_recomputed": not allow_cache,
            "echo2_unavailable": {},
            "out": str(out),
        }
        expected = [out / "dataset_description.json"]
        # Resolve derivatives omitted when fMRIPrep confirms and consumes a precomputed input.
        # A full run may reuse only part of the same-condition minimal graph; combine the two validated layers.
        inspected = local / "observed"
        observed = {}
        for root in [prior, out] if pairs else [out]:
            for dtype in ("func", "fmap"):
                for f in (root / ("sub-" + job.sub)).glob("**/" + dtype + "/*"):
                    if f.is_file():
                        observed[f.relative_to(root)] = f
        for rel, source in observed.items():
            target = inspected / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            link_input(source, target)
        template, record["template_membership"] = verify_members(
            inspected, runlist, holdouts(p), cond["coreg"]
        )
        expected.extend(template)
        for r in runlist:
            raw = view / r.folder / (r.prefix + "_echo-1_part-mag_bold.nii.gz")
            n = nib.load(raw).shape[3]
            ref, mask, chain = registration(inspected, r, cond["coreg"])
            if self.registration == "fsl-bbr":
                metadata = chain[-1].with_suffix(".json")
                require(
                    metadata.is_file()
                    and any(
                        tool.get("Name") == "flirt" for tool in read(metadata).get("GeneratedBy", [])
                    ),
                    f"Expected FLIRT provenance on the BOLD-to-T1w transform for {r.prefix}: {metadata}",
                )
                expected.append(metadata)
            ri = nib.load(ref)
            mi = nib.load(mask)
            require(
                len(ri.shape) == 3
                and ri.shape == mi.shape
                and np.allclose(ri.affine, mi.affine)
                and np.asanyarray(mi.dataobj).any()
                and np.ptp(np.asanyarray(ri.dataobj)) > 0,
                f"Invalid run reference or mask for {r.prefix}",
            )
            row = {
                **hmc_products(inspected, r),
                "ref": ref,
                "mask": mask,
                "chain": chain,
                "template": template[:1],
            }
            require(
                len(itk_matrices(row["motion"])) == n and all(len(itk_matrices(f)) == 1 for f in chain),
                f"Invalid transformation counts for {r.prefix}",
            )
            if static:
                transform = find_func(
                    inspected, r, "_xfm.txt", **{"from": "run", "to": r.field_id(True), "desc": "fmap"}
                )
                require(len(itk_matrices(transform)) == 1, "No actual static fieldmap registration")
                static_fields = files(
                    inspected,
                    r.sub,
                    "fmap",
                    "_fieldmap.nii.gz",
                    ses=r.ses,
                    fmapid=r.field_id(True),
                    desc="preproc",
                )
                static_map = one(static_fields, "static Hz fieldmap")
                require(
                    nib.load(static_map).shape[3:] in {(), (1,)}
                    and read(sidecar(static_map)).get("Units") == "Hz",
                    "G did not produce a static Hz field",
                )
                row["static_xfm"], row["static_field"] = transform, static_map
            else:
                row.update(field_products(inspected, r, raw))
            if level == "full":
                oc = find_func(inspected, r, "_bold.nii.gz", space="T1w", desc="preproc", echo=None)
                cf = find_func(inspected, r, "_timeseries.tsv", desc="confounds")
                row.update(combined=oc, confounds=cf)
                e2s = files(
                    inspected, r.sub, "func", "_bold.nii.gz", r, echo="2", space=None, desc="preproc"
                )
                try:
                    echo = one(e2s, "resampled acquired echo 2")
                    echo_img = nib.load(echo)
                    require(
                        echo_img.shape == (*ri.shape, n)
                        and np.allclose(echo_img.affine, ri.affine, atol=1e-4),
                        "Native echo 2 and the individual run reference have different grids or frame counts",
                    )
                    require(
                        np.isclose(
                            read(sidecar(echo))["EchoTime"],
                            read(view / r.folder / (r.prefix + "_echo-2_part-mag_bold.json"))[
                                "EchoTime"
                            ],
                        ),
                        "Echo 2 metadata mismatch",
                    )
                    require(
                        np.ptp(np.asanyarray(echo_img.dataobj[..., n // 2])) > 0,
                        "Echo 2 contains an empty middle volume",
                    )
                    row["echo2"] = echo
                except (ValueError, KeyError, OSError, nib.filebasedimages.ImageFileError) as exc:
                    record["echo2_unavailable"][r.prefix] = str(exc)
                    with log.open("a") as f:
                        print(
                            f"Unusable echo 2 for {r.prefix}: {exc}. Combined QC can proceed.", file=f
                        )
                img = nib.load(oc)
                require(
                    len(img.shape) == 4
                    and img.shape[3] == n
                    and np.ptp(np.asanyarray(img.dataobj[..., n // 2])) > 0,
                    f"Incomplete combined time series {oc}",
                )
                with cf.open() as f:
                    require(
                        len(list(csv.DictReader(f, delimiter="\t"))) == n,
                        f"Confounds length mismatch for {r.prefix}",
                    )
            expected.extend(x for v in row.values() for x in (v if isinstance(v, list) else [v]))
            record["runs"][r.prefix] = {
                k: ([str(f) for f in v] if isinstance(v, list) else str(v)) for k, v in row.items()
            }
            record["runs"][r.prefix]["n_frames"] = n
        # Confirm identity if the container chose to emit any additional anatomy into the new derivative.
        for name, path in anat["anatomy"].items():
            matches = list((out / ("sub-" + job.sub)).glob("**/anat/" + Path(path).name))
            for f in matches:
                ia, ib = nib.load(f), nib.load(path)
                require(
                    ia.shape == ib.shape
                    and np.allclose(ia.affine, ib.affine, atol=1e-4)
                    and np.array_equal(np.asarray(ia.dataobj), np.asarray(ib.dataobj)),
                    f"Common anatomical {name} changed in {job.name}",
                )
        expected.extend(observed.values())
        expected += list(inspected.rglob("*.json"))
        save(local / "verified.json", record)
        return record, [*expected, local / "verified.json", local / "reuse.json"]
