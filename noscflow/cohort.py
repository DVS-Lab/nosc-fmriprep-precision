"""Frozen cohort selection, source validation and verified pilot imports."""

from __future__ import annotations

import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np

from . import dataset as ds
from .config import ROOT, execution_token, holdouts, link_input, read, require, runs, save
from .derivatives import field_products, hmc_products
from .engine import graph, verified_states
from .headers import describe
from .metrics import itk_matrices


def acquisition_plan(c, inventory, entries):
    """Acquire both documented exceptions, but keep them out of every matched contrast."""
    with (ROOT / "manifests/cohort-runs.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    names = {run.prefix for run in inventory}
    require(len(rows) == len(names) and {r["run"] for r in rows} == names, "Frozen inventory changed")
    selected = {
        r.prefix: "held-out" if r.ses in holdouts(p) else "training"
        for p in c["participants"]
        for r in runs(p)
    }
    require(
        selected == {r["run"]: r["role"] for r in rows if r["role"] != "excluded"},
        "Selection or prespecified holdouts differ from the frozen cohort",
    )
    require(
        c["cohort"]["exclusions"] == {r["run"]: r["reason"] for r in rows if r["role"] == "excluded"},
        "Run-level exceptions differ from the frozen cohort",
    )
    frozen = {}
    for row in rows:
        frozen[row["run"]] = dict(
            shape=list(map(int, row["shape"].split("x"))),
            phase_frames=int(row["phase_frames"]),
            zooms=list(map(float, row["voxel_mm"].split("x"))),
            orientation=row["orientation"],
            acquisition=dict(
                ped=row["ped"],
                readout=float(row["readout_s"]),
                tr=float(row["tr_s"]),
                tes=list(map(float, row["echo_times_s"].split(","))),
            ),
        )
    people = []
    for p in c["participants"]:
        sub = p["subject"]
        sessions = {
            path.split("/")[1][4:]
            for path in entries
            if path.startswith(f"sub-{sub}/") and path.endswith("_T1w.nii.gz")
        }
        require(set(p["anatomical_sessions"]) == sessions, f"Missing T1w sessions for {sub}")
        blocks = [
            dict(session=r.ses, task=r.task, runs=[r.number]) for r in sorted(inventory) if r.sub == sub
        ]
        people.append({**p, "functional": blocks})
    return people, frozen


def audit_headers(c, cat, base, headers=None):
    """Repeat the bounded source audit without acquiring any complete imaging payloads."""
    from .headers import check_headers, probe_all
    from .run import prepare_catalog

    commit = c["dataset"]["commit"]
    entries = ds.tree(cat, commit)
    inventory = ds.inventory(entries)
    _, frozen = acquisition_plan(c, inventory, entries)
    records = prepare_catalog(c, cat, base, root=base)
    if headers is None:
        print("Reading the first 8 KiB of each versioned NIfTI object", flush=True)
        headers = probe_all(records, [])
    require(set(headers) == {k for k in records if k.endswith(".nii.gz")}, "Incomplete source audit")
    for p in c["participants"]:
        check_headers(headers, p)
    for r in inventory:
        prefix = str(r.folder / r.prefix)
        row = frozen[r.prefix]
        ref = headers[prefix + "_echo-1_part-mag_bold.nii.gz"]
        require(
            ref["shape"] == row["shape"]
            and ref["orientation"] == row["orientation"]
            and np.allclose(ref["zooms"], row["zooms"], rtol=0, atol=0.00051),
            f"Frozen grid changed for {r.prefix}",
        )
        for echo in range(1, 5):
            name = prefix + f"_echo-{echo}_"
            for suffix, length in (
                ("part-mag_bold", row["shape"][3]),
                ("part-phase_bold", row["phase_frames"]),
            ):
                item = headers[name + suffix + ".nii.gz"]
                require(
                    item["shape"] == [*row["shape"][:3], length]
                    and np.allclose(item["affine"], ref["affine"], rtol=0, atol=1e-4),
                    f"Frozen frame count or grid changed for {name + suffix}",
                )
            for suffix in ("sbref", "part-mag_sbref"):
                item = headers.get(name + suffix + ".nii.gz")
                if item:
                    require(
                        item["shape"][:3] == row["shape"][:3]
                        and np.allclose(item["affine"], ref["affine"], rtol=0, atol=1e-4),
                        f"SBRef grid changed for {r.prefix}",
                    )
    for path, hdr in headers.items():
        if path.endswith("_T1w.nii.gz"):
            require(len(hdr["shape"]) == 3 and min(hdr["zooms"]) > 0, f"Invalid T1w {path}")
    save(base / "headers.json", headers)
    print(f"Verified {len(headers)} image headers across {len(inventory)} runs. Audit saved in {base}")


def check_run(src, r):
    """Check all four echo pairs in native space before admitting a run to the common set."""
    md = ds.metadata_for(src, r)
    ds.validate_sidecars(r, {k: ds.b0_metadata(v, r, k[1]) for k, v in md.items()})
    stem = src / r.folder / r.prefix
    ref = describe(nib.load(str(stem) + "_echo-1_part-mag_bold.nii.gz").header)
    require(len(ref["shape"]) == 4 and ref["shape"][-1] > 30, "invalid time series length")
    for echo in range(1, 5):
        for part in ["mag", "phase"]:
            img = nib.load(str(stem) + f"_echo-{echo}_part-{part}_bold.nii.gz")
            require(
                list(img.shape) == ref["shape"]
                and np.allclose(img.affine, ref["affine"], rtol=0, atol=1e-4),
                "magnitude/phase grid or frame mismatch",
            )
            if part == "phase":
                first = np.asarray(img.dataobj[..., 0], dtype=float)
                require(np.isfinite(first).all() and np.ptp(first) > 0, "invalid scaled phase")
                if md[echo, part]["Units"] == "rad":
                    require(np.ptp(first) <= 2 * np.pi + 0.1, "phase range exceeds radians")
        for sbref in stem.parent.glob(stem.name + f"_echo-{echo}_*sbref.nii.gz"):
            img = nib.load(sbref)
            require(
                list(img.shape[:3]) == ref["shape"][:3]
                and np.allclose(img.affine, ref["affine"], rtol=0, atol=1e-4),
                "SBRef and magnitude grids disagree",
            )
    return ref


def acquire_inputs(exp, job, person, view, local, log, call):
    anatomy = job.kind == "t1"
    source = exp.src
    prior = Path(exp.c["cohort"]["pilot_root"]) / "bids_source" / exp.c["dataset"]["commit"]
    entries = {
        k: v
        for k, v in exp.records.items()
        if (not k.startswith("sub-") or k.startswith(f"sub-{job.sub}/"))
        and (
            not anatomy
            or "/anat/" in k
            or k.endswith("_scans.tsv")
            or k in {"dataset_description.json", "README", "scans.json"}
        )
    }
    failures = {}
    images = sum(k.endswith(".nii.gz") for k in entries)
    count = 0
    with log.open("a", buffering=1) as out:

        def progress(line):
            print(line, file=out)

        def fetch(k):
            target = source / k
            old = prior / k
            # Dataset-level files may be requested by all four participants.
            with exp.download_slots, exp.file_locks[hash(k) % len(exp.file_locks)]:
                if not target.exists() and not old.is_symlink() and ds.valid_payload(old, entries[k]):
                    target.parent.mkdir(exist_ok=True, parents=True)
                    if (
                        not old.stat().st_mode & 0o222
                        and old.stat().st_dev == target.parent.stat().st_dev
                    ):
                        link_input(old, target)
                        return
                    ds.fetch_one(source, entries[k], [prior], k, exp.cat, progress)
                    return
                ds.fetch_one(source, entries[k], exp.c["paths"]["sources"], k, exp.cat, progress)

        def attempt(k):
            try:
                fetch(k)
            except (OSError, ValueError, RuntimeError) as exc:
                return k, str(exc)
            return k, None

        # Interleave participants, with a separate semaphore bounding the total.
        with ThreadPoolExecutor(max_workers=exp.c["resources"]["downloads"]) as pool:
            for k, error in pool.map(attempt, entries):
                if error:
                    progress(f"{k} failed: {error}")
                    failures[k] = error
                elif k.endswith(".nii.gz"):
                    count += 1
                    if count == images or count % 25 == 0:
                        print(f"{job.name} verified {count}/{images} images", flush=True)
    save(local / "acquisition-errors.json", failures)
    essential = [k for k in failures if "/func/" not in k]
    require(not essential, f"Failed required source {essential[:1]}. Inspect {log}")
    if anatomy:
        for key in entries:
            if key.endswith("_T1w.nii.gz"):
                hdr = describe(nib.load(source / key).header)
                require(len(hdr["shape"]) == 3 and min(hdr["zooms"]) > 0, f"Invalid T1w {key}")
    kept, skipped = [], {}
    if not anatomy:
        zooms = None
        for r in runs(person):
            if any(Path(k).name.startswith(r.prefix + "_") for k in failures):
                skipped[r.prefix] = "source acquisition failed after retries"
                continue
            try:
                hdr = check_run(source, r)
                if zooms is None:
                    zooms = hdr["zooms"]
                require(
                    np.allclose(zooms, hdr["zooms"], atol=0.001, rtol=0),
                    "incompatible subject template voxel sizes",
                )
            except (OSError, ValueError, KeyError, nib.filebasedimages.ImageFileError) as exc:
                with log.open("a") as stream:
                    print(f"{r.prefix} failed validation: {exc}", file=stream)
                skipped[r.prefix] = (
                    str(exc)
                    if isinstance(exc, ValueError)
                    and "/" not in str(exc).replace("magnitude/phase", "")
                    else "source validation failed, see the private acquisition log"
                )
                continue
            kept.append(r)
        save(local / "omissions.json", skipped)
        require(
            sum(r.ses not in holdouts(person) for r in kept) >= 2
            and any(r.ses in holdouts(person) for r in kept),
            f"Insufficient training or evaluation inputs for {job.sub}. Inspect {local}/omissions.json",
        )
    ds.stage_view(source, view, entries, person, kept, holdouts(person))
    audit = exp.validate_view(view, person, kept, "dynamic", local, call)
    paths = [*view.rglob("*"), *audit, local / "acquisition-errors.json"]
    smoke = None
    if not anatomy:
        smoke = view.with_name(view.name + "-smoke")
        ds.stage_view(source, smoke, entries, person, kept[:1], holdouts(person))
        paths.extend([*smoke.rglob("*"), local / "omissions.json"])
    paths.extend(source / k for k in entries if k not in failures)
    product = dict(
        view=str(view),
        smoke=str(smoke) if smoke else None,
        runs=[r.prefix for r in kept],
        omitted=skipped,
        unavailable_files=len(failures),
        verified_images=count,
    )
    return product, [p for p in paths if p.is_file()]


# Only this audited legacy configuration lacks its own config.json receipt.
PILOT_REVISION = "a1ca35d5caca34fe703016acb630fc21734fe9bd"
PILOT_SIGNATURE = "4c8dd5cdf5e8ebb9"


def pilot_candidates(exp, sub, runlist, view, log):
    """Import only verified per-run inputs. Template, alignment and resampling are always local."""
    pilot = read(ROOT / "config/pilot.json")
    if sub not in {p["subject"] for p in pilot["participants"]}:
        return []
    root = Path(exp.c["cohort"]["pilot_root"])
    base = root / ".nosc" / PILOT_SIGNATURE
    if not (base / "software.json").is_file() or not (base / "files.json").is_file():
        return []
    old = read(base / "software.json")
    keys = ("dataset", "random_seed", "sbref", "registration")
    if (
        old.get("workflow_commit") != PILOT_REVISION
        or old.get("analysis_signature") != PILOT_SIGNATURE
        or any(exp.c.get(k) != pilot.get(k) for k in keys)
        or exp.c["resources"]["omp"] != pilot["resources"]["omp"]
        or execution_token("compatibility", old) != execution_token("compatibility", exp.software)
    ):
        return []
    inputs = read(base / "files.json")
    states = verified_states(base, graph(pilot), execution_token(PILOT_SIGNATURE, old))
    accepted = {}
    for name, state in states.items():
        if state["status"] != "completed" or not name.startswith(sub + "."):
            continue
        donor = state["product"]
        if not donor.get("runs") or donor.get("reference") == "static-first":
            continue
        receipts = [Path(k) for k in state["files"] if Path(k).name == "verified.json"]
        if len(receipts) != 1 or read(receipts[0]) != donor:
            continue
        for r in runlist:
            if r.prefix in accepted or r.prefix not in donor["runs"]:
                continue
            required = [k for k in exp.records if Path(k).name.startswith(r.prefix + "_")]
            required.extend([f"task-{r.task}_bold.json", "dataset_description.json"])
            if not all(
                k in inputs and inputs[k]["sha256"] == exp.records[k]["sha256"] for k in required
            ):
                continue
            row = donor["runs"][r.prefix]
            try:
                raw = view / r.folder / (r.prefix + "_echo-1_part-mag_bold.nii.gz")
                path = receipts[0].parent / "observed"
                roles = {**hmc_products(path, r), **field_products(path, r, raw)}
                n = nib.load(raw).shape[3]
                require(row["n_frames"] == n == len(itk_matrices(roles["motion"])), "motion count")
                require(
                    all(str(f) == row[k] and str(f) in state["files"] for k, f in roles.items()),
                    "unverified path",
                )
                accepted[r.prefix] = {k: str(f) for k, f in roles.items()}
            except (OSError, ValueError, KeyError, nib.filebasedimages.ImageFileError) as exc:
                print(f"Skipped incompatible pilot cache for {r.prefix}: {exc}", file=log)
    if not accepted:
        return []
    print(f"Verified {len(accepted)} pilot HMC and MEDIC records", file=log)
    return [
        dict(
            condition="pilot",
            reference="mean-field",
            coreg="run",
            level="minimal",
            out=str(base),
            runs=accepted,
        )
    ]
