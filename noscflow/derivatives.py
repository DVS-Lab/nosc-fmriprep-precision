"""Resolve observed derivatives by BIDS entities and project only verified inputs for reuse."""

from __future__ import annotations

import os
from pathlib import Path

import nibabel as nib
import numpy as np

from .config import checksum, link_input, read, require, save


def entities(path):
    return dict(v.split("-", 1) for v in path.name.split("_")[:-1] if "-" in v)


def files(root, sub, datatype, ending, r=None, **filters):
    paths = []
    for path in (Path(root) / ("sub-" + sub)).glob("**/" + datatype + "/*" + ending):
        e = entities(path)
        if r and (e.get("ses") != r.ses or e.get("task") != r.task or int(e.get("run", 0)) != r.number):
            continue
        if all(e.get(k) == value for k, value in filters.items()):
            paths.append(path)
    return sorted(paths)


def one(paths, what):
    require(len(paths) == 1, f"Expected one {what}, found {len(paths)}: {[p.name for p in paths]}")
    p = paths[0]
    require(p.is_file() and p.stat().st_size > 0, f"Missing or empty {p}")
    return p


def sidecar(path):
    return path.with_name(path.name.removesuffix(".nii.gz") + ".json")


def anatomy(out, sub, surfaces=True):
    def find(ending, **kw):
        return one(
            files(out, sub, "anat", ending, space=None, **kw), f"common anatomical {ending} {kw}"
        )

    product = {
        "t1": find("_T1w.nii.gz", desc="preproc"),
        "mask": find("_mask.nii.gz", desc="brain"),
        "dseg": find("_dseg.nii.gz", desc=None),
    }
    if surfaces:
        product["parc"] = find("_dseg.nii.gz", desc="aparcaseg")
    t1 = nib.load(product["t1"])
    for p in product.values():
        im = nib.load(p)
        require(
            im.shape == t1.shape
            and len(im.shape) == 3
            and np.allclose(im.affine, t1.affine, atol=1e-4),
            f"Anatomical grids disagree: {p}",
        )
    for name in product:
        require(np.ptp(np.asanyarray(nib.load(product[name]).dataobj)) > 0, f"Empty anatomical {name}")
    labels = np.asanyarray(nib.load(product["dseg"]).dataobj)
    require(np.any(labels == 1) and np.any(labels == 2), "Missing gray or white matter in T1w dseg")
    return product


def fs_files(root, sub):
    subdir = root / ("sub-" + sub)
    expected = [
        subdir / p
        for p in (
            "scripts/recon-all.done",
            "mri/brain.mgz",
            "mri/aparc+aseg.mgz",
            "surf/lh.white",
            "surf/rh.white",
            "surf/lh.pial",
            "surf/rh.pial",
            "mri/transforms/talairach.xfm",
        )
    ]
    require(all(p.is_file() for p in expected), f"Incomplete FreeSurfer reconstruction in {subdir}")
    return expected


def find_func(out, r, ending, **filters):
    return one(files(out, r.sub, "func", ending, r, **filters), f"{r.prefix} {filters} {ending}")


def hmc_products(out, r):
    return {
        "hmc_ref": find_func(out, r, "_boldref.nii.gz", space="orig", desc="hmc"),
        "motion": find_func(out, r, "_xfm.txt", **{"from": "orig", "to": "run", "desc": "hmc"}),
    }


def field_products(out, r, raw):
    ident = r.field_id()

    def find(ending, desc):
        return one(
            files(out, r.sub, "fmap", ending, ses=r.ses, fmapid=ident, desc=desc),
            f"{r.prefix} {desc} fieldmap",
        )

    field = find("_fieldmap.nii.gz", "preproc")
    ref = find("_fieldmap.nii.gz", "magnitude")
    meta = read(sidecar(field))
    require(
        meta.get("Units") == "Hz" and meta.get("B0FieldIdentifier") == ident,
        f"Wrong units/estimator for {field}",
    )
    rawim, img = nib.load(raw), nib.load(field)
    orientation = nib.orientations.ornt_transform(
        nib.io_orientation(img.affine), nib.io_orientation(rawim.affine)
    )
    affine = img.affine @ nib.orientations.inv_ornt_aff(orientation, img.shape[:3])
    shape = tuple(np.array(img.shape[:3])[np.argsort(orientation[:, 0])])
    require(
        len(img.shape) == 4
        and shape == rawim.shape[:3]
        and img.shape[3] == rawim.shape[3]
        and np.allclose(affine, rawim.affine, atol=1e-4),
        f"Wrong 4D MEDIC grid/length for {r.prefix}",
    )
    frames = [np.asanyarray(img.dataobj[..., i]) for i in (0, img.shape[3] // 2)]
    require(
        all(np.isfinite(f).all() and np.ptp(f) > 0 for f in frames) and not np.array_equal(*frames),
        f"Nonfinite, empty or repeated MEDIC field in {r.prefix}",
    )
    return {"field": field, "field_ref": ref, "field_json": sidecar(field)}


def registration(out, r, coreg):
    ref = find_func(out, r, "_boldref.nii.gz", space="run", desc=None)
    mask = find_func(out, r, "_mask.nii.gz", space="run", desc="brain")
    if coreg == "run":
        chain = [find_func(out, r, "_xfm.txt", **{"from": "run", "to": "T1w", "desc": "coreg"})]
    else:
        level = {"ses": r.ses if coreg == "session" else None, "task": None, "run": None}
        shared = files(
            out, r.sub, "func", "_xfm.txt", **{"from": coreg, "to": "T1w", "desc": "coreg", **level}
        )
        chain = [
            find_func(out, r, "_xfm.txt", **{"from": "run", "to": coreg, "desc": "coreg"}),
            one(shared, f"{coreg}-to-T1w"),
        ]
    return ref, mask, chain


def verify_members(out, selected, holdout, coreg):
    if coreg != "subject":
        return [], "run-level"
    sub = selected[0].sub
    ref = one(
        files(out, sub, "func", "_boldref.nii.gz", space="subject", ses=None, task=None),
        "subject BOLD template",
    )
    meta = read(sidecar(ref))
    held = {holdout} if isinstance(holdout, str) else set(holdout)
    wanted = {r for r in selected if r.ses not in held}
    membership = []
    for field in ("TemplateData", "TemplateSpace"):
        got = set()
        for value in meta.get(field, []):
            e = entities(Path(value))
            matches = [
                r
                for r in selected
                if (r.sub, r.ses, r.task, r.number)
                == (e.get("sub"), e.get("ses"), e.get("task"), int(e.get("run", 0)))
            ]
            require(len(matches) == 1, f"Unrecognized {field} source {value}")
            got.add(matches[0])
        membership.append(got)
    if membership == [wanted, wanted]:
        mode = "intensity-held-out"
    elif membership == [set(selected), set(selected)]:
        mode = "all-runs descriptive"
    else:
        raise ValueError(f"Unverified template membership in TemplateData/TemplateSpace for sub-{sub}")
    return [ref, sidecar(ref)], mode


def project(cache, pairs, version):
    """pairs are (source dataset, individually resolved allowed file). Never copy a condition directory."""
    cache.mkdir(parents=True, exist_ok=True)
    save(
        cache / "dataset_description.json",
        {
            "Name": "Curated inputs",
            "DatasetType": "derivative",
            "BIDSVersion": "1.8.0",
            "GeneratedBy": [{"Name": "fMRIPrep", "Version": version}],
        },
    )
    for root, src in pairs:
        rel = src.relative_to(root)
        dst = cache / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.exists():
            require(
                os.path.samefile(src, dst) or checksum(src) == checksum(dst),
                f"Conflicting derivative paths in reuse view: {rel}",
            )
            continue
        link_input(src, dst)
        j = sidecar(src) if src.name.endswith(".nii.gz") else src.with_suffix(".json")
        if j.is_file() and j != src and not (cache / j.relative_to(root)).exists():
            link_input(j, cache / j.relative_to(root))


def reusable(record, r, static, target_id=None, level="minimal"):
    """Select from recorded output roles, accepting condition data only for its own full stage."""
    row = record.get("runs", {}).get(r.prefix, {})
    roles = ["motion", "hmc_ref"]
    if not static and record.get("reference") != "static-first":
        roles += ["field", "field_ref"]
    if (
        level == "full"
        and not static
        and target_id == record.get("condition")
        and record.get("level") == "minimal"
    ):
        roles += ["ref", "mask", "chain", "template"]
    return [
        Path(p)
        for key in roles
        for p in ([row[key]] if isinstance(row.get(key), str) else row.get(key, []))
    ]
