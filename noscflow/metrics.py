"""Fixed-grid spatial and temporal QC. ITK matrices map fixed physical points to moving points."""

from __future__ import annotations

import csv
import hashlib
import re
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial.transform import Rotation

from .config import require
from .derivatives import entities


def itk_matrices(path):
    content = Path(path).read_text()
    result = []
    flip = np.diag([-1.0, -1.0, 1.0, 1.0])
    for block in re.split(r"(?m)^#Transform\s+\d+", content):
        if "Parameters:" not in block:
            continue
        kind = re.search(r"(?m)^Transform:\s*(\S+)", block)
        require(
            kind and kind[1].startswith(("AffineTransform_", "MatrixOffsetTransformBase_")),
            f"Unsupported ITK transform type in {path}",
        )

        def values(key):
            line = re.search(r"(?m)^" + key + r":\s*(.*)$", block)
            require(line, f"Missing {key} in {path}")
            return np.fromstring(line[1], sep=" ")

        p, center = values("Parameters"), values("FixedParameters")
        require(
            p.shape == (12,) and center.shape == (3,) and np.isfinite(p).all(),
            f"Invalid affine in {path}",
        )
        mat = np.eye(4)
        mat[:3, :3] = p[:9].reshape(3, 3)
        mat[:3, 3] = p[9:] + center - mat[:3, :3] @ center
        result.append(flip @ mat @ flip)
    require(result, f"No ITK affine in {path}")
    return np.stack(result)


def pull_chain(paths):
    matrix = np.eye(4)
    for path in paths:  # run <- subject <- T1w, from left to right
        transforms = itk_matrices(path)
        require(len(transforms) == 1, f"Expected one coregistration affine: {path}")
        matrix = matrix @ transforms[0]
    return matrix


def resample(data, source, grid, pull=None, order=1):
    shape, target = grid
    voxel_map = np.linalg.inv(source) @ (np.eye(4) if pull is None else pull) @ target
    return ndi.affine_transform(
        np.asarray(data, dtype=np.float32),
        voxel_map[:3, :3],
        voxel_map[:3, 3],
        output_shape=shape,
        order=order,
        prefilter=False,
        mode="constant",
        cval=0,
    )


def load_on(path, grid, pull=None, order=1):
    im = nib.load(path)
    require(len(im.shape) == 3, f"Expected 3D image {path}")
    return resample(im.dataobj, im.affine, grid, pull, order)


def anatomy_grid(products, mm=3.0):
    t1 = nib.as_closest_canonical(nib.load(products["t1"]))
    shape = tuple(np.ceil(np.asarray(t1.shape) * nib.affines.voxel_sizes(t1.affine) / mm).astype(int))
    grid = (shape, nib.affines.rescale_affine(t1.affine, t1.shape, (mm,) * 3, shape))
    mask = load_on(products["mask"], grid, order=0) > 0
    if "parc" in products:
        aparc = load_on(products["parc"], grid, order=0).astype(int)
        gray = ((aparc >= 1000) & (aparc < 1036)) | ((aparc >= 2000) & (aparc < 2036))
        wm = np.isin(aparc, [2, 41])
        roi = np.isin(aparc, [1012, 1014, 2012, 2014, 1007, 1009, 2007, 2009]) & mask
        require(roi.any(), "Missing prespecified aparc ROI")
    else:
        dseg = load_on(products["dseg"], grid, order=0)
        gray, wm = dseg == 1, dseg == 2
        roi = None
    boundary = gray & ndi.binary_dilation(wm) & ndi.binary_erosion(mask)
    require(boundary.any(), "Missing gray–white boundary on the common T1w grid")
    return grid, mask, boundary, roi


def fd_series(motion, ref_path):
    im = nib.load(ref_path)
    center = nib.affines.apply_affine(im.affine, (np.array(im.shape[:3]) - 1) / 2)
    matrices = motion if isinstance(motion, np.ndarray) else itk_matrices(motion)
    pos = matrices[:, :3, :3] @ center + matrices[:, :3, 3]
    rotations = Rotation.from_matrix(matrices[:, :3, :3])
    delta = (rotations[1:] * rotations[:-1].inv()).as_euler("xyz")
    fd = np.abs(np.diff(pos, axis=0)).sum(axis=1) + 50 * np.abs(delta).sum(axis=1)
    return np.r_[np.nan, fd]


def finite_corr(x, y):
    x, y = np.asarray(x), np.asarray(y)
    if x.size < 3 or np.std(x) <= 1e-10 or np.std(y) <= 1e-10:
        return None
    return float(np.corrcoef(x, y)[0, 1])


def spatial(ref, runmask, brain, boundary):
    support = runmask & np.isfinite(ref)
    require(brain.any() and (support & brain).any(), "Empty BOLD/anatomical overlap")
    gradient = np.sqrt(
        sum(g * g for g in np.gradient(ndi.gaussian_filter(np.where(support, ref, 0), 0.65)))
    )
    valid = ndi.binary_erosion(support)
    domain = ndi.binary_erosion(brain)
    reference = np.sort(gradient[domain & valid])
    require(reference.size and boundary.any(), "No valid intracranial edges")
    ranks = np.searchsorted(reference, gradient[boundary], side="right") / len(reference)
    return {
        "boundary_rank": float(np.mean(ranks * valid[boundary])),
        "dice": 2 * int((support & brain).sum()) / int(support.sum() + brain.sum()),
        "coverage": float(support[brain].mean()),
    }


def displacement_mm(a, b, brain, affine):
    coords = nib.affines.apply_affine(affine, np.column_stack(np.where(brain)))
    disp = nib.affines.apply_affine(a, coords) - nib.affines.apply_affine(b, coords)
    return float(np.sqrt(np.mean(np.sum(disp * disp, axis=1))))


def keep_frames(confounds, n):
    with open(confounds) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    require(len(rows) == n, "Confounds/frame count mismatch")
    columns = [k for k in rows[0] if k.startswith("non_steady_state_outlier")]
    keep = np.array([not any(float(r[k]) for k in columns) for r in rows])
    require(keep.sum() > 2, "Too few retained timepoints")
    return keep


def temporal(path, grid, pull, brain, roi, keep, fd):
    img = nib.load(path, keep_file_open=True)
    require(
        len(img.shape) == 4 and img.shape[-1] == len(fd) == len(keep),
        "Temporal frame identity mismatch",
    )
    n = 0
    mean = np.zeros(grid[0], dtype="float64")
    m2 = np.zeros_like(mean)
    prev = None
    dvs, moves = [], []
    for t in range(img.shape[3]):
        if not keep[t]:
            prev = None
            continue
        data = resample(img.dataobj[..., t], img.affine, grid, pull)
        require(np.all(np.isfinite(data[brain])), "Nonfinite temporal input in fixed brain mask")
        n += 1
        d = data - mean
        mean += d / n
        m2 += d * (data - mean)
        if prev is not None:
            dvs.append(float(np.sqrt(np.mean((data[brain] - prev[brain]) ** 2))))
            moves.append(fd[t])
        prev = data
    std = np.sqrt(np.maximum(0, m2) / (n - 1))
    valid = (std > 0) & (mean > 0)
    tsnr = np.divide(mean, std, out=np.zeros_like(mean), where=valid)
    brain_level = float(np.median(mean[brain]))
    require(brain_level > 0, "Invalid fixed-mask median signal")
    return {
        "tsnr": float(np.median(tsnr[brain])),
        "signal_sd": float(np.median(std[brain])),
        "roi_tsnr": float(np.median(tsnr[roi])) if roi is not None else None,
        "roi_coverage": float(valid[roi].mean()) if roi is not None else None,
        "roi_signal_ratio": float(np.median(mean[roi]) / brain_level) if roi is not None else None,
        "temporal_coverage": float(valid[brain].mean()),
        "fd_dvars_r": finite_corr(moves, dvs),
        "n_frames": n,
        "frame_key": hashlib.sha256(keep.tobytes()).hexdigest()[:16],
    }


def qc_stage(rec, anat, p, dest):
    from .config import holdouts, save

    grid, brain, boundary, roi = anatomy_grid(anat)
    dest.mkdir(parents=True, exist_ok=True)
    rows, motions, omitted, errors = [], [], {}, {}

    def measure(key, products):
        e = entities(Path(key + "_bold"))
        membership = rec.get("template_membership", "run-level")
        evaluation_session = e["ses"] in holdouts(p)
        info = dict(
            participant=e["sub"],
            session=e["ses"],
            task=e["task"],
            run=int(e["run"]),
            heldout=evaluation_session and membership != "all-runs descriptive",
            evaluation_session=evaluation_session,
            template_membership=membership,
            condition=rec["condition"],
        )
        pull = pull_chain(products["chain"])
        matrices = itk_matrices(products["motion"])
        fd = fd_series(matrices, products["hmc_ref"])
        require(len(fd) == products["n_frames"], "Motion/series count mismatch")
        identity = np.concatenate([matrices.ravel(), nib.load(products["hmc_ref"]).affine.ravel()])
        mh = hashlib.sha256(np.rint(identity * 1e5).astype("<i8").tobytes()).hexdigest()[:16]
        info["motion_key"] = mh
        motions.append(
            {
                **info,
                "mean_fd": float(np.mean(fd[1:])),
                "median_fd": float(np.median(fd[1:])),
                "max_fd": float(np.max(fd[1:])),
                "frac_fd_gt_0p5": float(np.mean(fd[1:] > 0.5)),
                "frac_fd_gt_1": float(np.mean(fd[1:] > 1)),
                "transitions": len(fd) - 1,
            }
        )
        if rec["level"] == "minimal":
            ref = load_on(products["ref"], grid, pull)
            mask = load_on(products["mask"], grid, pull, 0) > 0
            rows.append({**info, "series": "reference", **spatial(ref, mask, brain, boundary)})
            np.savez_compressed(dest / (key + ".npz"), ref=ref, mask=mask, pull=pull, affine=grid[1])
        else:
            keep = keep_frames(products["confounds"], len(fd))
            for name, space in [("echo2", pull), ("combined", None)]:
                if products.get(name):
                    try:
                        stats = temporal(products[name], grid, space, brain, roi, keep, fd)
                    except (ValueError, OSError, nib.filebasedimages.ImageFileError) as exc:
                        if "holdout_sessions" not in p:
                            raise
                        errors.setdefault(key, {})[name] = str(exc)
                        omitted[key] = "QC failed for " + ", ".join(errors[key])
                        continue
                    rows.append({**info, "series": name, **stats})
                elif name == "echo2":
                    omitted[key] = "echo 2 unavailable or failed verification"

    for key, products in rec["runs"].items():
        try:
            measure(key, products)
        except (ValueError, OSError, nib.filebasedimages.ImageFileError) as exc:
            if "holdout_sessions" not in p:
                raise
            errors[key] = {"run": str(exc)}
            omitted[key] = "run QC failed, see private qc-errors.json"
    save(dest / "qc-errors.json", errors)
    require(rows, f"No valid QC rows. Inspect {dest}/qc-errors.json")
    save(dest / "metrics.json", {"rows": rows, "motion": motions, "omitted": omitted})
    return [dest / "metrics.json", dest / "qc-errors.json", *sorted(dest.glob("*.npz"))]
