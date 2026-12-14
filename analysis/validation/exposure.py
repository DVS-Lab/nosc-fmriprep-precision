"""Exploratory within-participant associations on frozen evaluation visits."""

from __future__ import annotations

from collections import defaultdict
from statistics import median
from pathlib import Path

import nibabel as nb
import numpy as np
from scipy import ndimage as ndi
from scipy.stats import rankdata

from analysis.transfer import inputs, report
from noscflow.config import read, require
from noscflow.derivatives import sidecar
from noscflow.metrics import (
    displacement_mm,
    fd_series,
    finite_corr,
    itk_matrices,
    keep_frames,
    pull_chain,
)
from . import maps, sources, tables

PREDICTORS = (
    "mean_fd_mm",
    "max_fd_mm",
    "frac_fd_gt_0p5",
    "pose_rms_mm",
    "global_sd_hz",
    "local_rms_hz",
)


def field_summary(samples):
    """Time by fixed voxels. Decompose temporal variance into two orthogonal terms."""
    require(
        samples.shape[0] > 2 and samples.shape[1] > 2 and np.isfinite(samples).all(),
        "Insufficient valid field measurements",
    )
    global_series = samples.mean(axis=1, dtype=float)
    global_var = float(np.var(global_series, ddof=1))
    total_var = float(samples.var(axis=0, ddof=1, dtype=float).mean())
    return dict(
        global_sd_hz=float(np.sqrt(global_var)),
        local_rms_hz=float(np.sqrt(max(0, total_var - global_var))),
        field_voxels=int(samples.shape[1]),
        field_frames=int(samples.shape[0]),
    )


def sample_fields(image, matrices, points, keep):
    """Motion-align the original time-varying field in physical units, masking out-of-FOV."""
    require(
        image.ndim == 4 and image.shape[-1] == len(keep) == len(matrices),
        "Dynamic field frame mismatch",
    )
    fields = image.get_fdata(dtype=np.float32, caching="unchanged")
    sampled = np.empty((int(keep.sum()), len(points)), dtype="f4")
    inv = np.linalg.inv(image.affine)
    for row, frame in enumerate(np.flatnonzero(keep)):
        coords = nb.affines.apply_affine(inv @ matrices[frame], points)
        sampled[row] = ndi.map_coordinates(
            fields[..., frame], coords.T, order=1, mode="constant", cval=np.nan, prefilter=False
        )
    return sampled


def motion(prefix):
    ctx = sources.context()
    data = inputs.resolve(ctx, prefix)
    reg = inputs.registration(ctx, prefix, "A")
    pull = pull_chain(reg["chain"])
    transforms = itk_matrices(data["motion"])
    keep = keep_frames(data["confounds"], data["n_frames"])
    require(len(transforms) == len(keep), "Invalid motion count")
    fd = fd_series(transforms, data["hmc_ref"])[1:]
    require(len(fd) > 0 and np.isfinite(fd).all(), "Invalid motion history")
    result = dict(
        mean_fd_mm=float(fd.mean()),
        max_fd_mm=float(fd.max()),
        frac_fd_gt_0p5=float((fd > 0.5).mean()),
        transitions=len(fd),
    )
    # Mean location of a fixed head point in scanner RAS, over retained frames.
    # Run-relative HMC translations alone have unrelated origins across runs.
    pose = transforms[keep].mean(axis=0) @ pull
    return result, data, transforms @ pull, keep, pose


def pair_exposures(base, prefix, other, issues):
    anat = maps.target(report.RUN.fullmatch(prefix)[1])
    items = [motion(k) for k in (prefix, other)]
    a, b = [item[0] for item in items]
    # The field support is held fixed across both visits and every retained frame.
    try:
        support = anat.brain.copy()
        for name in (prefix, other):
            mean = maps.load_run(base, name, "mean", anat, issues)["mean"]["A"]
            support &= mean.support
        support = ndi.binary_erosion(support)
        points = nb.affines.apply_affine(anat.grid[1], np.argwhere(support))
        samples = []
        for _, data, transforms, keep, _ in items:
            require(read(sidecar(Path(data["field"])))["Units"] == "Hz", "Field not in Hz")
            samples.append(sample_fields(nb.load(data["field"]), transforms, points, keep))
        common = np.logical_and.reduce(
            [np.isfinite(s).all(axis=0) & np.any(s != 0, axis=0) for s in samples]
        )
        require(common.sum() > 2, "No shared field support")
        for item, s in zip(items, samples):
            item[0].update(
                field_summary(s[:, common]),
                field_brain_fraction=float(common.sum() / anat.brain.sum()),
            )
    except (*sources.CATCH, nb.filebasedimages.ImageFileError) as exc:
        issues.append([prefix, "field", str(exc)])
        for item in items:
            item[0].update(
                global_sd_hz=None,
                local_rms_hz=None,
                field_voxels=0,
                field_frames=0,
                field_brain_fraction=0,
            )
    pair = {
        k: float(np.mean([a[k], b[k]])) if a[k] is not None and b[k] is not None else None
        for k in ("mean_fd_mm", "global_sd_hz", "local_rms_hz")
    }
    pair["max_fd_mm"] = max(a["max_fd_mm"], b["max_fd_mm"])
    pair["frac_fd_gt_0p5"] = float(
        np.average(
            [a["frac_fd_gt_0p5"], b["frac_fd_gt_0p5"]], weights=[a["transitions"], b["transitions"]]
        )
    )
    pair["pose_rms_mm"] = displacement_mm(items[0][-1], items[1][-1], anat.brain, anat.grid[1])
    return a, b, pair


def associations(rows, exposures):
    """One slope and rank correlation per person, after aggregation within visits."""
    grouped = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for row in rows:
        spatial = row["analysis"] == "alignment" and row["metric"] in (
            "boundary_rank",
            "brain_coverage",
            "boundary_coverage",
            "between_rms_mm",
        )
        paired = (
            row["analysis"] == "repeatability"
            and row["metric"] == "r"
            and row["model"] != "sensitivity"
        )
        if not (paired or spatial) or row["region"] != "brain" or "-" not in row["comparison"]:
            continue
        for predictor in PREDICTORS:
            key = (row["analysis"], row["measure"], row["metric"], row["comparison"], predictor)
            visits = grouped[key][row["participant"]]
            exposure = exposures.get(row["evaluation"])
            if exposure:
                held, pair = exposure
                x = (pair if paired or predictor == "pose_rms_mm" else held).get(predictor)
                if x is not None and row["value"] is not None:
                    visits[row["session"]].append((x, row["value"]))
    output = []
    for keys, subjects in sorted(grouped.items()):
        identity = dict(zip(("analysis", "measure", "metric", "comparison", "predictor"), keys))
        results = []
        for sub, visits in sorted(subjects.items()):
            medians = [np.median(v, axis=0) for v in visits.values()]
            rho = slope = None
            if len(medians) >= 3:
                x, y = np.asarray(medians).T
                if np.ptp(x) > 1e-10:
                    centered = x - x.mean()
                    slope = float(centered @ (y - y.mean()) / (centered @ centered))
                    rho = finite_corr(rankdata(x), rankdata(y))
            results.append(
                dict(
                    **identity,
                    participant=sub,
                    visits=len(medians),
                    people_slope=int(slope is not None),
                    people_rho=int(rho is not None),
                    slope=slope,
                    rho=rho,
                )
            )
        output.extend(results)
        slopes = [r["slope"] for r in results if r["slope"] is not None]
        rhos = [r["rho"] for r in results if r["rho"] is not None]
        output.append(
            dict(
                **identity,
                participant="pooled",
                visits=sum(r["visits"] for r in results),
                people_slope=len(slopes),
                people_rho=len(rhos),
                slope=median(slopes) if slopes else None,
                rho=median(rhos) if rhos else None,
            )
        )
    return output


def analyze(base, out, rows, issues):
    exposures = {}
    records = []
    for n, (prefix, other) in enumerate(report.planned_pairs(), 1):
        try:
            a, b, pair = pair_exposures(base, prefix, other, issues)
            exposures[prefix] = (a, pair)
            row = dict(evaluation=prefix, training=other, **pair)
            row.update({"held_" + k: v for k, v in a.items()})
            row.update({"training_" + k: v for k, v in b.items()})
            records.append(row)
        except (*sources.CATCH, nb.filebasedimages.ImageFileError) as exc:
            issues.append([prefix, "motion", str(exc)])
        if n % 8 == 0:
            print(f"Examined motion and field variation for {n}/56 pairs")
    tables.write(out / "exposures.tsv", records)
    slopes = associations(rows, exposures)
    tables.write(out / "associations.tsv", slopes)
    return slopes
