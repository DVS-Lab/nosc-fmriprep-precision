"""Score identical measurements under different physical registration transforms."""

from __future__ import annotations
from dataclasses import dataclass
from functools import lru_cache

import nibabel as nb
import numpy as np
from scipy import ndimage as ndi

from analysis.sharedreward.reliability import _image, _mask
from analysis.transfer import inputs, jobs, report
from noscflow.config import require
from noscflow.metrics import (
    anatomy_grid,
    displacement_mm,
    finite_corr,
    load_on,
    pull_chain,
    spatial,
)
from . import sources
from .tables import observe


@dataclass
class Image:
    values: np.ndarray
    support: np.ndarray
    frame: str
    signal: str


@dataclass
class Anatomy:
    grid: tuple
    brain: np.ndarray
    boundary: np.ndarray
    regions: dict


@lru_cache(maxsize=4)
def target(sub):
    state = sources.context().cohort[sub + ".anatomy"]
    require(state["status"] == "completed", "Anatomy unavailable for " + sub)
    grid, brain, boundary, _ = anatomy_grid(state["product"]["anatomy"])
    return Anatomy(grid, brain, boundary, {"brain": brain})


def projected(row, names, anatomy):
    def image(role):
        img = _image(row[role], role)
        require(
            img.shape == anatomy.grid[0]
            and np.allclose(img.affine, anatomy.grid[1], rtol=0, atol=1e-4),
            "Wrong projection grid",
        )
        return img

    require(np.array_equal(_mask(image("anatomical_mask")), anatomy.brain), "Wrong T1w mask")
    support = _mask(image("mask")) & anatomy.brain
    result = {}
    for key in names:
        data = image(key).get_fdata(dtype=np.float32)
        require(np.isfinite(data[support]).all(), "Nonfinite projected " + key)
        result[key] = Image(data, support, row["frame_key"], row["signal_key"])
    return result


def load_run(base, prefix, model, anatomy, issues):
    task = report.RUN.fullmatch(prefix)[3]
    names = ("mean",) if model == "mean" else jobs.l1.COPES[task]
    output = {name: {} for name in names}
    status = sources.inspect_fit(base, jobs.Task(prefix, model, task, True))
    errors = status["errors"] + status["missing"]
    for row in status["records"]:
        try:
            require(row["prefix"] == prefix, "Incorrect projection run")
            for name, img in projected(row, names, anatomy).items():
                output[name][row["condition"]] = img
        except (*sources.CATCH, nb.filebasedimages.ImageFileError) as exc:
            errors.append(str(exc))
    missing = sorted(set(report.CONDITIONS) - set(output[names[0]]))
    if missing:
        issues.append([prefix, model, "missing " + "".join(missing), *errors])
    return output


def difference(a, b):
    return None if a is None or b is None else a - b


def correlation(a, b, mask):
    if mask is None or mask.sum() < 3:
        return None
    return finite_corr(a.values[mask].astype(float), b.values[mask].astype(float))


def smoothness(data, mask, mm=3):
    """Apparent Gaussian-equivalent kernel width from lag-one correlation.

    Estimate within the specified support. No padded voxels or smoothing of the
    maps enter the calculation. Biological structure contributes to this metric.
    """
    correlations = []
    for axis in range(3):
        values = np.moveaxis(data, axis, 0)
        valid = np.moveaxis(mask, axis, 0)
        both = valid[1:] & valid[:-1]
        r = finite_corr(values[1:][both], values[:-1][both])
        if r is None:
            return None
        correlations.append(r)
    rho = np.mean(correlations)
    if 0 < rho < 1:
        return float(mm * np.sqrt(-2 * np.log(2) / np.log(rho)))
    return None


def gradient_rank(image, common, brain, boundary):
    """Normalize smoothing by support to avoid creating artificial dropout edges."""
    result = boundary_scores(image, common, brain, boundary)
    return float(result[1].mean()) if result is not None else None


def boundary_scores(image, common, brain, boundary):
    """Use one brain-wide percentile scale even when considering a local boundary."""
    points = ndi.binary_erosion(common)
    domain = points & ndi.binary_erosion(brain)
    edges = points & boundary
    if not domain.any() or not edges.any():
        return None
    weights = ndi.gaussian_filter(common.astype("f4"), 0.65)
    blurred = ndi.gaussian_filter(np.where(common, image, 0).astype("f4"), 0.65)
    normalized = np.divide(blurred, weights, out=np.zeros_like(blurred), where=weights > 0)
    gradient = np.sqrt(sum(part**2 for part in np.gradient(normalized)))
    reference = np.sort(gradient[domain])
    if not np.ptp(reference):
        return None
    scores = np.searchsorted(reference, gradient[edges], side="right")
    return edges, scores / reference.size


def common_support(images, labels):
    if not all(k in images for k in labels):
        return None
    require(
        len({images[k].frame for k in labels}) == 1, "Native images differ between registrations"
    )
    return np.logical_and.reduce([images[k].support for k in labels])


def absolute_and_paired(rows, prefix, analysis, model, name, region, values, labels, contrasts):
    for metric, scores in values.items():
        for cond in labels:
            observe(rows, prefix, analysis, model, name, region, metric, cond, scores.get(cond))
        for label in contrasts:
            a, b = (scores.get(c) for c in label.split("-"))
            observe(
                rows,
                prefix,
                analysis,
                model,
                name,
                region,
                metric,
                label,
                difference(a, b),
                lhs=a,
                rhs=b,
            )


def alignment(rows, prefix, images, anat, registrations):
    """Use each projected mean and its mask. The reference scores are a separate control."""
    labels, contrasts = report.CONDITIONS, report.CONTRASTS
    brain, boundary = anat.brain, anat.boundary
    common = common_support(images, labels)
    score = {
        k: {}
        for k in (
            "boundary_rank",
            "boundary_coverage",
            "brain_coverage",
            "matched_boundary_coverage",
            "matched_brain_coverage",
            "distance_to_A_mm",
            "reference_rank",
            "reference_coverage",
            "matched_reference_rank",
            "matched_mean_rank",
        )
    }
    pulls = {c: pull_chain(reg["chain"]) for c, reg in registrations.items()}
    references = {}
    ranks = {}
    all_support = common.copy() if common is not None else None
    for c, img in images.items():
        mask = img.support
        score["brain_coverage"][c] = float(mask[brain].mean())
        score["boundary_coverage"][c] = float(ndi.binary_erosion(mask)[boundary].mean())
        if common is not None:
            score["matched_boundary_coverage"][c] = float(
                ndi.binary_erosion(common)[boundary].mean()
            )
            score["matched_brain_coverage"][c] = float(common[brain].mean())
            ranks[c] = boundary_scores(img.values, common, brain, boundary)
            if ranks[c] is not None:
                score["boundary_rank"][c] = float(ranks[c][1].mean())
        if c in pulls and "A" in pulls:
            score["distance_to_A_mm"][c] = displacement_mm(
                pulls[c], pulls["A"], brain, anat.grid[1]
            )
        if c in pulls and "mask" in registrations[c]:
            ref = load_on(registrations[c]["ref"], anat.grid, pulls[c])
            refmask = load_on(registrations[c]["mask"], anat.grid, pulls[c], 0) > 0
            original = spatial(ref, refmask, brain, boundary)
            score["reference_rank"][c] = original["boundary_rank"]
            score["reference_coverage"][c] = original["coverage"]
            references[c] = ref
            if all_support is not None:
                all_support &= refmask & np.isfinite(ref)
    # Make a second comparison with exactly the same ranking rule and mask
    # for the six original reference images and the six projected means.
    if all_support is not None and len(references) == len(labels):
        for c, ref in references.items():
            score["matched_reference_rank"][c] = gradient_rank(ref, all_support, brain, boundary)
            score["matched_mean_rank"][c] = gradient_rank(
                images[c].values, all_support, brain, boundary
            )
    absolute_and_paired(
        rows, prefix, "alignment", "mean", "mean", "brain", score, labels, contrasts
    )
    for name, region in anat.regions.items():
        if name == "brain":
            continue
        local = {k: {} for k in ("boundary_rank", "boundary_coverage", "matched_boundary_coverage")}
        anatomical = region & boundary
        for c, img in images.items():
            if not anatomical.any():
                continue
            local["boundary_coverage"][c] = float(
                ndi.binary_erosion(img.support)[anatomical].mean()
            )
            if common is not None:
                local["matched_boundary_coverage"][c] = float(
                    ndi.binary_erosion(common)[anatomical].mean()
                )
            if ranks.get(c) is not None:
                edges, values = ranks[c]
                selected = region[edges]
                if selected.sum() >= 3:
                    local["boundary_rank"][c] = float(values[selected].mean())
        absolute_and_paired(
            rows, prefix, "alignment", "mean", "mean", name, local, labels, contrasts
        )
    for label in contrasts:
        a, b = label.split("-")
        for name, region in anat.regions.items():
            value = (
                displacement_mm(pulls[a], pulls[b], region, anat.grid[1])
                if a in pulls and b in pulls and region.any()
                else None
            )
            observe(rows, prefix, "alignment", "mean", "mean", name, "between_rms_mm", label, value)


def audited_registrations(prefix, images):
    ctx = sources.context()
    result = {}
    for c in images:
        reg = inputs.registration(ctx, prefix, c)
        state = ctx.spatial[ctx.selected[prefix].sub + ".minimal-" + c]
        mask = state["product"]["runs"][prefix]["mask"]
        require(mask in state["files"], "Missing stamped reference mask")
        result[c] = dict(reg, mask=mask)
    return result


def map_stats(rows, prefix, measure, model, images, regions):
    common = common_support(images, report.CONDITIONS)
    for region, anatomical in regions.items():
        score = {"coverage": {}, "matched_coverage": {}}
        if region == "brain":
            score["apparent_fwhm_mm"] = {}
        if measure != "mean":
            score.update(mean_effect={}, mean_abs_effect={})
        else:
            score["relative_signal"] = {}
        for c, img in images.items():
            score["coverage"][c] = float(img.support[anatomical].mean())
            if common is None:
                continue
            valid = anatomical & common
            score["matched_coverage"][c] = float(common[anatomical].mean())
            if valid.sum() < 3:
                continue
            data = img.values[valid].astype(float)
            if region == "brain":
                score["apparent_fwhm_mm"][c] = smoothness(img.values, valid)
            if measure != "mean":
                score["mean_effect"][c] = float(data.mean())
                score["mean_abs_effect"][c] = float(np.abs(data).mean())
            else:
                denominator = np.median(img.values[common])
                if denominator > 0:
                    score["relative_signal"][c] = float(np.median(data) / denominator)
        absolute_and_paired(
            rows, prefix, "maps", model, measure, region, score, report.CONDITIONS, report.CONTRASTS
        )


def repeatability(
    rows,
    prefix,
    other,
    measure,
    model,
    held,
    train,
    regions,
    labels=report.CONDITIONS,
    contrasts=report.CONTRASTS,
    analysis="repeatability",
):
    """Single-condition r uses both maps. Each delta recomputes r on four-map support."""
    for label in (*labels, *contrasts):
        keys = label.split("-")
        masks = [common_support(group, keys) for group in (held, train)]
        for region, anatomical in regions.items():
            lhs = rhs = value = n = None
            if all(m is not None for m in masks):
                valid = anatomical & masks[0] & masks[1]
                n = int(valid.sum())
                lhs = correlation(held[keys[0]], train[keys[0]], valid)
                if len(keys) == 2:
                    rhs = correlation(held[keys[1]], train[keys[1]], valid)
                    value = difference(lhs, rhs)
                else:
                    value = lhs
            observe(
                rows,
                prefix,
                analysis,
                model,
                measure,
                region,
                "r",
                label,
                value,
                other=other,
                lhs=lhs,
                rhs=rhs,
                voxels=n,
            )
            observe(
                rows,
                prefix,
                analysis,
                model,
                measure,
                region,
                "pair_coverage",
                label,
                n / int(anatomical.sum()) if n is not None else None,
                other=other,
                voxels=n,
            )


def nuisance(rows, prefix, other, measure, base, added, regions):
    """Hold registrations fixed, then check interactions on all eight maps."""
    for label in (*report.CONDITIONS, *report.CONTRASTS):
        keys = label.split("-")
        cells = [(visit, cond) for visit in range(2) for cond in keys]
        available = all(c in group[i] for i, c in cells for group in (base, added))
        if available:
            require(
                all(base[i][c].signal == added[i][c].signal for i, c in cells),
                "Nuisance fits have different signals or registrations",
            )
            support = np.logical_and.reduce(
                [group[i][c].support for i, c in cells for group in (base, added)]
            )
        for region, anatomical in regions.items():
            x = y = n = None
            if available:
                mask = support & anatomical
                n = int(mask.sum())

                def effect(group):
                    scores = [correlation(group[0][k], group[1][k], mask) for k in keys]
                    return scores[0] if len(scores) == 1 else difference(*scores)

                x, y = effect(added), effect(base)
            metric = "delta_r" if len(keys) == 1 else "interaction_r"
            observe(
                rows,
                prefix,
                "nuisance",
                "added",
                measure,
                region,
                metric,
                label,
                difference(x, y),
                other=other,
                lhs=x,
                rhs=y,
                voxels=n,
            )


def run_pairs(base, rows, issues):
    for i, (prefix, other) in enumerate(report.planned_pairs(), 1):
        anat = target(report.RUN.fullmatch(prefix)[1])
        primary = None
        for model in ("mean", "primary", "sensitivity"):
            if model != "mean" and "_task-rest_" in prefix:
                continue
            held, train = [load_run(base, key, model, anat, issues) for key in (prefix, other)]
            if model == "mean":
                images = held["mean"]
                alignment(rows, prefix, images, anat, audited_registrations(prefix, images))
            if model == "primary":
                primary = held, train
            for measure, images in held.items():
                map_stats(rows, prefix, measure, model, images, anat.regions)
                repeatability(
                    rows, prefix, other, measure, model, images, train[measure], anat.regions
                )
                if model == "sensitivity":
                    nuisance(
                        rows,
                        prefix,
                        other,
                        measure,
                        (primary[0][measure], primary[1][measure]),
                        (images, train[measure]),
                        anat.regions,
                    )
        if i % 8 == 0:
            print(f"Measured {i}/56 held-out runs and their matched visits", flush=True)
