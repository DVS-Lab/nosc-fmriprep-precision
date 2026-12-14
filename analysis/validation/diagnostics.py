"""Paired design and native FEAT diagnostics for the six-component sensitivity model."""

from __future__ import annotations

from pathlib import Path

import nibabel as nb
import numpy as np

from analysis.sharedreward import model
from analysis.sharedreward.reliability import _image, _same_grid
from analysis.transfer import inputs, jobs, l1, report
from noscflow.config import checksum, read, require
from noscflow.engine import stamps
from noscflow.metrics import finite_corr, pull_chain, resample
from . import maps, sources, tables


def load_design(state, task):
    directory = Path(state["attempt"])
    timing = read(directory / "timing.json")
    names = l1.MID_EVS if task == "mid" else model.EVS
    columns = len(names) + len(timing["confound_columns"])
    path = directory / "model.feat"
    x = model._vest(path / "design.mat", (timing["n_frames"], columns), "NumPoints")
    c = model._vest(path / "design.con", (10 if task == "mid" else 15, columns), "NumContrasts")
    return x, c, timing["confound_columns"], names


def design_metrics(primary, sensitivity, measures):
    x, c, baseline, names = primary
    z, d, extra, terms = sensitivity
    require(names == terms and extra == [*baseline, *model.ACOMPCOR], "Unexpected nuisance terms")
    require(
        z.shape == (x.shape[0], x.shape[1] + 6)
        and np.allclose(z[:, :-6], x, atol=1e-7)
        and np.array_equal(d[:, :-6], c)
        and not d[:, -6:].any(),
        "Task, common nuisance regressors or contrasts differ",
    )
    # Partial associations remove the original nuisance block and intercept from
    # each event and component. Empty missed-trial regressors remain unavailable.
    original = np.column_stack((np.ones(len(x)), x[:, len(names) :]))

    def residual(a):
        return a - original @ np.linalg.lstsq(original, a, rcond=None)[0]

    components = residual(z[:, -6:])
    tasks = residual(x[:, : len(names)])
    correlations = []
    for i, name in enumerate(names):
        ev = tasks[:, i]
        norm = ev @ ev
        joint = None
        if norm > 1e-12:
            remaining = ev - components @ np.linalg.lstsq(components, ev, rcond=None)[0]
            joint = float(1 - (remaining @ remaining) / norm)
        for j, term in enumerate(model.ACOMPCOR):
            correlations.append(
                dict(
                    event=name,
                    component=term,
                    raw_r=finite_corr(x[:, i], z[:, -6 + j]),
                    partial_r=finite_corr(ev, components[:, j]),
                    joint_partial_r2=joint,
                )
            )
    ratios = {}
    inverse_x, inverse_z = np.linalg.pinv(x), np.linalg.pinv(z)
    for cope in measures:
        k = int(cope[4:]) - 1
        require(
            np.allclose(c[k] @ inverse_x @ x, c[k], atol=1e-7)
            and np.allclose(d[k] @ inverse_z @ z, d[k], atol=1e-7),
            f"{cope} is not estimable in both designs",
        )
        before = np.linalg.norm(c[k] @ inverse_x) ** 2
        after = np.linalg.norm(d[k] @ inverse_z) ** 2
        require(before > 0 and np.isfinite(after), "Invalid contrast variance")
        ratios[cope] = float(after / before)
    return correlations, ratios


def native_fits(base, prefix, task, data):
    echoes = inputs.echoes(sources.context(), prefix)
    states = []
    for name in ("primary", "sensitivity"):
        spec = jobs.Task(prefix, name, task, True)
        state, _ = jobs.native(base, spec, data, echoes, None, None, False, None)
        require(state, f"Missing verified native {name} fit")
        states.append(state)
    require(states[0]["sources"][2:] == states[1]["sources"][2:], "Optimal combination changed")
    return states


def native_masks(states, data, reg, anatomy):
    ref = nb.load(data["echo2"])
    grid = ref.shape[:3], ref.affine
    support = np.ones(grid[0], bool)
    for fit in states:
        im = _image(fit["product"]["mask"], "FEAT mask")
        require(
            im.shape == grid[0] and np.allclose(im.affine, grid[1], atol=1e-4),
            "Native grid changed",
        )
        support &= np.asarray(im.dataobj) > 0
    pull = np.linalg.inv(pull_chain(reg["chain"]))
    return im, {
        name: support & (resample(mask, anatomy.grid[1], grid, pull, 0) > 0)
        for name, mask in anatomy.regions.items()
    }


def paired_images(states, key, ref, checks):
    values = []
    for fitting, state in zip(("primary", "sensitivity"), states):
        folder = Path(state["attempt"]) / "model.feat/stats"
        path = folder / (key + ".nii.gz")
        auxiliary = key.startswith("varcope") or key == "sigmasquareds"
        if not auxiliary:
            require(
                path == Path(state["product"][key]) and str(path) in state["outputs"],
                "Unverified contrast path",
            )
        before = stamps([path])
        image = _image(path, key)
        require(_same_grid(image, ref), "Invalid native FEAT statistics grid")
        data = image.get_fdata(dtype=np.float32)
        if auxiliary:
            # FEAT wrote these side products, but the original fit token did
            # not include them. Record separate, current hashes for this audit.
            checks.append(dict(model=fitting, file=path.name, sha256=checksum(path)))
            require(np.isfinite(data).all() and data.min() >= 0, "Invalid FEAT variance")
        require(before == stamps([path]), "FEAT statistic changed during read")
        values.append(data)
    return values


def effects(rows, prefix, measure, metric, masks, values):
    for name, region in masks.items():
        n = int(region.sum())
        a = b = None
        if n >= 3 and values is not None:
            a, b = (float(np.mean(field[region], dtype=float)) for field in values)
        for method, value in (("primary", a), ("sensitivity", b), ("added", maps.difference(b, a))):
            tables.observe(
                rows,
                prefix,
                "glm",
                method,
                measure,
                name,
                metric,
                "fixed_A",
                value,
                lhs=b if method == "added" else None,
                rhs=a if method == "added" else None,
                voxels=n,
                reason="missing FEAT statistic or support",
            )


def diagnose(base, prefix, rows, details, checks, issues):
    sub, _, task, _ = report.RUN.fullmatch(prefix).groups()
    data = inputs.resolve(sources.context(), prefix)
    states = native_fits(base, prefix, task, data)
    reg = inputs.registration(sources.context(), prefix, "A")
    ref, masks = native_masks(states, data, reg, maps.target(sub))
    copes = l1.COPES[task]
    associations, ratios = design_metrics(*(load_design(s, task) for s in states), copes)
    local, extra = [], []
    for metric in ("partial_r", "raw_r"):
        absolute = [abs(item[metric]) for item in associations if item[metric] is not None]
        tables.observe(
            local,
            prefix,
            "design",
            "added",
            task,
            "brain",
            "max_abs_" + metric,
            "native",
            max(absolute, default=None),
        )
    joint = [
        item["joint_partial_r2"] for item in associations if item["joint_partial_r2"] is not None
    ]
    tables.observe(
        local,
        prefix,
        "design",
        "added",
        task,
        "brain",
        "max_task_r2",
        "native",
        max(joint, default=None),
    )

    def auxiliary(key):
        try:
            return paired_images(states, key, ref, extra)
        except (*sources.CATCH, nb.filebasedimages.ImageFileError) as exc:
            issues.append([prefix, key, str(exc)])
            return None

    residual = auxiliary("sigmasquareds")
    effects(local, prefix, task, "residual_variance", masks, residual)
    for cope in copes:
        tables.observe(
            local,
            prefix,
            "design",
            "added",
            cope,
            "brain",
            "variance_factor",
            "native",
            ratios[cope],
        )
        values = paired_images(states, cope, ref, extra)
        effects(local, prefix, cope, "signed_effect", masks, values)
        effects(local, prefix, cope, "absolute_effect", masks, [np.abs(a) for a in values])
        variance = auxiliary("var" + cope)
        se = [np.sqrt(a) for a in variance] if variance is not None else None
        effects(local, prefix, cope, "contrast_se", masks, se)
    for state in states:
        require(stamps(state["outputs"]) == state["outputs"], "Native fit changed during analysis")
    rows.extend(local)
    details.extend(dict(prefix=prefix, participant=sub, task=task, **a) for a in associations)
    checks.extend(dict(prefix=prefix, **item) for item in extra)


def diagnostics(base, out, rows, issues):
    details, checks = [], []
    eligible, _ = report._frozen()
    for prefix, (_, _, task, _, role) in eligible.items():
        if task == "rest":
            continue
        try:
            result = []
            diagnose(base, prefix, result, details, checks, issues)
        except (*sources.CATCH, nb.filebasedimages.ImageFileError, np.linalg.LinAlgError) as exc:
            issues.append([prefix, "nuisance diagnostics", str(exc)])
            # Missing fits must remain in the denominator for both estimands.
            sub = eligible[prefix][0]
            unavailable = {k: np.zeros(0, dtype=bool) for k in maps.target(sub).regions}
            for metric in ("max_abs_partial_r", "max_abs_raw_r", "max_task_r2"):
                tables.observe(
                    result,
                    prefix,
                    "design",
                    "added",
                    task,
                    "brain",
                    metric,
                    "native",
                    None,
                    reason=str(exc),
                )
            effects(result, prefix, task, "residual_variance", unavailable, None)
            for cope in l1.COPES[task]:
                tables.observe(
                    result,
                    prefix,
                    "design",
                    "added",
                    cope,
                    "brain",
                    "variance_factor",
                    "native",
                    None,
                    reason=str(exc),
                )
                for metric in ("signed_effect", "absolute_effect", "contrast_se"):
                    effects(result, prefix, cope, metric, unavailable, None)
            names = l1.MID_EVS if task == "mid" else model.EVS
            details.extend(
                dict(
                    prefix=prefix,
                    participant=sub,
                    task=task,
                    event=event,
                    component=term,
                    raw_r=None,
                    partial_r=None,
                    joint_partial_r2=None,
                )
                for event in names
                for term in model.ACOMPCOR
            )
        for row in result:
            rows.append(dict(row, analysis=row["analysis"] + "_all_runs"))
            if role == "held-out":
                rows.append(row)
    tables.write(out / "design-associations.tsv", details)
    tables.write(out / "auxiliary-stats.tsv", checks)
    table = []
    for item in details:
        if eligible[item["prefix"]][-1] != "held-out":
            continue
        for metric in ("raw_r", "partial_r"):
            tables.observe(
                table,
                item["prefix"],
                "design",
                "added",
                item["task"],
                "brain",
                item["event"] + "_" + metric,
                item["component"],
                item[metric],
            )
    _, summary = tables.aggregate(table)
    tables.write(out / "design-summary.tsv", summary)
