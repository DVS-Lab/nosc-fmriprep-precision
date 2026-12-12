"""Cross-visit repeatability of the same native measurements under different registrations."""

from __future__ import annotations

import csv
from functools import lru_cache
from pathlib import Path
import re
import zlib

import nibabel as nb
import numpy as np

from analysis.sharedreward import reliability as sr
from noscflow.config import atomic, require

CONDITIONS = "ABCDEF"
MID_COPES = ("cope7", "cope8")
CONTRASTS = ("E-A", "F-D", "B-A", "C-A", "D-A", "F-E")
RUN = re.compile(r"sub-(\d+)_ses-(\d+)_task-(mid|rest|sharedreward)_run-(\d+)")


def _frozen():
    """Prespecify pairs before looking up completed runs, breaking ties by earlier visit."""
    eligible = {}
    with sr.MANIFEST.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["role"] == "excluded":
                continue
            prefix = row["run"]
            match = RUN.fullmatch(prefix)
            require(match and prefix not in eligible, f"Unknown or duplicate frozen run {prefix}")
            require(row["role"] in {"training", "held-out"}, f"Invalid role for {prefix}")
            eligible[prefix] = (*match.groups(), row["role"])

    pairs = []
    for name, (sub, session, task, run, role) in sorted(eligible.items()):
        if role != "held-out":
            continue
        choices = [
            (abs(int(session) - int(visit)), int(visit), other)
            for other, (person, visit, kind, number, label) in eligible.items()
            if (person, kind, number, label) == (sub, task, run, "training")
        ]
        require(choices, f"No matching training visit for {name}")
        pairs.append((name, min(choices)[2]))
    require(
        len(pairs) == 56
        and sum("_task-sharedreward_" in a for a, _ in pairs) == 24
        and sum("_task-mid_" in a for a, _ in pairs) == 24,
        "Unexpected cohort pair counts",
    )
    return eligible, pairs


def planned_pairs():
    """Return (evaluation prefix, training prefix) for all prespecified pairs."""
    return _frozen()[1]


def _index(records, eligible, measures):
    index = {}
    for row in records:
        prefix, condition = row["prefix"], row["condition"]
        require(prefix in eligible and condition in tuple(CONDITIONS), "Unknown run or condition")
        found = [m for m in ("mean", *sr.COPES, *MID_COPES) if m in row]
        require(found, f"No projected map for {prefix} {condition}")
        for measure in found:
            require(
                measure in measures[eligible[prefix][2]], f"Unexpected task contrast for {prefix}"
            )
            key = (prefix, condition, measure)
            require(key not in index, f"Duplicate projection {key}")
            index[key] = row
    return index


def _stamp(path):
    if not path:
        return ("",)
    path = Path(path).absolute()
    try:
        s = path.stat()
    except OSError:
        return (str(path),)
    return str(path), s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns


def _inputs(index, prefix, condition, measure):
    row = index.get((prefix, condition, measure))
    if row is None:
        return None
    return (
        row.get("frame_key"),
        *(_stamp(row.get(k)) for k in (measure, "mask", "anatomical_mask")),
    )


def _load(records, visits, measure, brains):
    grid = brain = support = None
    maps, frames = [], []
    for source, session in zip(records, visits):
        require(source, f"missing {measure} ses-{session}")
        frame, image, mask, anatomy = source
        require(frame, f"missing frame key ses-{session}")
        image = sr._image(image[0], measure)
        mask = sr._image(mask[0], "support mask")
        if anatomy not in brains:
            anatomical = sr._image(anatomy[0], "anatomical mask")
            values = sr._mask(anatomical)
            require(values.any(), "empty anatomical mask")
            brains[anatomy] = anatomical, values
        anatomical, current = brains[anatomy]
        require(
            np.allclose(nb.affines.voxel_sizes(image.affine), 3, atol=1e-4, rtol=0),
            "expected 3 mm grid",
        )
        require(
            all(sr._same_grid(image, x) for x in (mask, anatomical, grid) if x is not None),
            "projected map or mask grid mismatch",
        )
        require(brain is None or np.array_equal(brain, current), "anatomical mask mismatch")
        grid, brain = image, current
        frames.append(frame)
        maps.append(np.asanyarray(image.dataobj)[brain])
        valid = sr._mask(mask)[brain]
        support = valid if support is None else support & valid
    return sr._Pair(grid, brain, support, tuple(maps), tuple(frames))


@lru_cache(maxsize=512)
def _measure(pair, task, measure, sources):
    """Cache scalar results for unchanged inputs, never arrays or open files."""
    _, held, train, _ = pair
    loaded, errors, brains = {}, {}, {}
    for condition, records in zip(CONDITIONS, sources):
        try:
            loaded[condition] = _load(records, (held, train), measure, brains)
        except ValueError as exc:
            errors[condition] = f"{condition}: {exc}"
        except (
            OSError,
            EOFError,
            nb.filebasedimages.ImageFileError,
            nb.spatialimages.HeaderDataError,
            np.linalg.LinAlgError,
            zlib.error,
        ) as exc:
            errors[condition] = f"{condition}: unreadable input ({type(exc).__name__})"

    def score(label):
        # Use exactly the Shared Reward estimator, including the joint four-map support.
        row = sr._score(pair, measure, label, loaded, errors)
        row["task"] = task
        row["reason"] = row["reason"].replace("COPE", "map")
        return row

    return [score(c) for c in CONDITIONS], [score(c) for c in CONTRASTS]


def _markdown(summary, model, series, mid):
    signal = {"echo2": "second echo", "optcom": "optimally combined echoes"}[series]
    regressors = "six motion parameters, cosine drift terms and nonsteady-state indicators"
    if model == "motion-dct-acompcor":
        regressors += ", plus six aCompCor components"
    mid_text = (
        " In the monetary incentive delay task, COPE7 compares reward versus neutral "
        "anticipation and COPE8 sums positive minus negative feedback across reward and "
        "neutral trials."
        if mid
        else ""
    )
    labels = {
        "mean": "Mean BOLD",
        "cope14": "Shared Reward · partner difference",
        "cope11": "Shared Reward · all partners",
        "cope7": "Monetary incentive delay · anticipation",
        "cope8": "Monetary incentive delay · feedback",
    }
    lines = [
        "# Within-person repeatability across visits",
        "",
        "Each comparison uses the same native measurements with different registrations. "
        "We match each evaluation run to the nearest training visit with the same task and "
        "run number. Positive differences favor the first method for spatial repeatability "
        "across visits (Pearson r). They cannot establish anatomical accuracy.",
        "",
        "Each run's mean image uses the second echo. Task maps use "
        f"the {signal} with {regressors}. The primary Shared Reward effect compares reward minus "
        "punishment for a stranger versus a computer (COPE14). COPE11 sums reward minus "
        "punishment across partners." + mid_text,
        "",
        "A, B and C correct the single-band reference with the run mean field, first retained "
        "field and early low-motion average respectively. D averages corrected BOLD volumes. "
        "E and F use a participant template with the references from A and D respectively. "
        "Evaluation visits contribute no BOLD intensities to those templates. D and F use "
        "volumes from the same runs as the evaluation images.",
        "",
        "|Map|Comparison|People|Visits|Matched pairs|Median change in r|Participant range|",
        "|---|---|---:|---:|---:|---:|---|",
    ]
    for row in summary:
        if row["metric"] != "delta_r" or row["participant"] != "pooled":
            continue
        values = (
            f"{row['median']:+.5f}|{row['minimum']:+.5f} to {row['maximum']:+.5f}"
            if row["participants"]
            else "pending|—"
        )
        lines.append(
            f"|{labels[row['measure']]}|{row['contrast']}|{row['participants']}|{row['sessions']}|"
            f"{row['observations']}/{row['expected']}|{values}|"
        )
    lines += [
        "",
        "Each difference uses only voxels covered by all four maps inside the anatomical mask. "
        "We take medians within evaluation visits, then within people and finally across people. "
        "The 56 mean-image pairs and 24 pairs per task effect are repeated measurements in "
        "four people. See contrasts.tsv for voxel coverage and missing pairs, pairs.tsv for "
        "individual correlations and summary.tsv for participant estimates.",
    ]
    return "\n".join(lines) + "\n"


def summarize(records, output, *, model="motion-dct", series="echo2", mid=False):
    """Report each prespecified comparison, including those awaiting either visit."""
    require(model in {"motion-dct", "motion-dct-acompcor"}, "Unknown nuisance model")
    require(series in {"echo2", "optcom"}, "Unknown task series")
    eligible, planned = _frozen()
    measures = {
        "sharedreward": ("mean", *sr.COPES),
        "rest": ("mean",),
        "mid": ("mean", *MID_COPES) if mid else ("mean",),
    }
    index = _index(records, eligible, measures)
    pairs, contrasts = [], []
    for held, train in planned:
        sub, session, task, run, _ = eligible[held]
        pair = sub, session, eligible[train][1], run
        for measure in measures[task]:
            sources = tuple(
                tuple(_inputs(index, prefix, cond, measure) for prefix in (held, train))
                for cond in CONDITIONS
            )
            single, matched = _measure(pair, task, measure, sources)
            pairs.extend(single)
            contrasts.extend(matched)
    summary = list(sr._summaries(pairs, "r", "condition", "r"))
    summary.extend(sr._summaries(contrasts, "delta_r", "contrast", "difference"))

    def label(row):
        measure = row["cope"]
        return dict(
            measure=measure,
            **{k: v for k, v in row.items() if k != "cope"},
            series="echo2" if measure == "mean" else series,
            model="" if measure == "mean" else model,
        )

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    summary = [label(row) for row in summary]
    sr._write(output / "pairs.tsv", [label(row) for row in pairs])
    sr._write(output / "contrasts.tsv", [label(row) for row in contrasts])
    sr._write(output / "summary.tsv", summary)
    atomic(output / "report.md", _markdown(summary, model, series, mid))
    return summary


@lru_cache(maxsize=720)
def _sensitivity(pair, measure, condition, sources):
    """Pair both fits on the intersection of their four projected supports."""
    loaded, errors = {}, {}
    for label, records in zip(("added", "base"), sources):
        try:
            loaded[label] = _load(records, pair[1:3], measure, {})
        except (
            ValueError,
            OSError,
            EOFError,
            nb.filebasedimages.ImageFileError,
            zlib.error,
        ) as exc:
            errors[label] = f"{label}: {exc}"
    row = sr._score(pair, measure, "added-base", loaded, errors)
    row["contrast"] = condition
    return row


def nuisance_comparison(primary, extra, output, *, mid=False):
    eligible, pairs = _frozen()
    measures = {
        "mid": ("mean", *MID_COPES) if mid else ("mean",),
        "sharedreward": ("mean", *sr.COPES),
        "rest": ("mean",),
    }
    models = []
    for rows in (extra, primary):
        models.append(
            _index(
                [dict(r, frame_key=r["signal_key"]) for r in rows if "mean" not in r],
                eligible,
                measures,
            )
        )
    rows = []
    for held, train in pairs:
        sub, visit, task, run, _ = eligible[held]
        pair = sub, visit, eligible[train][1], run
        for measure in measures[task][1:]:
            for cond in CONDITIONS:
                sources = tuple(
                    tuple(_inputs(index, p, cond, measure) for p in (held, train))
                    for index in models
                )
                rows.append(_sensitivity(pair, measure, cond, sources))
    summary = list(sr._summaries(rows, "delta_r", "contrast", "difference"))
    sr._write(output / "nuisance-pairs.tsv", rows)
    sr._write(output / "nuisance-summary.tsv", summary)
    lines = [
        "# Adding six aCompCor components",
        "",
        "Each change is the correlation with aCompCor minus the primary correlation for the same registration. "
        "Positive values indicate more repeatable effect maps. All four maps share the comparison mask. "
        "These exploratory checks do not establish whether a component represents noise or task signal.",
        "",
        "|Effect|Registration|People|Pairs|Median change in r|",
        "|---|---|---:|---:|---:|",
    ]
    for r in summary:
        if r["participant"] == "pooled":
            val = f"{r['median']:+.5f}" if r["participants"] else "pending"
            lines.append(
                f"|{r['cope']}|{r['contrast']}|{r['participants']}|{r['observations']}/{r['expected']}|{val}|"
            )
    atomic(output / "nuisance.md", "\n".join(lines) + "\n")
    return summary
