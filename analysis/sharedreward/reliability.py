"""Held-out Shared Reward COPE-map reproducibility in each participant's T1w space.

The frozen acquisition table determines pairs before any availability checks.
A condition's standalone r uses both FEAT masks. Each contrast recomputes both
r values on a common four-map mask, so its delta can differ from subtracting
the standalone values. No COPE is interpolated, thresholded or zero-filled.
"""

from __future__ import annotations

import csv
import os
import re
import tempfile
import zlib
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import median

import nibabel as nb
import numpy as np
from nibabel.processing import resample_from_to

MANIFEST = Path(__file__).resolve().parents[2] / "manifests/cohort-runs.tsv"
CONDITIONS = "ADEFGBC"
CONTRASTS = ("D-A", "E-A", "F-D", "F-E", "B-A", "C-A", "G-A")
COPES = ("cope14", "cope11")


def _frozen():
    roles = {}
    with MANIFEST.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if "_task-sharedreward_" not in row["run"] or row["role"] == "excluded":
                continue
            match = re.fullmatch(r"sub-(\d+)_ses-(\d+)_task-sharedreward_run-(\d+)", row["run"])
            if not match or row["role"] not in {"held-out", "training"} or match.groups() in roles:
                raise ValueError("Invalid frozen Shared Reward run: " + row["run"])
            roles[match.groups()] = row["role"]
    pairs = []
    for subject, session, run in sorted(roles):
        if roles[subject, session, run] == "held-out":
            training = [
                visit
                for (s, visit, r), role in roles.items()
                if (s, r) == (subject, run) and role == "training"
            ]
            nearest = min(training, key=lambda v: (abs(int(session) - int(v)), int(v)))
            pairs.append((subject, session, nearest, run))
    if not pairs:
        raise ValueError("No frozen Shared Reward pairs")
    return roles, pairs


def _index(records, roles):
    index = {}
    for row in records:
        key = (row["participant"], row["session"], row["run"], row["condition"])
        if key[:3] not in roles or key[3] not in set(CONDITIONS) or key in index:
            raise ValueError(f"Unknown or duplicate Shared Reward result {key}")
        if roles[key[:3]] != row["role"]:
            raise ValueError(f"Shared Reward role differs from frozen manifest for {key}")
        index[key] = row
    return index


def _image(path, name):
    if not path or not Path(path).is_file():
        raise ValueError("missing " + name)
    img = nb.load(path)
    if img.ndim == 4 and img.shape[-1] == 1:
        img = nb.funcs.squeeze_image(img)
    if img.ndim != 3 or not np.isfinite(img.affine).all() or np.linalg.matrix_rank(img.affine) < 4:
        raise ValueError("invalid grid for " + name)
    return img


def _same_grid(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, atol=1e-4, rtol=0)


def _mask(image):
    values = np.asanyarray(image.dataobj)
    if not np.isfinite(values).all():
        raise ValueError("nonfinite mask")
    return values > 0


def _brain(path, target, cache):
    key = (path, target.shape, target.affine.tobytes())
    if key not in cache:
        brain = _image(path, "anatomical mask")
        if not _same_grid(brain, target):
            brain = resample_from_to(brain, (target.shape, target.affine), order=0)
        cache[key] = _mask(brain)
        if not cache[key].any():
            del cache[key]
            raise ValueError("empty anatomical mask on COPE grid")
    return cache[key]


@dataclass
class _Pair:
    grid: object
    brain: np.ndarray
    support: np.ndarray
    maps: tuple
    frames: tuple


def _load(index, pair, condition, cope, cache):
    sub, held, train, run = pair
    grid = brain = support = None
    maps, frames = [], []
    for session in (held, train):
        record = index.get((sub, session, run, condition))
        if not record:
            raise ValueError(f"missing {condition} ses-{session} run-{run}")
        if not record.get("frame_key"):
            raise ValueError(f"missing frame key for {condition} ses-{session} run-{run}")
        frames.append(record["frame_key"])
        image = _image(record.get(cope), cope)
        mask = _image(record.get("mask"), "FEAT mask")
        if not _same_grid(image, mask) or (grid is not None and not _same_grid(grid, image)):
            raise ValueError("COPE or FEAT mask grid mismatch")
        anatomy = _brain(record.get("anatomical_mask"), image, cache)
        if brain is not None and not np.array_equal(brain, anatomy):
            raise ValueError("anatomical mask mismatch")
        grid, brain = image, anatomy
        # Store only intracranial voxels, one held-out/training pair at a time.
        maps.append(np.asanyarray(image.dataobj)[brain])
        valid = _mask(mask)[brain]
        support = valid if support is None else support & valid
    return _Pair(grid, brain, support, tuple(maps), tuple(frames))


def _correlation(pair, support):
    x, y = (np.asarray(image[support], dtype=np.float64) for image in pair.maps)
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("nonfinite COPE in comparison mask")
    if not np.ptp(x) or not np.ptp(y):
        raise ValueError("constant COPE in comparison mask")
    r = float(np.corrcoef(x, y)[0, 1])
    if not np.isfinite(r):
        raise ValueError("undefined Pearson correlation")
    return r


def _score(pair, cope, label, loaded, errors):
    sub, held, train, run = pair
    conditions = label.split("-")
    delta = len(conditions) == 2
    row = dict(cope=cope, participant=sub, session=held, training_session=train, run=run)
    if delta:
        row.update(contrast=label, left_r="", right_r="", difference="")
    else:
        row.update(condition=label, r="")
    row.update(voxels="", anatomical_voxels="", coverage="", status="unavailable", reason="")
    missing = [errors[c] for c in conditions if c in errors]
    if missing:
        row["reason"] = " | ".join(missing)
        return row
    left = loaded[conditions[0]]
    support = left.support
    try:
        if delta:
            right = loaded[conditions[1]]
            if left.frames != right.frames:
                raise ValueError("frame key mismatch across conditions")
            if not _same_grid(left.grid, right.grid):
                raise ValueError("COPE grid mismatch across conditions")
            if not np.array_equal(left.brain, right.brain):
                raise ValueError("anatomical mask mismatch across conditions")
            support = support & right.support
        n = int(support.sum())
        row.update(voxels=n, anatomical_voxels=support.size, coverage=n / support.size)
        if n < 3:
            raise ValueError("fewer than three common voxels")
        a = _correlation(left, support)
        if delta:
            b = _correlation(right, support)
            row.update(left_r=a, right_r=b, difference=a - b)
        else:
            row["r"] = a
        row["status"] = "ok"
    except ValueError as exc:
        row["reason"] = str(exc)
    return row


def _measure(index, pair, cope, cache):
    loaded, errors = {}, {}
    for condition in CONDITIONS:
        try:
            loaded[condition] = _load(index, pair, condition, cope, cache)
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
    return (
        [_score(pair, cope, c, loaded, errors) for c in CONDITIONS],
        [_score(pair, cope, d, loaded, errors) for d in CONTRASTS],
    )


def _summaries(rows, metric, group, value):
    groups = defaultdict(lambda: defaultdict(list))
    for row in rows:
        groups[row["cope"], row[group]][row["participant"]].append(row)
    for (cope, label), people in groups.items():
        summaries = []

        def make_row(subject, values, sessions, observations, expected):
            return dict(
                cope=cope,
                metric=metric,
                contrast=label,
                participant=subject,
                participants=len(values) if subject == "pooled" else int(bool(values)),
                sessions=sessions,
                observations=observations,
                expected=expected,
                unavailable=expected - observations,
                median=median(values) if values else "",
                minimum=min(values, default=""),
                maximum=max(values, default=""),
            )

        for subject, items in people.items():
            visits = defaultdict(list)
            for item in items:
                if item["status"] == "ok":
                    visits[item["session"]].append(item[value])
            estimates = [median(v) for v in visits.values()]
            summaries.append(
                make_row(
                    subject, estimates, len(visits), sum(map(len, visits.values())), len(items)
                )
            )
        yield from summaries
        yield make_row(
            "pooled",
            [s["median"] for s in summaries if s["observations"]],
            *(sum(s[key] for s in summaries) for key in ("sessions", "observations", "expected")),
        )


def _write(path, rows):
    with tempfile.NamedTemporaryFile(mode="w", newline="", dir=path.parent, delete=False) as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(stream.name, path)


def summarize(records, output):
    """Write all planned comparisons with unavailable reasons, then their balanced summaries."""
    roles, planned = _frozen()
    index = _index(records, roles)
    pairs, contrasts = [], []
    for pair in planned:
        cache = {}
        for cope in COPES:
            standalone, matched = _measure(index, pair, cope, cache)
            pairs.extend(standalone)
            contrasts.extend(matched)
    summary = list(_summaries(pairs, "r", "condition", "r"))
    summary.extend(_summaries(contrasts, "delta_r", "contrast", "difference"))
    _write(output / "pairs.tsv", pairs)
    _write(output / "contrasts.tsv", contrasts)
    _write(output / "summary.tsv", summary)
    return summary
