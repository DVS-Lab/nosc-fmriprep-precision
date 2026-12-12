"""Fit one unsmoothed Shared Reward or MID FEAT model on the common run grid."""

from __future__ import annotations

import math
import re
import subprocess
from pathlib import Path

import nibabel as nb
import numpy as np

from analysis.sharedreward import model
from noscflow.config import checksum, read, require, save
from noscflow.engine import stamps


MID_TEMPLATE = Path(__file__).parent / "upstream/L1_task-mid_model-1_type-act.fsf"
MID_TEMPLATE_SHA256 = "7a78daf19dbccd6ae07bfcd184a61fbd893aa0268e7be949bfaea59e47761f4b"
MID_EVS = (
    "anticipation_reward",
    "anticipation_neutral",
    "feedback_negative_reward",
    "feedback_positive_reward",
    "feedback_negative_neutral",
    "feedback_positive_neutral",
)
MID_UNUSED = {"cue_reward", "cue_neutral", "isi_reward", "isi_neutral", "target"}
TEMPLATES = {
    "mid": (MID_TEMPLATE, MID_TEMPLATE_SHA256),
    "sharedreward": (model.TEMPLATE, model.TEMPLATE_SHA256),
}
COPES = {"mid": ("cope7", "cope8"), "sharedreward": ("cope14", "cope11")}


def _mid_events(path, end):
    """Original activation model. Cue and ISI are already part of anticipation."""
    _, rows = model._table(path, ("onset", "duration", "trial_type"))
    result = {name: [] for name in MID_EVS}
    excluded, partial = [], []
    ignored = 0
    for row in rows:
        name = row["trial_type"]
        if name in MID_UNUSED:
            ignored += 1
            continue
        require(name in result, f"Unknown MID event {name!r}")
        onset, duration = float(row["onset"]), float(row["duration"])
        require(
            math.isfinite(onset + duration) and onset >= 0 and duration > 0,
            f"Invalid timing for {name}",
        )
        event = dict(trial_type=name, onset=onset, duration=duration)
        if onset >= end:
            excluded.append(event)
            continue
        if onset + duration > end:
            partial.append(event)
        result[name].append(f"{row['onset']}\t{row['duration']}\t1.0\n")
    require(all(result.values()), "Missing modeled MID events")
    return result, dict(
        n_events=len(rows),
        n_used=len(rows) - ignored - len(excluded),
        n_unmodeled=ignored,
        excluded_after_end=excluded,
        partial_at_end=partial,
        ev_counts={name: len(data) for name, data in result.items()},
    )


def _confounds(path, n, acompcor):
    fixed = model.MOTION + (model.ACOMPCOR if acompcor else ())
    fields, rows = model._table(path, fixed)
    require(len(rows) == n, f"Expected {n} confound rows, found {len(rows)}")

    def terms(prefix):
        # Match rc1 numbering. Do not absorb similarly named expanded regressors.
        found = sorted(c for c in fields if c.startswith(prefix))
        # Some exported tables separate the numeric suffix with an underscore.
        choices = [[f"{prefix}{sep}{i:02d}" for i in range(len(found))] for sep in ("", "_")]
        require(found in choices, f"Incomplete or ambiguous {prefix} regressors")
        return found

    cosine = terms("cosine")
    spikes = terms("non_steady_state_outlier")
    require(cosine, "Missing cosine regressors")
    columns = [*cosine, *spikes, *fixed]
    matrix = np.array([[float(r[c]) for c in columns] for r in rows])
    require(np.isfinite(matrix).all(), "Nonfinite selected confounds")
    if spikes:
        one_hot = matrix[:, len(cosine) : len(cosine) + len(spikes)]
        require(
            np.array_equal(one_hot, np.eye(n, len(spikes))),
            "Expected one nonsteady-state indicator per initial frame",
        )
    require(
        np.linalg.matrix_rank(matrix - matrix.mean(axis=0)) == len(columns),
        "Constant or redundant nuisance regressors",
    )
    return columns, matrix


def prepare(directory, bold, confounds, events, *, task="sharedreward", acompcor=False):
    """Keep the original events, timing and contrasts, changing only the nuisance model."""
    directory, bold, confounds, events = (
        Path(p).absolute() for p in (directory, bold, confounds, events)
    )
    for path in (directory, bold):
        require(re.fullmatch(r"[a-zA-Z0-9_./+-]+", str(path)), f"Unsafe FEAT path {path}")
    for name in ("design.fsf", "confounds.txt", "evs", "timing.json", "model.feat", "feat.log"):
        target = directory / name
        if target.exists() or target.is_symlink():
            raise FileExistsError(target)
    image = nb.load(bold)
    require(image.ndim == 4, "Expected 4D run-space BOLD")
    require(
        image.header.get_xyzt_units()[1] in {"sec", "unknown"}
        and math.isclose(image.header.get_zooms()[3], model.TR, abs_tol=1e-5),
        f"Expected TR {model.TR} seconds",
    )
    n = image.shape[-1]
    columns, matrix = _confounds(confounds, n, acompcor)
    require(task in TEMPLATES, f"Unknown task {task}")
    parse_events = _mid_events if task == "mid" else model._events
    evs, audit = parse_events(events, n * model.TR)
    require(n > len(columns) + len(evs) + 1, "Too few frames for the model")
    template_path, sha = TEMPLATES[task]
    require(checksum(template_path) == sha, f"{task} template changed")
    template = template_path.read_text()
    evdir = directory / "evs"
    nuisance = directory / "confounds.txt"
    updates = {
        "fmri(outputdir)": f'"{directory}/model"',
        "fmri(npts)": n,
        "fmri(totalVoxels)": math.prod(image.shape),
        "fmri(smooth)": 0,
        "fmri(poststats_yn)": 0,
        "fmri(tsplot_yn)": 0,
        "fmri(thresh)": 0,
        "fmri(overwrite_yn)": 0,
        "feat_files(1)": f'"{bold}"',
        "confoundev_files(1)": f'"{nuisance}"',
    }
    evdir.mkdir()
    for i, (name, lines) in enumerate(evs.items(), 1):
        path = evdir / f"_{name}.txt"
        if lines:
            path.write_text("".join(lines))
        updates[f"fmri(custom{i})"] = f'"{path}"' if lines else '""'
        if task == "sharedreward" and i <= 2:
            updates[f"fmri(shape{i})"] = 3 if lines else 10
    for key, value in updates.items():
        template, count = re.subn(
            "^set " + re.escape(key) + " .*$", f"set {key} {value}", template, flags=re.MULTILINE
        )
        require(count == 1, f"Expected one FEAT setting {key}")
    np.savetxt(nuisance, matrix, delimiter="\t", fmt="%.17g")
    audit.update(
        n_frames=n,
        tr=model.TR,
        acquisition_seconds=n * model.TR,
        confound_columns=columns,
        template_sha256=sha,
        task=task,
        acompcor=acompcor,
        space="run",
    )
    save(directory / "timing.json", audit)
    design = directory / "design.fsf"
    design.write_text(template)
    return design


def _diagnostics(folder):
    """Check the actual FEAT matrix. Empty missed-trial EVs are intentional."""
    audit = read(folder / "timing.json")
    feat = folder / "model.feat"
    n = audit["n_frames"]
    task = audit["task"]
    n_evs = len(MID_EVS) if task == "mid" else len(model.EVS)
    p = n_evs + len(audit["confound_columns"])
    design = model._vest(feat / "design.mat", (n, p), "NumPoints")
    if task == "mid":
        contrasts = model._vest(feat / "design.con", (10, p), "NumContrasts")
        expected = np.zeros_like(contrasts)
        for i, j, value in re.findall(
            r"^set fmri\(con_real(\d+)\.(\d+)\) (\S+)", MID_TEMPLATE.read_text(), re.MULTILINE
        ):
            expected[int(i) - 1, int(j) - 1] = float(value)
        require(np.array_equal(contrasts, expected), "Unexpected MID contrast weights")
        projected = contrasts @ np.linalg.pinv(design) @ design
        require(np.allclose(projected, contrasts, atol=1e-7, rtol=0), "Non-estimable MID contrast")
    else:
        model.verify_design(folder)
        contrasts = model._vest(feat / "design.con", (15, p), "NumContrasts")
    nuisance = np.loadtxt(folder / "confounds.txt", ndmin=2)
    # FEAT demeans all confound EVs and writes VEST with seven significant digits.
    require(
        np.allclose(design[:, n_evs:], nuisance - nuisance.mean(axis=0), rtol=2e-6, atol=1e-8),
        "Fitted FEAT nuisance EVs differ from the selected regressors",
    )
    rank = int(np.linalg.matrix_rank(design))
    expected = p - sum(v == 0 for v in audit["ev_counts"].values())
    require(rank == expected, f"Unexpected FEAT rank {rank} (expected {expected})")

    # Geometric variance factors quantify task/noise overlap before FILM
    # whitening. They do not estimate the change in residual variance or t.
    def variance(k):
        return np.sum((contrasts[:, :k] @ np.linalg.pinv(design[:, :k])) ** 2, axis=1)

    ratios = variance(p) / variance(n_evs)
    require(np.isfinite(ratios).all(), "Nonfinite contrast variance inflation")
    warnings = []
    if audit["excluded_after_end"]:
        warnings.append("Recorded event onsets beyond the acquisition were excluded")
    if audit["partial_at_end"]:
        warnings.append("Recorded events extending beyond acquisition kept their durations")
    save(
        folder / "design-qc.json",
        dict(
            n_frames=n,
            columns=p,
            rank=rank,
            expected_rank=expected,
            unwhitened_variance_ratio_vs_task_only={
                f"cope{i}": float(v) for i, v in enumerate(ratios, 1)
            },
            warnings=warnings,
        ),
    )


def fit(folder, bold, confounds, events, feat, lock_fd, *, task="sharedreward", acompcor=False):
    """Return the native mask and COPE paths plus stamps for restart verification."""
    folder = Path(folder).absolute()
    design = prepare(folder, bold, confounds, events, task=task, acompcor=acompcor)
    with (folder / "feat.log").open("x") as log:
        subprocess.run(
            [feat, str(design)],
            cwd=folder,
            stdout=log,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
            check=True,
            pass_fds=(lock_fd,),
        )
    _diagnostics(folder)
    result = folder / "model.feat"
    paths = {"mask": result / "mask.nii.gz"}
    paths.update({c: result / "stats" / (c + ".nii.gz") for c in COPES[task]})
    img = nb.load(bold)
    for label, path in paths.items():
        output = nb.load(path)
        require(
            output.shape == img.shape[:3]
            and np.allclose(output.affine, img.affine, atol=1e-4, rtol=0),
            f"Native grid mismatch for {label}",
        )
        values = np.asanyarray(output.dataobj)
        require(np.isfinite(values).all(), f"Nonfinite {label}")
        if label == "mask":
            mask = values > 0
            require(mask.sum() > 2, "Empty FEAT mask")
        else:
            require(np.ptp(values[mask]) > 0, f"Constant {label}")
    outputs = stamps(
        [
            *paths.values(),
            result / "design.mat",
            result / "design.con",
            design,
            folder / "timing.json",
            folder / "confounds.txt",
            folder / "design-qc.json",
            *sorted((folder / "evs").glob("*.txt")),
        ]
    )
    return {k: str(v) for k, v in paths.items()}, outputs
