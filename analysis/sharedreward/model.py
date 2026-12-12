"""Render the Night Owls activation model for one unsmoothed T1w BOLD series."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
import re

import nibabel as nb
import numpy as np

TEMPLATE = Path(__file__).parent / "upstream/L1_task-sharedreward_model-1_type-act.fsf"
TEMPLATE_SHA256 = "4c8c3f507dff47b2f449e2eecf334d178556245adfaea4035741fe4516fb11bb"
TR = 1.615
EVS = (
    "miss_decision",
    "miss_outcome",
    "guess_computer",
    "guess_face",
    "outcome_computer_punish",
    "outcome_computer_neutral",
    "outcome_computer_reward",
    "outcome_stranger_punish",
    "outcome_stranger_neutral",
    "outcome_stranger_reward",
)
MOTION = ("trans_x", "trans_y", "trans_z", "rot_x", "rot_y", "rot_z")
ACOMPCOR = tuple(f"a_comp_cor_{i:02d}" for i in range(6))


def _table(path, required):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        missing = set(required).difference(fields)
        if missing or len(set(fields)) != len(fields) or "" in fields:
            raise ValueError(f"{path.name}: missing {sorted(missing)} or duplicate/empty columns")
        rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError(f"{path.name}: malformed TSV row")
    return fields, rows


def _events(path, end):
    _, rows = _table(path, ("onset", "duration", "trial_type"))
    result = {name: [] for name in EVS}
    excluded, partial = [], []
    for row in rows:
        name = row["trial_type"]
        onset = float(row["onset"])
        duration = float(row["duration"])
        if name not in result:
            raise ValueError(f"Unknown Shared Reward trial_type {name!r}")
        if not (math.isfinite(onset + duration) and onset >= 0 and duration > 0):
            raise ValueError(f"Invalid onset or duration for {name}")
        event = dict(trial_type=name, onset=onset, duration=duration)
        if onset >= end:
            excluded.append(event)
            continue
        if onset + duration > end:
            partial.append(event)
        # Keep full recorded durations. A partially observed final block is
        # sampled only up to the acquired time series by FEAT.
        result[name].append(f"{row['onset']}\t{row['duration']}\t1.0\n")
    missing = [name for name in EVS[2:] if not result[name]]
    if missing:
        raise ValueError(f"No acquired events for {missing}")
    return result, dict(
        n_events=len(rows),
        n_used=len(rows) - len(excluded),
        excluded_after_end=excluded,
        partial_at_end=partial,
        ev_counts={name: len(data) for name, data in result.items()},
    )


def _confounds(path, n_frames):
    """Reproduce the base MakeConfounds.py selector, including its NA policy."""
    fixed = (*MOTION, *ACOMPCOR, "framewise_displacement")
    fields, rows = _table(path, fixed)
    if len(rows) != n_frames:
        raise ValueError(f"BOLD has {n_frames} frames but confounds have {len(rows)} rows")
    columns = [
        c for prefix in ("cosine", "non_steady_state") for c in fields if c.startswith(prefix)
    ]
    columns.extend(fixed)
    matrix = np.array(
        [
            [
                0.0 if row[c].strip().lower() in {"", "n/a", "na", "nan"} else float(row[c])
                for c in columns
            ]
            for row in rows
        ]
    )
    if not np.isfinite(matrix).all():
        raise ValueError("Nonfinite confound values")
    return columns, matrix


def prepare(directory: Path, bold: Path, confounds: Path, events: Path) -> Path:
    """Write private FEAT inputs under a fresh existing directory. Return design.fsf."""
    directory, bold, confounds, events = (
        Path(p).absolute() for p in (directory, bold, confounds, events)
    )
    if not directory.is_dir():
        raise ValueError("Expected an existing run directory")
    # Both paths enter a Tcl script and are passed through unquoted FSL shell commands.
    for path in (directory, bold):
        if not re.fullmatch(r"[a-zA-Z0-9_./+-]+", str(path)):
            raise ValueError(f"FEAT requires a shell-safe path without spaces: {path}")
    for target in ("design.fsf", "model.feat", "timing.json", "evs", "confounds.txt"):
        if (directory / target).exists() or (directory / target).is_symlink():
            raise FileExistsError(directory / target)

    image = nb.load(bold)
    if len(image.shape) != 4 or image.shape[-1] <= 1:
        raise ValueError("Expected a 4D BOLD time series")
    n_frames = image.shape[-1]
    tr = float(image.header.get_zooms()[3])
    unit = image.header.get_xyzt_units()[1]
    if unit not in {"sec", "unknown"} or not math.isclose(tr, TR, abs_tol=1e-5):
        raise ValueError(f"Expected TR {TR} seconds, found {tr} {unit}")
    evs, audit = _events(events, n_frames * TR)
    columns, matrix = _confounds(confounds, n_frames)
    data = TEMPLATE.read_bytes()
    if hashlib.sha256(data).hexdigest() != TEMPLATE_SHA256:
        raise ValueError("Unexpected Shared Reward template checksum")

    evdir = directory / "evs"
    stats = directory / "model"
    nuisance = directory / "confounds.txt"
    # FEAT 6.0.7 still dispatches the poststats stage for a stats job. thresh=0
    # exits that stage before any thresholding, regardless of poststats_yn.
    updates = {
        "fmri(outputdir)": f'"{stats}"',
        "fmri(npts)": str(n_frames),
        "fmri(totalVoxels)": str(math.prod(image.shape)),
        "fmri(smooth)": "0",
        "fmri(poststats_yn)": "0",
        "fmri(tsplot_yn)": "0",
        "fmri(thresh)": "0",
        "fmri(overwrite_yn)": "0",
        "feat_files(1)": f'"{bold}"',
        "confoundev_files(1)": f'"{nuisance}"',
    }
    for i, name in enumerate(EVS, 1):
        updates[f"fmri(custom{i})"] = f'"{evdir}/_{name}.txt"' if evs[name] else '""'
        if i <= 2:
            updates[f"fmri(shape{i})"] = "3" if evs[name] else "10"
    template = data.decode("utf-8")
    for key, value in updates.items():
        template, n = re.subn(
            r"^set " + re.escape(key) + r" .*?$", f"set {key} {value}", template, flags=re.MULTILINE
        )
        if n != 1:
            raise ValueError(f"Expected a unique FEAT field {key}")

    evdir.mkdir()
    for name, lines in evs.items():
        if lines:
            (evdir / f"_{name}.txt").write_text("".join(lines))
    np.savetxt(nuisance, matrix, delimiter="\t", fmt="%.17g")
    audit.update(
        n_frames=n_frames,
        tr=TR,
        acquisition_seconds=n_frames * TR,
        confound_columns=columns,
        template_sha256=TEMPLATE_SHA256,
    )
    (directory / "timing.json").write_text(json.dumps(audit, indent=2) + "\n")
    design = directory / "design.fsf"
    design.write_text(template)
    return design


def _vest(path, shape, length_key):
    head, sep, body = path.read_text().partition("/Matrix")
    dims = dict(re.findall(r"^/(Num\w+)\s+(\d+)", head, re.MULTILINE))
    if not sep or (dims.get(length_key), dims.get("NumWaves")) != tuple(map(str, shape)):
        raise ValueError(f"{path.name}: unexpected FEAT dimensions")
    block = np.loadtxt(body.splitlines(), ndmin=2)
    if block.shape != shape or not np.isfinite(block).all():
        raise ValueError(f"{path.name}: invalid FEAT matrix")
    return block


def verify_design(directory: Path) -> None:
    """Validate the actual FILM design and all contrasts, including nuisance weights."""
    directory = Path(directory)
    feat = directory / "model.feat"
    try:
        audit = json.loads((directory / "timing.json").read_text())
        p = len(EVS) + len(audit["confound_columns"])
        design = _vest(feat / "design.mat", (audit["n_frames"], p), "NumPoints")
        contrasts = _vest(feat / "design.con", (15, p), "NumContrasts")
    except (OSError, KeyError, TypeError) as exc:
        raise ValueError(f"Incomplete FEAT design: {exc}") from exc

    template = TEMPLATE.read_bytes()
    if hashlib.sha256(template).hexdigest() != TEMPLATE_SHA256:
        raise ValueError("Unexpected Shared Reward template checksum")
    weights = re.findall(
        r"^set fmri\(con_real(\d+)\.(\d+)\) (\S+)", template.decode(), re.MULTILINE
    )
    expected = np.zeros_like(contrasts)
    for i, j, value in weights:
        expected[int(i) - 1, int(j) - 1] = float(value)
    if not np.array_equal(contrasts, expected):
        raise ValueError("FEAT contrast weights differ from the 15 original contrasts")

    # Empty missed-trial columns are intentional. Verify estimability rather than
    # rejecting a run merely because these columns make its design rank deficient.
    projected = contrasts @ np.linalg.pinv(design) @ design
    if not np.allclose(projected, contrasts, atol=1e-7, rtol=0):
        raise ValueError("Non-estimable Shared Reward contrast in the fitted design")
