"""Read only verified products from either side of the December cohort handoff."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import nibabel as nb
import numpy as np

from noscflow.config import ROOT, checksum, execution_token, read, require, signature, validate
from noscflow.engine import graph, stamps, verified_states
from noscflow.metrics import itk_matrices, keep_frames
from .reliability import CONDITIONS, MANIFEST, _frozen

ORIGINAL = "0fa5c2987aea3ce6"
RECOVERY = "4ce90bc2e465aa6f"


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def plan():
    roles, pairs = _frozen()
    with MANIFEST.open() as stream:
        numbers = {
            r["run"]: int(r["shape"].split("x")[-1]) for r in csv.DictReader(stream, delimiter="\t")
        }
    ranked = {}
    for sub, held, train, run in pairs:
        for ses in [held, train]:
            ranked[sub, ses, run] = len(ranked)
    tasks = []
    for cond in CONDITIONS:
        for key, role in roles.items():
            sub, ses, run = key
            prefix = f"sub-{sub}_ses-{ses}_task-sharedreward_run-{run}"
            tasks.append(
                dict(
                    participant=sub,
                    session=ses,
                    run=run,
                    role=role,
                    condition=cond,
                    prefix=prefix,
                    job=f"{sub}.full-{cond}",
                    id=f"{prefix}_{cond}",
                    frames=numbers[prefix],
                    rank=ranked.get(key, len(ranked)),
                )
            )
    return sorted(
        tasks,
        key=lambda t: (
            t["rank"] == len(ranked),
            CONDITIONS.index(t["condition"]),
            t["rank"],
            t["prefix"],
        ),
    )


def snapshot(root):
    """Prefer the recovery tree only after verified imports have been published."""
    state = root / ".nosc"
    source = state / ORIGINAL
    newer = state / RECOVERY
    base = newer if (newer / "reuse.json").is_file() or not source.is_dir() else source
    require(
        (base / "software.json").is_file(),
        f"No preflighted cohort at {root}. Set NOSC_COHORT_ROOT.",
    )
    cfg = validate(read(base / "config.json"))
    reference = validate(read(ROOT / "config/cohort.json"))
    require(
        signature(cfg) == signature(reference)
        and checksum(root / "manifests/cohort-runs.tsv") == checksum(MANIFEST),
        "Unexpected cohort selection or preprocessing configuration",
    )
    software = read(base / "software.json")
    require(
        software["analysis_signature"] == base.name and software["fmriprep"] == "26.0.0rc1",
        "Cohort version mismatch",
    )
    token = execution_token(base.name, software)
    states = verified_states(base, graph(cfg), token)
    return base.name, states, read(base / "files.json")


def resolve(task, states):
    """Locate outputs with generation-level provenance. No directory globbing."""

    def product(job):
        state = states[job]
        require(state["status"] == "completed", f"{job} {state['status']}")
        return state["product"]

    sub, ses, name = task["participant"], task["session"], task["prefix"]
    full = product(task["job"])
    data = product(sub + ".data")
    anatomy = product(sub + ".anatomy")
    cond = task["condition"]
    require(full["level"] == "full" and full["condition"] == cond, "Unexpected functional product")
    require(
        full["template_membership"] == ("intensity-held-out" if cond in "EF" else "run-level"),
        "Template membership mismatch",
    )
    require(name in full["runs"] and name in data["runs"], "Run omitted from cohort")
    row = full["runs"][name]
    require(row["n_frames"] == task["frames"], "Run length changed")
    event_file = f"sub-{sub}/ses-{ses}/func/{name}_events.tsv"
    files = {k: row[k] for k in ("combined", "confounds", "motion", "hmc_ref")}
    files.update(
        events=str(Path(data["view"]) / event_file), anatomical_mask=anatomy["anatomy"]["mask"]
    )
    for path in files.values():
        require(
            any(path in states[k]["files"] for k in (task["job"], sub + ".data", sub + ".anatomy")),
            f"Unverified source file {path}",
        )
    # Imported non-G products retain the original generation, token and paths.
    receipt = states[task["job"]]
    return dict(
        paths=files,
        stamps=stamps(files.values()),
        event_file=event_file,
        generation=receipt["generation"],
        token=receipt.get("imported_from", receipt)["token"],
    )


def validate_inputs(task, inputs, expected_event_hash):
    files = inputs["paths"]
    n = task["frames"]
    require(
        checksum(files["events"]) == expected_event_hash, "Event file differs from pinned dataset"
    )
    motion = itk_matrices(files["motion"])
    require(len(motion) == n and np.isfinite(motion).all(), "Invalid motion history")
    keep = keep_frames(files["confounds"], n)
    # Retain all frames with nonsteady-state indicators. Require matching indicators
    # and motion across conditions, without DVARS-based censoring.
    motion_grid = nb.load(files["hmc_ref"]).affine
    key = np.concatenate((motion.ravel(), motion_grid.ravel()))
    return digest(
        [
            task["prefix"],
            n,
            expected_event_hash,
            keep.tolist(),
            hashlib.sha256(np.rint(key * 1e5).astype("<i8").tobytes()).hexdigest(),
        ]
    )
