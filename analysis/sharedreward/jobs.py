"""Local FEAT execution with restartable, input-bound receipts."""

from __future__ import annotations

import os
import shutil
import subprocess
import traceback
from pathlib import Path

import nibabel as nb
import numpy as np
import scipy

from noscflow.config import ROOT, checksum, read, require, save, timestamp
from noscflow.engine import stamps
from . import model
from .inputs import validate_inputs
from .reliability import MANIFEST

HERE = Path(__file__).parent


def fsl():
    """Use a single local FSL installation. Do not submit to a cluster."""
    choices = [os.environ.get("FSLDIR"), "/usr/local/fsl", "/opt/fsl", str(Path.home() / "fsl")]
    if found := shutil.which("feat"):
        choices.append(str(Path(found).resolve().parent.parent))
    commands = ["feat", "feat_model", "film_gls", "fsl_sub", "bet"]
    for path in choices:
        if not path:
            continue
        root = Path(path).resolve()
        version = root / "etc/fslversion"
        if not (
            version.is_file() and all(os.access(root / "bin" / cmd, os.X_OK) for cmd in commands)
        ):
            continue
        os.environ.update(
            FSLDIR=str(root),
            FSLOUTPUTTYPE="NIFTI_GZ",
            FSLSUB_PARALLEL="1",
            FSLSUB_CONF=str(HERE / "local.yml"),
            PATH=str(root / "share/fsl/bin")
            + os.pathsep
            + str(root / "bin")
            + os.pathsep
            + os.environ["PATH"],
        )
        check = subprocess.run(
            [str(root / "bin/fsl_sub"), "--has_queues"], capture_output=True, text=True, timeout=30
        )
        require(
            check.stdout.strip().lower() == "no" and check.returncode in {0, 1},
            f"Cannot confirm local FSL execution: {check.stdout} {check.stderr}",
        )
        return {
            "feat": str(root / "bin/feat"),
            "version": version.read_text().strip(),
            "files": {k: checksum(root / "bin" / k) for k in commands},
        }
    raise ValueError(
        "Full host FSL installation required. Set FSLDIR to the folder containing bin/feat and etc/fslversion."
    )


def identity(installation):
    files = sorted(HERE.glob("*.py")) + [
        model.TEMPLATE,
        MANIFEST,
        HERE / "local.yml",
        ROOT / "sharedreward",
    ]
    return {
        "fsl": installation,
        "numpy": np.__version__,
        "nibabel": nb.__version__,
        "scipy": scipy.__version__,
        "files": {str(p.relative_to(ROOT)): checksum(p) for p in files},
    }


def verify_outputs(folder, bold):
    model.verify_design(folder)
    feat = folder / "model.feat"
    stat = feat / "stats"
    paths = {
        "mask": feat / "mask.nii.gz",
        "cope11": stat / "cope11.nii.gz",
        "cope14": stat / "cope14.nii.gz",
    }
    img = nb.load(bold)
    for name, path in paths.items():
        image = nb.load(path)
        require(
            image.shape == img.shape[:3]
            and np.allclose(image.affine, img.affine, atol=1e-4, rtol=0),
            f"{name} grid differs from T1w BOLD",
        )
        data = np.asanyarray(image.dataobj)
        require(np.isfinite(data).all(), f"Nonfinite {name}")
        if name == "mask":
            mask = data > 0
            require(mask.sum() > 2, "Empty FEAT mask")
        else:
            require(np.ptp(data[mask]) > 0, f"Constant {name}")
    outputs = stamps(
        [
            *paths.values(),
            feat / "design.mat",
            feat / "design.con",
            folder / "timing.json",
            folder / "design.fsf",
            folder / "confounds.txt",
            *sorted((folder / "evs").glob("*.txt")),
        ]
    )
    return {k: str(p) for k, p in paths.items()}, outputs


def reusable(state, token):
    try:
        return (
            state.get("status") == "completed"
            and state["token"] == token
            and stamps(state["outputs"]) == state["outputs"]
        )
    except (KeyError, ValueError, OSError):
        return False


def fit(base, task, data, event_sha, token, feat, lock_fd):
    job = task["id"]
    receipt = base / "jobs" / (job + ".json")
    folder = base / "attempts" / job / timestamp()
    folder.mkdir(parents=True)
    state = dict(
        status="running",
        started=timestamp(),
        task=task,
        token=token,
        inputs=data,
        events_sha256=event_sha,
        attempt=str(folder),
    )
    save(receipt, state)
    print(f"Starting {job}", flush=True)
    try:
        files = data["paths"]
        frame_key = validate_inputs(task, data, event_sha)
        design = model.prepare(folder, files["combined"], files["confounds"], files["events"])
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
        products, outputs = verify_outputs(folder, files["combined"])
        require(stamps(files.values()) == data["stamps"], "Inputs changed during fit")
        timing = read(folder / "timing.json")
        record = {k: task[k] for k in ("participant", "session", "run", "role", "condition")}
        record.update(products, frame_key=frame_key, anatomical_mask=files["anatomical_mask"])
        state.update(
            status="completed",
            record=record,
            outputs=outputs,
            events_excluded=len(timing["excluded_after_end"]),
            partial_events=len(timing["partial_at_end"]),
        )
    except Exception as exc:
        state.update(status="failed", error=f"{type(exc).__name__}: {exc}")
        (folder / "error.log").write_text(traceback.format_exc())
    state["ended"] = timestamp()
    save(folder / "receipt.json", state)
    save(receipt, state)
    print(job, state["status"], state.get("error", ""), flush=True)
    return state
