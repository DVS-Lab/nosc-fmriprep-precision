"""Runs under the exact fMRIPrep image with its own PyBIDS/SDCflows versions."""

import hashlib
import json
import os
import shutil
import subprocess
import sys
from importlib import import_module
from importlib.metadata import version
from pathlib import Path


def environment(registration):
    for name in ("fmriprep", "sdcflows", "warpkit", "nipost"):
        import_module(name)
    for module, methods in (
        ("warpkit.api", ("compute_fieldmap", "unwrap_phase")),
        ("nipost.bids", ("collect_derivatives", "collect_fieldmaps")),
    ):
        for method in methods:
            if not callable(getattr(import_module(module), method, None)):
                raise ValueError(f"Container is missing {module}.{method}")

    versions = {
        s: version(s)
        for s in (
            "fmriprep",
            "smriprep",
            "sdcflows",
            "warpkit",
            "nipost",
            "pybids",
            "nitransforms",
            "nipype",
        )
    }
    opts = subprocess.check_output(["fmriprep", "--help"], text=True)
    pinned = {"sdcflows": "2.18.0", "smriprep": "0.21.0", "warpkit": "1.6.1", "nipost": "0.4.0"}
    for name, wanted in pinned.items():
        if versions[name] != wanted:
            raise ValueError(
                f"{name} {versions[name]} differs from the rc1 lock ({wanted}). Verify the configured image."
            )
    actual = subprocess.check_output(["fmriprep", "--version"], text=True)
    if versions["fmriprep"] not in actual or versions["fmriprep"] != "26.0.0rc1":
        raise ValueError("Expected fMRIPrep 26.0.0rc1 in the configured image")
    for option in (
        "--medic-boldref",
        "corrected-bold",
        "early-field",
        "--bold-coreg-level",
        "--level",
        "--derivatives",
        "--me-output-echos",
        "--subject-anatomical-reference",
        "--ignore",
        "--fs-no-reconall" if registration == "fsl-bbr" else "--fs-subjects-dir",
        "--hmc-method",
    ):
        if option not in opts:
            raise ValueError(f"Container CLI is missing {option}")
    Path("/check/fmriprep-help.txt").write_text(opts)
    for tool in (
        "bids-validator",
        *(("recon-all", "bbregister") if registration == "freesurfer-bbr" else ()),
        "mri_coreg",
        "lta_convert",
        "mri_robust_register",
        "mri_robust_template",
        "mcflirt",
        "flirt",
        "antsApplyTransforms",
    ):
        if not shutil.which(tool):
            raise ValueError(f"Container is missing {tool}")
    license = Path("/opt/fs-license.txt")
    if not license.is_file() or not license.read_bytes().strip():
        raise ValueError("FreeSurfer license bind is empty")
    templates = set()
    for tpl in ("OASIS30ANTs", "MNI152NLin2009cAsym"):
        t1s = {
            f
            for f in (Path("/tf") / ("tpl-" + tpl)).glob("*T1w.nii.gz")
            if f.is_file() and f.stat().st_size
        }
        if not t1s:
            raise ValueError(f"Populate the Linux2 TemplateFlow cache for {tpl} and retry")
        templates.update(t1s)
    for suffix in (
        "T1w.nii.gz",
        "label-brain_probseg.nii.gz",
        "desc-BrainCerebellumExtraction_mask.nii.gz",
    ):
        path = Path("/tf/tpl-OASIS30ANTs") / ("tpl-OASIS30ANTs_res-01_" + suffix)
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Populate the skull-stripping template asset {path} before starting")
        templates.add(path)
    for label in ("WM", "BS"):
        path = Path("/tf/tpl-OASIS30ANTs") / f"tpl-OASIS30ANTs_res-01_label-{label}_probseg.nii.gz"
        if path.is_file() and path.stat().st_size:
            templates.add(path)
    versions["template_sha256"] = {
        f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(templates)
    }
    if not os.access("/scratchcheck", os.W_OK):
        raise ValueError("Scratch bind is not writable in the container")
    versions["freesurfer"] = (
        (Path(os.environ["FREESURFER_HOME"]) / "build-stamp.txt").read_text().strip()
    )
    versions["static_cli"] = bool(shutil.which("wk-medic") and shutil.which("fslroi"))
    if versions["static_cli"]:
        check = subprocess.run(["wk-medic", "--help"], text=True, stdout=subprocess.PIPE)
        helptext = check.stdout if check.returncode == 0 else ""
        versions["static_cli"] = all(
            flag in helptext
            for flag in ("--n-cpus", "--magnitude", "--phase", "--metadata", "--out-prefix")
        )
    Path("/check/environment.json").write_text(json.dumps(versions))


def associations(sub, mode, bids_dir="/bids", check_dir="/check"):
    from bids import BIDSLayout
    from fmriprep.workflows.base import map_fieldmap_estimation
    from fmriprep.utils.bids import collect_selection

    bids_dir, check_dir = Path(bids_dir).resolve(), Path(check_dir)
    layout = BIDSLayout(bids_dir, validate=False)
    plan = json.loads((check_dir / "runs.json").read_text())
    series = []
    for row in plan:
        files = layout.get(
            subject=sub,
            session=row["ses"],
            task=row["task"],
            run=row["number"],
            suffix="bold",
            part="mag",
            extension=".nii.gz",
            return_type="filename",
        )
        if len(files) != 4:
            raise ValueError(f"Expected four magnitude echoes: {row}")
        series.append(sorted(files, key=lambda f: layout.get_metadata(f)["EchoTime"]))
    estimators, mapping = map_fieldmap_estimation(
        layout, sub, None, series, False, False, False, None, ignore_medic=mode == "static"
    )
    found = {e.bids_id: e for e in estimators}
    labels = collect_selection([s[0] for s in series], bids_dir, [])
    actual = []
    for row, files, membership in zip(plan, series, labels):
        ident = mapping.get(files[0])
        if ident != row["id"] or membership != row["membership"]:
            raise ValueError(f"Run identity/holdout mismatch: {row} -> {ident}, {membership}")
        est = found[ident]
        if est.method.name != ("MAPPED" if mode == "static" else "MEDIC"):
            raise ValueError(f"Wrong SDC estimator for {row}: {est.method}")
        if mode != "static" and len(est.sources) != 8:
            raise ValueError(f"Wrong MEDIC source count for {row}")
        actual.append([ident, est.method.name, membership])
    if len(found) != len(plan):
        raise ValueError("Estimator count mismatch")
    (check_dir / "associations.json").write_text(json.dumps(actual))


if __name__ == "__main__":
    if sys.argv[1] == "environment":
        environment(*sys.argv[2:])
    else:
        associations(*sys.argv[2:])
