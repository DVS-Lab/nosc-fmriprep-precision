"""Apply competing registrations to common native measurements."""

from __future__ import annotations
from functools import lru_cache
import os
from pathlib import Path
import subprocess
import nibabel as nb
import numpy as np
from scipy import ndimage as ndi
from analysis.sbref.runner import config
from analysis.sharedreward.inputs import digest
from noscflow.config import checksum, read, require, save
from noscflow.metrics import anatomy_grid, itk_matrices, keep_frames, pull_chain, resample
from noscflow.platform import apptainer


def grid_matches(a, b):
    return a.shape[:3] == b.shape[:3] and np.allclose(a.affine, b.affine, atol=1e-4, rtol=0)


def volume(path, grid, values):
    img = nb.Nifti1Image(values, grid[1])
    img.header.set_xyzt_units("mm")
    img.set_sform(grid[1], code=2)
    nb.save(img, path)
    return str(path)


def validate_native(data):
    image = nb.load(data["echo2"])
    n = data["n_frames"]
    require(
        image.ndim == 4
        and image.shape[3] == n
        and image.header.get_xyzt_units()[1] in {"sec", "unknown"}
        and np.isclose(image.header.get_zooms()[3], data["tr_s"], atol=1e-5, rtol=0)
        and np.isclose(
            read(data["echo2_json"])["EchoTime"], data["echo_time_s"], atol=1e-7, rtol=0
        ),
        "Wrong native frame count, TR or echo time",
    )
    mask = nb.load(data["mask"])
    require(mask.ndim == 3 and grid_matches(mask, image), "Invalid native mask grid")
    motion = itk_matrices(data["motion"])
    require(len(motion) == n and np.isfinite(motion).all(), "Invalid motion history")
    require(nb.load(data["field"]).shape[3:] == (n,), "Missing dynamic field frames")
    keep = keep_frames(data["confounds"], n)
    skip = int(np.count_nonzero(~keep))
    require(np.array_equal(keep, np.arange(n) >= skip), "Noninitial nonsteady frames")
    return image, skip


def native_mean(folder, data):
    """No SBRef intensities or reference-specific spatial masks enter this image."""
    image, skip = validate_native(data)
    signal = image.get_fdata(dtype=np.float32, caching="unchanged")[..., skip:]
    require(np.isfinite(signal).all(), "Nonfinite corrected echo 2")
    mean = signal.mean(axis=3, dtype=np.float64).astype(np.float32)
    support = (mean > 0) & (np.ptp(signal, axis=3) > 0)
    require(support.sum() > 2 and np.ptp(mean[support]) > 0, "No varying echo 2 signal")
    grid = image.shape[:3], image.affine
    return {
        "mask": volume(folder / "support.nii.gz", grid, support.astype(np.uint8)),
        "mean": volume(folder / "mean.nii.gz", grid, mean),
    }


def combine(folder, data, echoes, lock_fd):
    """Recompute only optimal combination on motion- and distortion-corrected echoes."""
    image, skip = validate_native(data)
    times = echoes["echo_times_s"]
    files = list(map(Path, echoes["paths"]))
    require(
        len(files) == len(times) == len(echoes["json"]) == 4
        and all(np.diff(times) > 0)
        and len({f.parent for f in files}) == 1,
        "Expected four ordered echoes from a single native series",
    )
    for path, te, meta in zip(files, times, echoes["json"]):
        other = nb.load(path)
        require(
            other.shape == image.shape
            and grid_matches(image, other)
            and np.isclose(other.header.get_zooms()[3], data["tr_s"], atol=1e-5, rtol=0)
            and np.isclose(read(meta)["EchoTime"], te, atol=1e-7, rtol=0),
            f"Incompatible echo {path.name}",
        )
    require(
        os.path.samefile(data["echo2"], files[1]) or checksum(data["echo2"]) == checksum(files[1]),
        "Different native echo 2",
    )
    # Match the two-voxel ball dilation and T2SMap arguments in fMRIPrep 26.0.0rc1.
    mask = np.asarray(nb.load(data["mask"]).dataobj)
    require(np.isfinite(mask).all() and mask.any(), "Invalid combination mask")
    ball = sum(v**2 for v in np.ogrid[-2:3, -2:3, -2:3]) <= 4
    dilated = ndi.binary_dilation(mask > 0, structure=ball)
    volume(folder / "dilated.nii.gz", (mask.shape, image.affine), dilated.astype(np.uint8))
    args = [
        "t2smap",
        "-d",
        *("/echoes/" + f.name for f in files),
        "-e",
        *map(str, times),
        "--mask",
        "/work/dilated.nii.gz",
        "--fittype",
        "curvefit",
    ]
    if skip:
        args.extend(["--exclude", f"0:{skip}"])
    args.append("--interpolate-failing-voxels")
    c = config()
    c["resources"]["omp"] = 1
    cmd = apptainer(c, "exec", [(files[0].parent, "/echoes", "ro"), (folder, "/work", "rw")], args)
    save(folder / "combination.json", dict(args=args, skip=skip, mask=data["mask"]))
    with (folder / "t2smap.log").open("x") as log:
        subprocess.run(
            cmd,
            cwd=folder,
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
            pass_fds=(lock_fd,),
        )
    path = folder / "desc-optcom_bold.nii.gz"
    result = nb.load(path)
    require(
        result.shape == image.shape
        and grid_matches(image, result)
        and np.isclose(result.header.get_zooms()[3], data["tr_s"], atol=1e-5, rtol=0),
        "Combined native BOLD grid, TR or frame count changed",
    )
    values = np.asarray(result.dataobj, dtype=np.float32)
    require(
        np.isfinite(values).all() and np.ptp(values[..., skip]) > 0, "Invalid optimal combination"
    )
    return {"bold": str(path)}


@lru_cache(maxsize=8)
def target(t1, mask, dseg, key):
    # Include file stamps in key to avoid caching a changed anatomical grid.
    grid, brain, _, _ = anatomy_grid(dict(t1=t1, mask=mask, dseg=dseg))
    return grid, brain


def check_registration(data, reg):
    require(
        data["prefix"] == reg["prefix"] and data["n_frames"] == reg["n_frames"],
        "Registration refers to another run",
    )
    ref = nb.load(reg["ref"])
    require(
        ref.ndim == 3 and grid_matches(ref, nb.load(data["echo2"])), "Run reference grid mismatch"
    )
    if not os.path.samefile(data["motion"], reg["motion"]):
        lhs, rhs = (itk_matrices(d["motion"]) for d in (data, reg))
        require(
            lhs.shape == rhs.shape and np.allclose(lhs, rhs, atol=1e-5, rtol=0),
            "Motion transforms differ",
        )
    for role in ("hmc_ref", "field"):
        a, b = data[role], reg[role]
        if os.path.samefile(a, b):
            continue
        # Recompression can change bytes without changing voxel values.
        x, y = nb.load(a), nb.load(b)
        require(
            x.shape == y.shape
            and grid_matches(x, y)
            and np.array_equal(x.get_fdata(dtype=np.float32), y.get_fdata(dtype=np.float32)),
            f"Registration has different {role} data",
        )
    pull = pull_chain(reg["chain"])
    require(np.isfinite(pull).all() and np.linalg.matrix_rank(pull) == 4, "Invalid registration")
    return pull


def project(folder, data, reg, native, frame_key):
    """Compose the physical T1w-to-run pull, then interpolate each 3D estimate once."""
    pull = check_registration(data, reg)
    anatomy = data["anatomy"]
    paths = [anatomy[k] for k in ("t1", "mask", "dseg")]
    grid, brain = target(*paths, digest([data["stamps"][p] for p in paths]))
    mask = nb.load(native["mask"])
    require(
        mask.ndim == 3 and grid_matches(mask, nb.load(data["echo2"])),
        "Native support grid mismatch",
    )
    support = np.asarray(mask.dataobj) > 0
    # Require the entire linear interpolation neighbourhood to be covered.
    covered = resample(support, mask.affine, grid, pull) >= 1 - 1e-6
    require((brain & covered).sum() > 2, "Empty T1w overlap")
    result = {
        "anatomical_mask": volume(folder / "brain.nii.gz", grid, brain.astype(np.uint8)),
        "mask": volume(folder / "support.nii.gz", grid, covered.astype(np.uint8)),
    }
    for name, path in native.items():
        if name == "mask":
            continue
        image = nb.load(path)
        require(image.ndim == 3 and grid_matches(image, mask), "Native map grid mismatch")
        values = resample(image.dataobj, image.affine, grid, pull)
        require(
            np.isfinite(values).all() and np.ptp(values[covered & brain]) > 0,
            f"No variation in projected {name}",
        )
        result[name] = volume(folder / (name + ".nii.gz"), grid, values)
    return dict(result, prefix=data["prefix"], condition=reg["condition"], frame_key=frame_key)
