"""Frozen sampling, paired evaluation and physical transform checks."""

from __future__ import annotations

import hashlib
from pathlib import Path

import nibabel as nb
import numpy as np
from scipy import ndimage as ndi

from analysis.transfer import images, inputs
from analysis.validation.maps import gradient_rank
from noscflow.config import checksum, read, require
from noscflow.metrics import anatomy_grid, displacement_mm, pull_chain, resample

SIZES = (1, 5, 10, 20, 50, 100)
BLOCKS = ("early", "late")
KEYS = tuple(f"{side}_{n:03d}" for n in SIZES for side in BLOCKS)


def frame_plan(prefix, n_frames, skip):
    """Zero-based original frame IDs. Nested samples spread across each block."""
    width = SIZES[-1]
    require(skip >= 0 and n_frames - skip >= 2 * width + 20, "Insufficient separated frames")
    # Start at one run-specific phase. Add equally spaced frames within each
    # stratum before filling the remaining positions. Never select by signal.
    phase = int(hashlib.sha256(prefix.encode()).hexdigest()[:8], 16) % width
    order = [
        (i + j + phase) % width
        for j in (0, 10, 5, 15, 2, 7, 12, 17, 4, 14)
        for i in range(0, 100, 20)
    ]
    order.extend(sorted(set(range(width)) - set(order)))
    blocks = {"early": skip, "late": n_frames - width}
    return {
        "skip": skip,
        "gap": n_frames - skip - 2 * width,
        "evaluation": {side: list(range(start, start + width)) for side, start in blocks.items()},
        "references": {
            f"{side}_{n:03d}": sorted(start + i for i in order[:n])
            for n in SIZES
            for side, start in blocks.items()
        },
    }


def resolve(ctx, prefix):
    require(ctx.inventory[prefix]["role"] == "held-out", f"Unexpected evaluation run {prefix}")
    return dict(
        data=inputs.resolve(ctx, prefix),
        echoes=inputs.echoes(ctx, prefix),
        controls={k: inputs.registration(ctx, prefix, k) for k in ("A", "D")},
    )


def prepare(folder, data, echoes):
    """Use full-A saved corrected echoes, keeping volume identities before any averaging."""
    second, skip = images.validate_native(data)
    first = nb.load(echoes["paths"][0])
    times = echoes["echo_times_s"]
    require(
        len(times) == 4
        and 0 < times[0] < times[1]
        and np.isclose(times[1], data["echo_time_s"], atol=1e-7, rtol=0)
        and np.isclose(read(echoes["json"][0])["EchoTime"], times[0], atol=1e-7, rtol=0)
        and first.shape == second.shape
        and images.grid_matches(first, second)
        and np.isclose(first.header.get_zooms()[3], data["tr_s"], atol=1e-5, rtol=0)
        and (
            Path(echoes["paths"][1]).samefile(data["echo2"])
            or checksum(echoes["paths"][1]) == checksum(data["echo2"])
        ),
        "Wrong native echo series, grid or acquisition timing",
    )
    plan = frame_plan(data["prefix"], data["n_frames"], skip)
    grid = first.shape[:3], first.affine
    signal = first.get_fdata(dtype=np.float32, caching="unchanged")
    for key, frames in plan["references"].items():
        ref = signal[..., frames].mean(axis=-1, dtype=np.float64).astype("f4")
        require(np.isfinite(ref).all() and np.ptp(ref) > 0, f"Invalid reference {key}")
        images.volume(folder / f"{key}.nii.gz", grid, ref)
    del signal
    signal = second.get_fdata(dtype=np.float32, caching="unchanged")
    for side, frames in plan["evaluation"].items():
        block = signal[..., frames[0] : frames[-1] + 1]
        mean = block.mean(axis=-1, dtype=np.float64).astype("f4")
        mask = (mean > 0) & (np.ptp(block, axis=-1) > 0)
        require(
            np.isfinite(mean).all() and mask.any() and np.ptp(mean[mask]) > 0,
            f"Invalid evaluation block {side}",
        )
        images.volume(folder / f"{side}_test.nii.gz", grid, mean)
        images.volume(folder / f"{side}_mask.nii.gz", grid, mask.astype("u1"))
    return plan


def evaluate(folder, data, controls):
    grid, brain, boundary, _ = anatomy_grid(data["anatomy"])
    pulls = {k: images.check_registration(data, controls[k]) for k in ("A", "D")}
    for key in KEYS:
        matrix = pull_chain([folder / f"{key}.txt"])
        rot = matrix[:3, :3]
        require(
            np.isfinite(matrix).all()
            and np.linalg.det(rot) > 0
            and np.allclose(rot.T @ rot, np.eye(3), atol=1e-3),
            f"Unexpected nonrigid registration {key}",
        )
        pulls[key] = matrix

    # Intersection across both test images and all mappings. The masks
    # describe measurable echo-2 signal, never the reference being tested.
    means = {}
    source = nb.load(data["echo2"])
    masks = []
    for side in BLOCKS:
        image, mask = (nb.load(folder / f"{side}_{k}.nii.gz") for k in ("test", "mask"))
        require(
            all(a.ndim == 3 and images.grid_matches(a, source) for a in (image, mask)),
            "Wrong test image grid",
        )
        means[side] = np.asarray(image.dataobj)
        masks.append(np.asarray(mask.dataobj) > 0)
    native = np.logical_and.reduce(masks)
    common = np.ones(brain.shape, dtype=bool)
    coverage = {}
    for key, pull in pulls.items():
        valid = resample(native, source.affine, grid, pull) >= 1 - 1e-6
        coverage[key] = float(ndi.binary_erosion(valid)[boundary].mean())
        common &= valid
    usable = int(ndi.binary_erosion(common)[boundary].sum())
    require(usable > 0 and (common & brain).any(), "No shared anatomical support")
    images.volume(folder / "common.nii.gz", grid, common.astype("u1"))

    def score(side, key):
        projected = resample(means[side], source.affine, grid, pulls[key])
        value = gradient_rank(projected, common, brain, boundary)
        require(value is not None and np.isfinite(value), f"Undefined boundary score {side} {key}")
        return value * 100

    rows = []
    for side, other in (BLOCKS, BLOCKS[::-1]):
        baseline, full = score(side, "A"), score(side, "D")
        for n in SIZES:
            own, held = f"{side}_{n:03d}", f"{other}_{n:03d}"
            same, cross = score(side, own), score(side, held)
            rows.append(
                dict(
                    run=data["prefix"],
                    test=side,
                    train=other,
                    frames=n,
                    sbref=baseline,
                    full_D=full,
                    disjoint=cross,
                    overlap=same,
                    disjoint_minus_sbref=cross - baseline,
                    overlap_minus_disjoint=same - cross,
                    full_D_minus_sbref=full - baseline,
                    split_rms_mm=displacement_mm(pulls[own], pulls[held], brain, grid[1]),
                    boundary_voxels=usable,
                    boundary_fraction=usable / int(boundary.sum()),
                )
            )
    return {"rows": rows, "coverage": coverage, "pulls": {k: v.tolist() for k, v in pulls.items()}}
