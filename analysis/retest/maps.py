"""Sample the original independent masks using anatomical geometry shared by every strategy."""

from pathlib import Path
import os
import subprocess
import nibabel as nb
import numpy as np
from scipy import ndimage as ndi

from analysis.sbref.runner import config
from analysis.transfer.images import volume
from analysis.validation import sources
from noscflow.config import checksum, require, save
from noscflow.engine import stamps
from noscflow.metrics import anatomy_grid, load_on
from noscflow.platform import apptainer, invoke
from . import assets


def atlas():
    brs = nb.load(assets.asset(assets.BRS))
    grid = brs.shape, brs.affine
    # Match the project's Linear + 0.6 threshold resampling of the binary mask.
    lookup = dict(
        NAcc=load_on(assets.asset(assets.NACC), grid) >= 0.6,
        BRS=np.asarray(brs.dataobj, dtype=float),
    )
    for name, source in (("Cortical", assets.CORT), ("VS_Imanova", assets.VS)):
        image = nb.load(assets.asset(source))
        require(image.shape == grid[0] and np.allclose(image.affine, grid[1]), "Wrong atlas grid")
        lookup[name] = np.asarray(image.dataobj) > 0.5
    require(all(a.any() and np.isfinite(a).all() for a in lookup.values()), "Invalid atlas")
    return grid, lookup


def scaled_voxels(grid):
    shape, affine = grid
    mat = np.diag([*nb.affines.voxel_sizes(affine), 1.0])
    if np.linalg.det(affine[:3, :3]) > 0:
        mat[0, 3] = mat[0, 0] * (shape[0] - 1)
        mat[0, 0] *= -1
    return mat


def world_map(matrix, source, target):
    return (
        target[1]
        @ np.linalg.inv(scaled_voxels(target))
        @ matrix
        @ scaled_voxels(source)
        @ np.linalg.inv(source[1])
    )


def to_anatomy(folder, receipt, standard, grid):
    """Where each study-MNI voxel samples the participant's T1w, in RAS mm."""
    folder.mkdir(parents=True)
    require(receipt["status"] == "completed", "Missing anatomical receipt")
    anatomy = receipt["product"]["anatomy"]
    tgrid, brain, _, _ = anatomy_grid(anatomy)
    t1 = load_on(anatomy["t1"], tgrid)
    target = volume(folder / "brain.nii.gz", tgrid, np.where(brain, t1, 0).astype("f4"))
    paths = [
        Path(p)
        for p in receipt["files"]
        if p.endswith("_from-T1w_to-MNI152NLin6Asym_mode-image_xfm.h5")
    ]
    require(len(paths) <= 1, "Ambiguous existing normalization")
    if paths:
        # A continuous physical-coordinate image permits one interpolation of each z map.
        coords = nb.affines.apply_affine(tgrid[1], np.stack(np.indices(tgrid[0]), axis=-1))
        data = np.concatenate([coords, brain[..., None]], axis=-1).astype("f4")
        volume(folder / "coordinates.nii.gz", tgrid, data)
        volume(folder / "study.nii.gz", grid, np.zeros(grid[0], "f4"))
        c = config()
        c["resources"]["omp"] = 1
        bindings = [(folder, "/work", "rw"), (paths[0], "/subject.h5", "ro")]
        invoke(
            apptainer(
                c,
                "exec",
                bindings,
                [
                    "antsApplyTransforms",
                    "-d",
                    "3",
                    "-e",
                    "3",
                    "-i",
                    "coordinates.nii.gz",
                    "-r",
                    "study.nii.gz",
                    "-t",
                    "/subject.h5",
                    "-n",
                    "Linear",
                    "-o",
                    "locations.nii.gz",
                ],
            ),
            folder / "anat.log",
        )
        data = nb.load(folder / "locations.nii.gz").get_fdata()
        require(data.shape == (*grid[0], 4) and np.isfinite(data).all(), "Invalid coordinate warp")
        xyz = data[..., :3]
        valid = data[..., 3] > 0.5
        method = "verified T1w to MNI152NLin6Asym warp"
        transform = paths[0]
    else:
        # T1w-only cohort. Fit a single anatomy-only affine per person.
        standard_img = nb.load(standard)
        std = standard_img.shape, standard_img.affine
        transform = folder / "mni_to_t1.mat"
        with (folder / "anat.log").open("w") as log:
            subprocess.run(
                [
                    str(standard.parents[2] / "bin/flirt"),
                    "-in",
                    standard,
                    "-ref",
                    target,
                    "-cost",
                    "normmi",
                    "-dof",
                    "12",
                    "-omat",
                    transform,
                ],
                check=True,
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        matrix = world_map(np.loadtxt(transform), std, tgrid)
        require(
            np.isfinite(matrix).all() and np.linalg.det(matrix[:3, :3]) > 0, "Invalid MNI affine"
        )
        xyz = nb.affines.apply_affine(matrix @ grid[1], np.stack(np.indices(grid[0]), axis=-1))
        valid = load_on(anatomy["mask"], grid, matrix, 0) > 0
        method = "exploratory 12-parameter standard-to-T1w anatomical FLIRT"
    expected = load_on(standard, grid, order=0) > 0
    dice = 2 * int((valid & expected).sum()) / int(valid.sum() + expected.sum())
    require(dice >= 0.8, f"Low whole-brain overlap for {folder.name} ({dice:.3f})")
    info = dict(method=method, dice=dice, transform=checksum(transform))
    save(folder / "placement.json", info)
    volume(folder / "mapped-brain.nii.gz", grid, valid.astype("u1"))
    return xyz, valid, info


def load(fit, z, audit):
    # FEAT generated the z image beside its verified COPE. Z was not in the old receipt.
    cope = Path(fit[f"cope{z}"])
    path = cope.with_name(f"zstat{z}.nii.gz")
    before = stamps([path])
    image = nb.load(path)
    mask = nb.load(fit["mask"])
    ref = nb.load(cope)
    require(
        image.ndim == 3
        and all(
            a.shape == image.shape and np.allclose(a.affine, image.affine, atol=1e-4)
            for a in (ref, mask)
        ),
        f"Invalid FEAT grid {path}",
    )
    values = image.get_fdata(dtype=np.float32)
    support = np.asarray(mask.dataobj) > 0
    require(
        np.isfinite(values).all() and support.any() and np.ptp(values[support]) > 0,
        "Invalid FEAT z map",
    )
    audit.append(dict(path=str(path), sha256=checksum(path)))
    require(stamps([path]) == before, "Z image changed")
    return values, support, image.affine


def project(image, transform, xyz, valid):
    values, mask, affine = image
    vox = nb.affines.apply_affine(np.linalg.inv(affine) @ transform, xyz[valid]).T

    def sample(volume):
        return ndi.map_coordinates(volume.astype("f4", copy=False), vox, order=1, prefilter=False)

    result = np.zeros(valid.shape, dtype="f4")
    ok = np.zeros_like(valid)
    result[valid] = sample(values)
    ok[valid] = sample(mask) >= 1 - 1e-6
    return result, ok


def extract(projected, atlas_data):
    """One intersection across all methods and both nuisance models, independently per run."""
    grid, masks = atlas_data
    common = np.logical_and.reduce([area for _, area in projected.values()])
    quality = {"brain_voxels": int(common.sum())}
    require(quality["brain_voxels"] > 10, "No common mask")
    for name, mask in masks.items():
        if name != "BRS":
            quality[name + "_fraction"] = float(common[mask].mean())
            require((common & mask).sum() >= 5, f"Inadequate coverage {name}")
    signature = masks["BRS"][common]
    sigma = 5 / np.sqrt(8 * np.log(2)) / nb.affines.voxel_sizes(grid[1])
    weights = ndi.gaussian_filter(common.astype("f4"), sigma)
    output = {}
    for key, (raw, _) in projected.items():
        blur = ndi.gaussian_filter(np.where(common, raw, 0), sigma)
        for variant, z in (
            ("native_fit", raw),
            ("post_z_5mm", np.divide(blur, weights, out=np.zeros_like(blur), where=weights > 0)),
        ):
            value = {"BRS": float(np.corrcoef(z[common], signature)[0, 1])}
            for label, mask in masks.items():
                if label != "BRS":
                    selected = z[mask & common & (z != 0)]
                    require(selected.size > 0, f"Empty {label}")
                    value[label] = float(selected.mean(dtype=float))
            require(all(np.isfinite(list(value.values()))), "Undefined extracted score")
            output[key, variant] = value
    return output, quality
