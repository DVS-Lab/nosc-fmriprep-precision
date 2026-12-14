"""Independent Harvard–Oxford anatomical masks. Never fit to a functional result."""

from __future__ import annotations
import os
from pathlib import Path
import shutil
import subprocess
import xml.etree.ElementTree as ET

import nibabel as nb
import numpy as np

from analysis.sbref.runner import config
from analysis.transfer.images import volume
from noscflow.config import checksum, require
from noscflow.metrics import load_on
from noscflow.platform import apptainer
from . import maps, sources

# Select by exact XML label. The maximum-probability image uses index + 1.
LABELS = {
    "accumbens": ("Subcortical", ["Left Accumbens", "Right Accumbens"]),
    "medial_frontal": ("Cortical", ["Frontal Medial Cortex"]),
    "orbitofrontal": ("Cortical", ["Frontal Orbital Cortex"]),
    "ventral_temporal": (
        "Cortical",
        [
            "Temporal Fusiform Cortex, anterior division",
            "Temporal Fusiform Cortex, posterior division",
            "Temporal Occipital Fusiform Cortex",
        ],
    ),
}


def atlas(fsl, folder):
    data = fsl / "data"
    ref = data / "standard/MNI152_T1_2mm_brain.nii.gz"
    standard = nb.load(ref)
    files = [ref]
    for group, short in (("Cortical", "cort"), ("Subcortical", "sub")):
        xml = data / "atlases" / f"HarvardOxford-{group}.xml"
        lookup = {
            item.text.strip(): int(item.attrib["index"]) + 1 for item in ET.parse(xml).iter("label")
        }
        labels = data / "atlases/HarvardOxford" / f"HarvardOxford-{short}-maxprob-thr25-2mm.nii.gz"
        files.extend([xml, labels])
        image = nb.load(labels)
        require(
            image.shape == standard.shape and np.allclose(image.affine, standard.affine),
            "Harvard–Oxford and FSL standard grids differ",
        )
        values = np.asarray(image.dataobj)
        for name, (source, regions) in LABELS.items():
            if source != group:
                continue
            selected = np.isin(values, [lookup[k] for k in regions])
            require(selected.any(), f"Empty Harvard–Oxford label {name}")
            volume(folder / (name + ".nii.gz"), (image.shape, image.affine), selected.astype("u1"))
    volume(
        folder / "standard.nii.gz",
        (standard.shape, standard.affine),
        (np.asarray(standard.dataobj) > 0).astype("u1"),
    )
    return ref, {p.name: checksum(p) for p in files}


def anatomical_chain(receipt, c):
    """Only use a complete chain from the atlas coordinate system to this T1w."""

    def transform(space):
        paths = [
            Path(p)
            for p in receipt["files"]
            if p.endswith(f"_from-{space}_to-T1w_mode-image_xfm.h5")
        ]
        require(len(paths) <= 1, "Ambiguous T1w transforms for " + space)
        return paths

    direct = transform("MNI152NLin6Asym")
    if direct:
        return direct
    indirect = transform("MNI152NLin2009cAsym")
    bridge = (
        Path(c["paths"]["templateflow"])
        / "tpl-MNI152NLin2009cAsym"
        / "tpl-MNI152NLin2009cAsym_from-MNI152NLin6Asym_mode-image_xfm.h5"
    )
    if indirect and bridge.is_file() and bridge.stat().st_size > 1024:
        return [*indirect, bridge]
    return []


def map_masks(folder, fsl, standard, chain, config_data, allow_affine):
    target = folder / "brain.nii.gz"
    env = {**os.environ, "FSLDIR": str(fsl), "FSLOUTPUTTYPE": "NIFTI_GZ"}

    def run(command):
        with (folder / "atlas.log").open("a") as f:
            subprocess.run(
                command, cwd=folder, env=env, check=True, stdout=f, stderr=subprocess.STDOUT
            )

    if chain:
        for i, path in enumerate(chain):
            shutil.copyfile(path, folder / f"to-t1-{i}.h5")
        config_data["resources"]["omp"] = 1
    else:
        require(allow_affine, "No matching MNI152NLin6Asym-to-T1w warp. Atlas affine disabled.")
        # Fit just the template brain to the anatomical brain. No BOLD data enter this fit.
        run(
            [
                fsl / "bin/flirt",
                "-in",
                standard,
                "-ref",
                target,
                "-dof",
                "12",
                "-cost",
                "normmi",
                "-omat",
                "atlas.mat",
            ]
        )
        mat = np.loadtxt(folder / "atlas.mat")
        require(mat.shape == (4, 4) and np.linalg.det(mat[:3, :3]) > 0, "Invalid atlas affine")
    for name in ("standard", *LABELS):
        source, output = name + ".nii.gz", name + "-t1.nii.gz"
        shutil.copyfile(folder.parent / source, folder / source)
        if chain:
            transforms = [a for i in range(len(chain)) for a in ("-t", f"/work/to-t1-{i}.h5")]
            args = [
                "antsApplyTransforms",
                "-d",
                "3",
                "-i",
                "/work/" + source,
                "-r",
                "/work/brain.nii.gz",
                "-o",
                "/work/" + output,
                "-n",
                "NearestNeighbor",
                *transforms,
            ]
            run(apptainer(config_data, "exec", [(folder, "/work", "rw")], args))
        else:
            run(
                [
                    fsl / "bin/flirt",
                    "-in",
                    source,
                    "-ref",
                    target,
                    "-applyxfm",
                    "-init",
                    "atlas.mat",
                    "-interp",
                    "nearestneighbour",
                    "-out",
                    output,
                ]
            )


def prepare(out, metadata, issues, allow_affine):
    folder = out / "regions"
    folder.mkdir()
    fsl = Path(os.environ.get("FSLDIR", "/usr/local/fsl")).resolve()
    standard, files = atlas(fsl, folder)
    info = metadata["atlas"] = dict(
        files=files,
        version=(fsl / "etc/fslversion").read_text().strip(),
        labels=LABELS,
        participants={},
    )
    for person in config()["participants"]:
        sub = person["subject"]
        work = folder / sub
        work.mkdir()
        try:
            anat = maps.target(sub)
            receipt = sources.context().cohort[sub + ".anatomy"]
            c = config()
            chain = anatomical_chain(receipt, c)
            t1 = load_on(receipt["product"]["anatomy"]["t1"], anat.grid)
            volume(work / "brain.nii.gz", anat.grid, np.where(anat.brain, t1, 0).astype("f4"))
            map_masks(work, fsl, standard, chain, c, allow_affine)

            def valid_mask(name):
                image = nb.load(work / (name + "-t1.nii.gz"))
                require(
                    image.shape == anat.grid[0]
                    and np.allclose(image.affine, anat.grid[1], atol=1e-4),
                    "Wrong mapped atlas grid",
                )
                return np.asarray(image.dataobj) > 0.5

            template = valid_mask("standard")
            dice = 2 * int((template & anat.brain).sum()) / int(template.sum() + anat.brain.sum())
            require(dice >= 0.8, f"Mapped brain Dice {dice:.3f} below 0.8")
            masks = {k: valid_mask(k) & anat.brain for k in LABELS}
            require(all(v.sum() >= 10 for v in masks.values()), "Fewer than ten anatomical voxels")
            info["participants"][sub] = dict(
                method="existing" if chain else "exploratory_affine",
                transforms={p.name: checksum(p) for p in (chain or [work / "atlas.mat"])},
                dice=dice,
                voxels={k: int(v.sum()) for k, v in masks.items()},
            )
            overlay(work, t1, masks)
            anat.regions.update(masks)
        except (
            *sources.CATCH,
            subprocess.CalledProcessError,
            nb.filebasedimages.ImageFileError,
        ) as exc:
            issues.append([sub, "atlas", str(exc)])


def overlay(folder, t1, masks):
    """Private anatomical placement review, one independently selected slice per ROI."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(masks), figsize=(10, 3), layout="constrained")
    for ax, (name, mask) in zip(axes, masks.items()):
        z = mask.sum(axis=(0, 1)).argmax()
        ax.imshow(t1[:, :, z].T, origin="lower", cmap="gray")
        ax.contour(mask[:, :, z].T, levels=[0.5], colors=["#f99f38"], linewidths=1)
        ax.axis("off")
        ax.set_title(name.replace("_", " ").capitalize())
    fig.savefig(folder / "check-placement.png", dpi=180)
    plt.close(fig)
