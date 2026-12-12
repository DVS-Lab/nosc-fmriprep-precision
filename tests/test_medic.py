"""Opt-in real MEDIC estimation on a generated acquisition, independent of the Linux2 container."""

import os
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import nibabel as nib
import numpy as np

from noscflow.config import Run, save
from noscflow.dataset import b0_metadata
from noscflow.derivatives import field_products, project


@unittest.skipUnless(
    os.environ.get("NOSC_TEST_MEDIC") == "1",
    "set NOSC_TEST_MEDIC=1 with the pinned optional dependencies",
)
class MedicEstimation(unittest.TestCase):
    def test_dynamic_field_and_legacy_frame(self):
        from bids import BIDSLayout
        from sdcflows.fieldmaps import clear_registry
        from sdcflows.utils.wrangler import find_estimators
        from sdcflows.workflows.base import init_fmap_preproc_wf

        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            view = root / "bids"
            out = root / "derivative"
            r = Run("103", "01", "mid", 1)
            clear_registry()
            save(view / "dataset_description.json", {"Name": "generated", "BIDSVersion": "1.8.0"})
            folder = view / r.folder
            folder.mkdir(parents=True)
            x, y, z = np.mgrid[-1:1:32j, -1:1:32j, -1:1:32j]
            t = np.arange(16)
            brain = x * x + 1.2 * y * y + z * z < 0.72
            rng = np.random.default_rng(825)
            mags, phases, metadata = [], [], []
            for i, te in enumerate([0.014, 0.031, 0.049, 0.067], 1):
                mag = brain[..., None] * (220 * np.exp(-te / 0.05)) + rng.normal(3, 1, (32, 32, 32, 16))
                phase = (
                    2 * np.pi * te * (8 * x + 4 * y + z)[..., None]
                    + 0.05 * np.cos(t)
                    + rng.normal(0, 0.035, mag.shape)
                )
                phase = np.angle(np.exp(1j * phase))
                phase[~brain, :] = rng.uniform(-np.pi, np.pi, phase[~brain, :].shape)
                for part, array, paths in [("mag", np.maximum(mag, 0), mags), ("phase", phase, phases)]:
                    stem = f"{r.prefix}_echo-{i}_part-{part}_bold"
                    file = folder / (stem + ".nii.gz")
                    paths.append(str(file))
                    nib.save(
                        nib.Nifti1Image(array.astype("float32"), np.diag([3.0, 3.0, 3.0, 1.0])), file
                    )
                    md = {
                        "EchoTime": te,
                        "TotalReadoutTime": 0.0193,
                        "PhaseEncodingDirection": "j-",
                        "TaskName": "mid",
                        "RepetitionTime": 1.615,
                    }
                    if part == "phase":
                        md["Units"] = "rad"
                        metadata.append(str(folder / (stem + ".json")))
                    save(folder / (stem + ".json"), b0_metadata(md, r, part))
            estimates = find_estimators(layout=BIDSLayout(view, validate=False), subject=r.sub)
            wf = init_fmap_preproc_wf(
                estimators=estimates, omp_nthreads=1, output_dir=out, subject=r.sub
            )
            wf.base_dir = str(root / "work")
            for name in wf.list_node_names():
                if name.split(".")[-1].startswith("ds_"):
                    wf.get_node(name).interface.out_path_base = ""
            wf.run(plugin="Linear")
            verified = field_products(out, r, Path(mags[0]))
            prior = root / "prior"
            project(prior, [(out, verified[k]) for k in ("field", "field_ref")], "26.0.0rc1")
            self.assertEqual(len(list(prior.rglob("*.nii.gz"))), 2)
            if importlib.util.find_spec("fmriprep"):
                from fmriprep.utils.bids import collect_fmap_derivatives

                cache = collect_fmap_derivatives([prior], r.sub, r.ses)
                self.assertEqual(set(cache[r.field_id()]), {"fieldmap", "magnitude"})
            subprocess.run(
                [
                    str(Path(sys.executable).parent / "wk-medic"),
                    "--n-cpus",
                    "1",
                    "--magnitude",
                    *mags,
                    "--phase",
                    *phases,
                    "--metadata",
                    *metadata,
                    "--out-prefix",
                    str(root / "legacy"),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            legacy = nib.load(root / "legacy_fieldmaps.nii")
            reference = nib.load(verified["field"])
            self.assertEqual(legacy.shape, reference.shape)
            np.testing.assert_allclose(legacy.affine, reference.affine)
            first = np.asarray(legacy.dataobj[..., 0])
            self.assertTrue(np.isfinite(first).all() and np.ptp(first) > 0)
            clear_registry()
