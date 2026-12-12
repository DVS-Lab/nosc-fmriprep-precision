"""Optional checks with the pinned upstream Python libraries; no external neuroimaging binaries."""

import importlib.util
import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path

import nibabel as nib
import numpy as np

from noscflow.config import ROOT, Run, read, save
from noscflow.platform import fmriprep_args
from noscflow.dataset import b0_metadata
from noscflow.metrics import itk_matrices


@unittest.skipUnless(importlib.util.find_spec("fmriprep"), "optional tagged fMRIPrep parser")
class ReleaseParser(unittest.TestCase):
    def test_every_condition_and_cache_in_the_tagged_parser(self):
        from fmriprep.cli.parser import _build_parser

        c = read(ROOT / "config/pilot.json")
        with patch("fmriprep.cli.version.check_latest", return_value=None), patch(
            "fmriprep.cli.version.is_flagged", return_value=(False, None)
        ):
            parser = _build_parser()
        with tempfile.TemporaryDirectory() as tmp:
            license_file = Path(tmp) / "license.txt"
            license_file.touch()
            anat = fmriprep_args(c, "103", "anatomy")
            anat[0] = tmp
            anat[anat.index("--fs-license-file") + 1] = str(license_file)
            self.assertFalse(parser.parse_args(anat).run_reconall)
            for cond in c["conditions"]:
                for level in ("minimal", "full"):
                    argv = fmriprep_args(c, "103", level, cond, cache=True)
                    argv[0] = tmp
                    argv[argv.index("--fs-license-file") + 1] = str(license_file)
                    options = parser.parse_args(argv)
                    self.assertFalse(options.run_reconall)
                    self.assertIn("bbr", options.force)
                    self.assertEqual(
                        options.derivatives, {"anat": Path("/anat"), "prior": Path("/prior")}
                    )
                    self.assertEqual(options.bold_coreg_level, cond["coreg"])
                    self.assertEqual(options.level, level)

    def test_registration_graph_uses_flirt_and_tissue_segmentation(self):
        from fmriprep.workflows.bold.registration import init_bold_reg_wf

        wf = init_bold_reg_wf(
            freesurfer=False,
            use_bbr=True,
            bold2anat_dof=6,
            bold2anat_init="t1w",
            mem_gb=1,
            omp_nthreads=4,
        )
        fsl = wf.get_node("fsl_bbr_wf")
        self.assertEqual(fsl.get_node("wm_mask").inputs.label, 2)
        self.assertEqual(fsl.get_node("flt_bbr").inputs.cost_func, "bbr")
        self.assertEqual(fsl.get_node("metadata").inputs.in1["GeneratedBy"][0]["Name"], "flirt")
        self.assertIs(fsl.get_node("outputnode").inputs.fallback, False)


@unittest.skipUnless(importlib.util.find_spec("nitransforms"), "optional release-matched NiTransforms")
class TransformAgreement(unittest.TestCase):
    def test_read_nitransforms_series(self):
        import nitransforms as nt
        from scipy.spatial.transform import Rotation

        a = np.eye(4)
        a[:3, :3] = Rotation.from_euler("xyz", [0.13, -0.25, 0.06]).as_matrix()
        a[:3, 3] = [6.0, -2.0, 8.0]
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "hmc.txt"
            nt.linear.LinearTransformsMapping([np.eye(4), a]).to_filename(f, fmt="itk")
            np.testing.assert_allclose(itk_matrices(f), [np.eye(4), a], atol=1e-6)


@unittest.skipUnless(
    importlib.util.find_spec("sdcflows") and importlib.util.find_spec("bids"),
    "optional release-matched SDCflows/PyBIDS",
)
class Discovery(unittest.TestCase):
    def test_dynamic_and_static_estimator_selection(self):
        from bids import BIDSLayout
        from sdcflows.fieldmaps import clear_registry
        from sdcflows.utils.wrangler import find_estimators
        from niworkflows.utils.bids import collect_data

        for static in (False, True):
            clear_registry()
            with tempfile.TemporaryDirectory() as temp:
                root = Path(temp)
                save(root / "dataset_description.json", {"Name": "test", "BIDSVersion": "1.8.0"})
                r = Run("103", "01", "mid", 1)
                (root / r.folder).mkdir(parents=True)
                for i in range(1, 5):
                    for part in ["mag"] if static else ["mag", "phase"]:
                        stem = r.prefix + f"_echo-{i}_part-{part}_bold"
                        meta = dict(
                            EchoTime=0.013 * i,
                            TotalReadoutTime=0.021,
                            PhaseEncodingDirection="j-",
                            RepetitionTime=1.5,
                        )
                        if static:
                            meta["B0FieldSource"] = r.field_id(True)
                        else:
                            meta = b0_metadata(meta, r, part)
                        save(root / r.folder / (stem + ".json"), meta)
                        nib.save(
                            nib.Nifti1Image(np.ones((5, 6, 7, 12), dtype="int16"), np.eye(4)),
                            root / r.folder / (stem + ".nii.gz"),
                        )
                if static:
                    fmap = root / r.folder.parent / "fmap"
                    fmap.mkdir()
                    for suffix in ["fieldmap", "magnitude"]:
                        name = f"sub-103_ses-01_acq-mid_run-1_{suffix}"
                        nib.save(
                            nib.Nifti1Image(np.ones((5, 6, 7), dtype="int16"), np.eye(4)),
                            fmap / (name + ".nii.gz"),
                        )
                        if suffix == "fieldmap":
                            save(
                                fmap / (name + ".json"),
                                dict(Units="Hz", B0FieldIdentifier=r.field_id(True)),
                            )
                layout = BIDSLayout(root, validate=False)
                groups = collect_data(layout, "103")[0]["bold"]
                self.assertEqual([len(row) for row in groups], [4])
                est = find_estimators(layout=layout, subject="103", no_medic=static)
                self.assertEqual(len(est), 1)
                self.assertEqual(est[0].method.name, "MAPPED" if static else "MEDIC")
                self.assertEqual(len(est[0].sources), 2 if static else 8)
                self.assertEqual(est[0].bids_id, layout.get_metadata(groups[0][0])["B0FieldSource"])
        clear_registry()
