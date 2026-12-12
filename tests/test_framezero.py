"""Static MEDIC frame verification, including scaled Linux2 fieldmaps."""

import tempfile
import unittest
from pathlib import Path

import nibabel as nb
import numpy as np

from noscflow.run import verify_frame_zero


class FrameZeroTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        # The failing sub-103 field's NIfTI scaling, over all uint16 codes.
        self.slope = 0.005125789903104305
        self.intercept = -95.98323059082031
        self.codes = np.arange(65536, dtype=np.uint16).reshape(64, 32, 32)
        volumes = np.stack((self.codes, self.codes[::-1]), axis=-1)
        image = nb.Nifti1Image(volumes, np.eye(4))
        image.header.set_slope_inter(self.slope, self.intercept)
        nb.save(image, self.root / "fieldmaps.nii")
        self.src = nb.load(self.root / "fieldmaps.nii")
        self.fsl = self.codes.astype(np.float32) * np.float32(self.slope)
        self.fsl += np.float32(self.intercept)

    def output(self, values):
        nb.save(nb.Nifti1Image(values, np.eye(4)), self.root / "extract.nii.gz")
        return nb.load(self.root / "extract.nii.gz")

    def test_both_float32_decodings_and_singleton_time_axis(self):
        expected = self.src.dataobj[..., 0]
        self.assertFalse(np.allclose(self.fsl, expected))
        verify_frame_zero(self.src, self.output(self.fsl), "fieldmap")
        rounded = expected.astype(np.float32)
        verify_frame_zero(self.src, self.output(rounded[..., None]), "fieldmap")
        mixed = self.fsl.copy()
        mixed[::2] = rounded[::2]
        self.assertFalse(np.array_equal(mixed, self.fsl))
        self.assertFalse(np.array_equal(mixed, rounded))
        verify_frame_zero(self.src, self.output(mixed), "fieldmap")

    def test_wrong_frame_or_changed_voxel_rejected(self):
        shifted = self.fsl.copy()
        shifted.flat[0] = self.fsl.flat[1]
        one_ulp = self.fsl.copy()
        one_ulp.flat[0] = np.nextafter(one_ulp.flat[0], np.float32(0))
        for bad in (self.fsl[::-1], shifted, one_ulp):
            with self.assertRaisesRegex(ValueError, "fieldmap frame-zero value mismatch"):
                verify_frame_zero(self.src, self.output(bad), "fieldmap")

    def test_magnitude_must_match_exactly(self):
        mag = nb.Nifti1Image(self.codes[..., None], np.eye(4))
        verify_frame_zero(mag, self.output(self.codes), "magnitude")
        with self.assertRaisesRegex(ValueError, "magnitude frame-zero value mismatch"):
            verify_frame_zero(self.src, self.output(self.fsl), "magnitude")

    def test_shape_and_affine(self):
        for bad in (self.fsl[1:], np.stack([self.fsl, self.fsl], axis=-1)):
            with self.assertRaisesRegex(ValueError, "shape mismatch"):
                verify_frame_zero(self.src, self.output(bad), "fieldmap")
        wrong_grid = self.output(self.fsl)
        wrong_grid.affine[0, 3] = 1
        with self.assertRaisesRegex(ValueError, "affine mismatch"):
            verify_frame_zero(self.src, wrong_grid, "fieldmap")

    def test_nonfinite_input_or_output(self):
        bad = self.fsl.copy()
        bad.flat[1] = np.nan
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            verify_frame_zero(self.src, self.output(bad), "fieldmap")
        bad.flat[1] = np.inf
        invalid = nb.Nifti1Image(bad[..., None], np.eye(4))
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            verify_frame_zero(invalid, self.output(self.fsl), "fieldmap")
