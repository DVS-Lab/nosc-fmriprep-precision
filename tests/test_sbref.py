"""Verify the raw echo identity and actual reference recorded by fMRIPrep."""

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from analysis.sbref.check import SBREF_FILTER, expected_sbref, verify_sbref
from noscflow.config import Run, read, save
from noscflow.derivatives import sidecar


class SBRefTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.view = Path(temp.name) / "bids"
        self.run = Run("103", "01", "mid", 1)
        self.folder = self.view / self.run.folder
        self.folder.mkdir(parents=True)
        self.ref = Path(temp.name) / (self.run.prefix + "_space-run_boldref.nii.gz")
        self.hmc = (
            f"bids:prior:{self.run.folder}/{self.run.prefix}_space-orig_desc-hmc_boldref.nii.gz"
        )

    def stage(self, tagged=False):
        for i in range(1, 5):
            stem = f"{self.run.prefix}_echo-{i}_"
            file = self.folder / (stem + ("part-mag_" if tagged else "") + "sbref.nii.gz")
            file.write_bytes(b"image")
            tag = "ImageType" if tagged else "ImageTypeText"
            save(sidecar(file), {"EchoTime": 0.01 * i, tag: ["ORIGINAL", "M", f"TE{i}"]})
            save(self.folder / (stem + "part-mag_bold.json"), {"EchoTime": 0.01 * i})
        suffix = "part-mag_sbref.nii.gz" if tagged else "sbref.nii.gz"
        return self.folder / f"{self.run.prefix}_echo-1_{suffix}"

    def check(self, reference, *images):
        save(
            sidecar(self.ref), {"Sources": [*images, "bids::fieldmap.nii.gz", "bids:prior:xfm.txt"]}
        )
        return verify_sbref(self.view, self.run, self.ref, reference)

    def test_untagged_acquisitions(self):
        self.assertEqual(json.loads(json.dumps(SBREF_FILTER)), {"sbref": {"part": ["mag", None]}})
        untagged = self.stage()
        self.assertEqual(expected_sbref(self.view, self.run), untagged)
        uri = "bids:raw:" + untagged.relative_to(self.view).as_posix()
        for method in ("mean-field", "first-field", "early-field", "static-first"):
            result = self.check(method, uri)
            self.assertEqual(
                result, {"used": True, "source": uri, "sidecar": str(sidecar(self.ref))}
            )
            json.dumps(result)

    def test_explicit_magnitude_and_phase_files(self):
        image = self.stage(tagged=True)
        phase = image.with_name(image.name.replace("-mag_", "-phase_"))
        phase.write_bytes(b"phase")
        self.assertEqual(expected_sbref(self.view, self.run), image)
        self.assertTrue(
            self.check("first-field", f"bids:raw:{self.run.folder}/{image.name}")["used"]
        )
        with self.assertRaisesRegex(ValueError, "expected SBRef"):
            self.check("first-field", f"bids:raw:{self.run.folder}/{phase.name}")

    def test_reject_duplicate_ambiguity_and_missing_echo(self):
        self.stage()
        self.stage(tagged=True)
        with self.assertRaisesRegex(ValueError, "Expected one"):
            expected_sbref(self.view, self.run)
        for f in self.folder.glob("*_part-mag_sbref.nii.gz"):
            f.unlink()
        next(self.folder.glob("*_echo-4_sbref.nii.gz")).unlink()
        with self.assertRaisesRegex(ValueError, "echo 4"):
            expected_sbref(self.view, self.run)

    def test_reject_unverified_magnitude_or_mismatched_echo_times(self):
        self.stage()
        metadata = next(self.folder.glob("*_echo-3_sbref.json"))
        original = read(metadata)
        for change in ({"ImageType": ["P"]}, {"ImageTypeText": ["PRIMARY"]}, {"EchoTime": 0.25}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                save(metadata, {**original, **change})
                expected_sbref(self.view, self.run)

    def test_reject_fallback_other_run_other_echo_or_mixed_sources(self):
        uri = "bids:raw:" + self.stage().relative_to(self.view).as_posix()
        for images in (
            (),
            (self.hmc,),
            (uri.replace("run-1", "run-2"),),
            (uri.replace("echo-1", "echo-2"),),
            (uri.replace("bids:raw:", "bids:prior:"),),
            (uri, self.hmc),
        ):
            with self.subTest(images=images), self.assertRaises(ValueError):
                self.check("mean-field", *images)

    def test_require_sidecar_and_sources(self):
        self.stage()
        with self.assertRaisesRegex(ValueError, "sidecar"):
            verify_sbref(self.view, self.run, self.ref, "mean-field")
        for invalid in ({}, {"Sources": "bad"}, {"Sources": [None]}):
            save(sidecar(self.ref), invalid)
            with self.assertRaisesRegex(ValueError, "Sources"):
                verify_sbref(self.view, self.run, self.ref, "first-field")

    def test_corrected_bold_records_motion_reference(self):
        uri = "bids:raw:" + self.stage().relative_to(self.view).as_posix()
        self.assertFalse(self.check("corrected-bold", self.hmc)["used"])
        for source in (uri, self.hmc.replace("run-1", "run-2")):
            with self.assertRaisesRegex(ValueError, "expected motion reference"):
                self.check("corrected-bold", source)

    @unittest.skipUnless(importlib.util.find_spec("fmriprep"), "optional tagged fMRIPrep parser")
    def test_release_parser_and_discovery_exclude_phase(self):
        from bids import BIDSLayout
        from fmriprep.cli.parser import _build_parser
        from fmriprep.workflows.bold.fit import _select_ref, get_sbrefs
        from niworkflows.utils.bids import collect_data

        save(self.view / "dataset_description.json", {"Name": "test", "BIDSVersion": "1.8.0"})
        expected = []
        for number in (1, 2):
            self.run = Run("103", "01", "mid", number)
            self.stage(tagged=number == 2)
            expected.append(expected_sbref(self.view, self.run))
            for echo in range(1, 5):
                stem = f"{self.run.prefix}_echo-{echo}_"
                (self.folder / (stem + "part-mag_bold.nii.gz")).touch()
                for suffix in ("part-phase_bold", "part-phase_sbref"):
                    (self.folder / (stem + suffix + ".nii.gz")).touch()
                    save(self.folder / (stem + suffix + ".json"), {"EchoTime": echo * 0.01})
        filters = self.view.parent / "filter.json"
        save(filters, SBREF_FILTER)
        with patch("fmriprep.cli.version.check_latest", return_value=None), patch(
            "fmriprep.cli.version.is_flagged", return_value=(False, None)
        ):
            args = [str(self.view), str(self.view.parent / "out"), "participant"]
            options = _build_parser().parse_args([*args, "--bids-filter-file", str(filters)])
        layout = BIDSLayout(self.view, validate=False)
        groups = collect_data(layout, "103", bids_filters=options.bids_filters)[0]["bold"]
        self.assertEqual([len(group) for group in groups], [4, 4])
        for files, first in zip(groups, expected):
            self.assertTrue(all(f.endswith("_part-mag_bold.nii.gz") for f in files))
            refs = get_sbrefs(files, options.bids_filters["sbref"], layout)
            self.assertEqual(
                refs, [str(first).replace("_echo-1_", f"_echo-{i}_") for i in range(1, 5)]
            )
            self.assertEqual(_select_ref(refs, ["fallback"]), str(first))
