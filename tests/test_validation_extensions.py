"""Regression coverage for secondary analyses with independent generated values."""

from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import nibabel as nb

from analysis.validation import diagnostics, exposure, legacy, regions, tables, maps, sources
from analysis.sharedreward.model import ACOMPCOR
from noscflow.config import Run, save
from noscflow.derivatives import sidecar
from noscflow.engine import stamps
from noscflow.metrics import anatomy_grid
from test_transfer_runner import fixture


class SecondaryTests(unittest.TestCase):
    def test_missing_nuisance_fit_preserves_expected_count(self):
        rows, issues = [], []
        prefix = "sub-101_ses-01_task-mid_run-1"
        frozen = {prefix: ("101", "01", "mid", "1", "held-out")}
        anatomy = maps.Anatomy(None, None, None, {"brain": None, "small": None})
        with TemporaryDirectory() as tmp, patch.object(
            diagnostics.report, "_frozen", return_value=(frozen, [])
        ), patch.object(
            diagnostics, "diagnose", side_effect=ValueError("missing fit")
        ), patch.object(
            maps, "target", return_value=anatomy
        ):
            diagnostics.diagnostics(None, Path(tmp), rows, issues)
        self.assertEqual(len(issues), 1)
        _, summary = tables.aggregate(rows)
        keys = {r["analysis"] for r in summary}
        self.assertEqual(keys, {"glm", "design", "glm_all_runs", "design_all_runs"})
        self.assertTrue(all(r["expected"] == 1 and r["observations"] == 0 for r in summary))

    def test_inventory_handles_numeric_omissions(self):
        base = Path("/fixture") / sources.sb.SOURCE
        job = sources.graph(sources.sb.config())[0]
        receipt = {"status": "completed", "product": {"unavailable_files": 2, "omitted": ["one"]}}
        with patch.object(
            sources, "optional", return_value={"analysis_signature": base.name}
        ), patch.object(sources, "graph", return_value=[job]), patch.object(
            sources, "verified_states", return_value={job.name: receipt}
        ):
            info = sources.preprocess(base)
        self.assertEqual(info["omissions"][job.name], {"unavailable_files": 2, "omitted": 1})

    def test_regional_rank_uses_common_brain_distribution(self):
        domain = np.ones((24, 24, 24), bool)
        edges = np.zeros_like(domain)
        edges[12, 2:-2, 2:-2] = True
        edges[2, 2:-2, 2:-2] = True
        region = np.indices(domain.shape)[0] > 8
        anat = maps.Anatomy(
            (domain.shape, np.eye(4)), domain, edges, {"brain": domain, "one": region}
        )
        image = maps.Image(
            (np.indices(domain.shape)[0] >= 12).astype(float), domain, "same", "same"
        )
        rows = []
        maps.alignment(
            rows, "sub-103_ses-01_task-mid_run-1", dict.fromkeys("ABCDEF", image), anat, {}
        )
        by_region = {
            r["region"]: r["value"]
            for r in rows
            if r["metric"] == "boundary_rank" and r["comparison"] == "A"
        }
        self.assertGreater(by_region["one"], by_region["brain"])

    def test_global_shift_and_spatially_opposed_change(self):
        shift = np.arange(5, dtype=float) - 2
        global_only = exposure.field_summary(shift[:, None] + np.array([10.0, 21.0, 7.0, 19.0]))
        self.assertAlmostEqual(global_only["global_sd_hz"], shift.std(ddof=1))
        self.assertAlmostEqual(global_only["local_rms_hz"], 0)
        opposed = shift[:, None] * np.array([1, -1, -1, 1])
        out = exposure.field_summary(opposed)
        self.assertEqual(out["global_sd_hz"], 0)
        self.assertAlmostEqual(out["local_rms_hz"], shift.std(ddof=1))
        opposed[1, 0] = np.nan
        with self.assertRaisesRegex(ValueError, "valid field"):
            exposure.field_summary(opposed)

    def test_known_motion_and_nonsteady_mask(self):
        field = np.indices((7, 6, 5, 4))[0].astype("f4")
        field[..., 1:] -= 1
        matrices = np.repeat(np.eye(4)[None], 4, axis=0)
        matrices[1:, 0, 3] = 1
        img = nb.Nifti1Image(field, np.eye(4))
        points = np.array([[1, 2, 3], [3, 2, 1], [6, 2, 3]])
        values = exposure.sample_fields(img, matrices, points, np.array([True, True, False, True]))
        np.testing.assert_array_equal(values[:, :2], np.tile([1.0, 3.0], (3, 1)))
        self.assertTrue(np.isnan(values[1:, -1]).all())

    def test_visit_weighting_and_constant_exposure(self):
        rows = []
        predictors = {}
        for sub, slope in (("101", 2), ("103", -3)):
            for i in (1, 2, 3):
                for run in (1, 2):
                    key = f"sub-{sub}_ses-0{i}_task-mid_run-{run}"
                    tables.observe(
                        rows,
                        key,
                        "repeatability",
                        "primary",
                        "cope7",
                        "brain",
                        "r",
                        "D-A",
                        slope * i / 100,
                    )
                    predictors[key] = ({}, {"mean_fd_mm": i, "frac_fd_gt_0p5": 0})
        result = exposure.associations(rows, predictors)
        pooled = {r["predictor"]: r for r in result if r["participant"] == "pooled"}
        self.assertAlmostEqual(pooled["mean_fd_mm"]["slope"], -0.005)
        self.assertEqual(pooled["mean_fd_mm"]["visits"], 6)
        self.assertEqual(pooled["mean_fd_mm"]["rho"], 0)
        self.assertIsNone(pooled["frac_fd_gt_0p5"]["rho"])

    def test_design_inflation_and_empty_task_ev(self):
        x = np.linalg.qr(np.random.default_rng(10).normal(size=(120, 10)))[0]
        ev = x[:, :3].copy()
        ev[:, 1] = 0
        components = x[:, 3:9].copy()
        components[:, 0] += ev[:, 0]
        c = np.array([[1, 0, 0]])
        d = np.column_stack((c, np.zeros((1, 6))))
        primary = (ev, c, ["motion"], ["a", "b"])
        compared = (np.column_stack((ev, components)), d, ["motion", *ACOMPCOR], ["a", "b"])
        assoc, ratios = diagnostics.design_metrics(primary, compared, ["cope1"])
        self.assertAlmostEqual(ratios["cope1"], 2)
        self.assertIsNone(assoc[-1]["partial_r"])
        self.assertGreater(assoc[0]["joint_partial_r2"], 0.4)
        compared[0][1, 2] = 40.0
        with self.assertRaisesRegex(ValueError, "differ"):
            diagnostics.design_metrics(primary, compared, ["cope1"])

    def test_no_coordinate_system_substitution(self):
        with TemporaryDirectory() as tmp:
            cfg = {"paths": {"templateflow": tmp}}
            a = "sub-103_from-MNI152NLin2009cAsym_to-T1w_mode-image_xfm.h5"
            receipt = {"files": {a: []}}
            self.assertEqual(regions.anatomical_chain(receipt, cfg), [])
            b = a.replace("2009cAsym", "6Asym")
            receipt["files"][b] = []
            self.assertEqual(regions.anatomical_chain(receipt, cfg), [Path(b)])

    def test_static_source_recognition(self):
        r = Run("103", "01", "mid", 1)
        hmc = r.prefix + "_space-orig_desc-hmc_boldref.nii.gz"
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / r.folder
            path.mkdir(parents=True)
            for i in range(1, 5):
                stem = r.prefix + f"_echo-{i}_"
                nb.save(
                    nb.Nifti1Image(np.ones((2, 2, 2)), np.eye(4)), path / (stem + "sbref.nii.gz")
                )
                for suffix in ("sbref", "part-mag_bold"):
                    save(path / (stem + suffix + ".json"), dict(EchoTime=i * 0.01, ImageType=["M"]))
            mag = f"bids:raw:{r.folder}/{r.prefix}_echo-1_sbref.nii.gz"
            self.assertEqual(legacy.classify([mag], r, hmc, Path(tmp)), "magnitude_sbref")
            self.assertEqual(legacy.classify([hmc], r, hmc, Path(tmp)), "motion_reference")
            for invalid in (
                [hmc, mag],
                [mag.replace("1_sbref", "2_sbref")],
                [mag.replace("1_sbref", "1_part-phase_sbref")],
                [],
            ):
                with self.assertRaises(ValueError):
                    legacy.classify(invalid, r, hmc, Path(tmp))

    def test_static_audit_and_matched_echo_reject_unverified_changes(self):
        r = Run("103", "01", "sharedreward", 1)
        with TemporaryDirectory() as tmp:
            path = Path(tmp)
            data, _, reg = fixture(path / "data", dim=14)
            xfm = path / (r.prefix + "_from-run_to-T1w_desc-coreg_xfm.txt")
            field_xfm = path / (r.prefix + f"_from-run_to-{r.field_id(True)}_desc-fmap_xfm.txt")
            for name in (xfm, field_xfm):
                copyfile(reg["A"]["chain"][0], name)
            save(xfm.with_suffix(".json"), {"GeneratedBy": [{"Name": "flirt"}]})
            field = path / (
                f"sub-103_ses-01_fmapid-{r.field_id(True)}_desc-preproc_fieldmap.nii.gz"
            )
            copyfile(data["hmc_ref"], field)
            save(sidecar(field), {"Units": "Hz"})
            hmc = path / (r.prefix + "_space-orig_desc-hmc_boldref.nii.gz")
            copyfile(data["hmc_ref"], hmc)
            save(
                sidecar(hmc),
                {"Sources": [f"bids:raw:{r.folder}/{r.prefix}_echo-1_part-mag_bold.nii.gz"]},
            )
            ref = path / (r.prefix + "_boldref.nii.gz")
            copyfile(data["hmc_ref"], ref)
            save(sidecar(ref), {"Sources": [hmc.name]})
            row = dict(
                data,
                chain=[str(xfm)],
                static_field=str(field),
                static_xfm=str(field_xfm),
                ref=str(ref),
                hmc_ref=str(hmc),
            )
            product = dict(
                condition="G",
                reference="static-first",
                level="full",
                coreg="run",
                registration="fsl-bbr",
                template_membership="run-level",
                runs={r.prefix: row},
            )
            states = {
                "103.static-G": dict(
                    status="completed", product=dict(available=[r.prefix], view=tmp)
                ),
                "103.full-G": dict(
                    status="completed",
                    product=product,
                    files=stamps(p for p in path.iterdir() if p.is_file()),
                ),
            }
            observed, kind = legacy.audit(states, r, "full")
            self.assertEqual(kind, "motion_reference")
            grid, brain, boundary, _ = anatomy_grid(data["anatomy"])
            anatomy = maps.Anatomy(grid, brain, boundary, {"brain": brain})
            common = maps.Image(None, brain, "checked", "different")
            img = legacy.legacy_mean(observed, data, anatomy, common)
            expected = nb.load(data["echo2"]).get_fdata()[..., 1:].mean(axis=3)
            np.testing.assert_allclose(img.values[brain], expected[brain], atol=1e-4)
            with self.assertRaisesRegex(ValueError, "Nonsteady"):
                legacy.legacy_mean(dict(row, n_frames=9), data, anatomy, common)
            product["coreg"] = "subject"
            with self.assertRaisesRegex(ValueError, "Unexpected G"):
                legacy.audit(states, r, "full")
            product["coreg"] = "run"
            del states["103.full-G"]["files"][str(sidecar(ref))]
            with self.assertRaisesRegex(ValueError, "Unverified G product"):
                legacy.audit(states, r, "full")
