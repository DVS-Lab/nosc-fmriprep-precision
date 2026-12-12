import tempfile
import unittest
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy.spatial.transform import Rotation

from noscflow.config import ROOT, read
from noscflow.metrics import (
    anatomy_grid,
    displacement_mm,
    fd_series,
    keep_frames,
    pull_chain,
    qc_stage,
    resample,
    spatial,
    temporal,
)
from noscflow.report import paired, render, runkey


def affine_file(path, matrices, center=(0.0, 0.0, 0.0)):
    blocks = ["#Insight Transform File V1.0"]
    for n, m in enumerate(matrices):
        flip = np.diag([-1.0, -1.0, 1.0, 1.0])
        lps = flip @ m @ flip
        c = np.array(center)
        params = [*lps[:3, :3].reshape(-1), *(lps[:3, 3] - c + lps[:3, :3] @ c)]
        blocks.extend(
            [
                f"#Transform {n}",
                "Transform: AffineTransform_double_3_3",
                "Parameters: " + " ".join(map(str, params)),
                "FixedParameters: " + " ".join(map(str, c)),
            ]
        )
    path.write_text("\n".join(blocks) + "\n")
    return path


class MetricTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.aff = np.diag([3.0, 3.0, 3.0, 1.0])
        self.shape = (25, 25, 25)
        self.radius = np.sqrt(np.sum((np.indices(self.shape) - 12) ** 2, axis=0))
        self.brain = self.radius < 10
        self.seg = np.where(self.radius < 7, 2, np.where(self.brain, 1012, 0)).astype("int16")
        self.products = {}
        for k, arr in {
            "t1": self.seg,
            "dseg": np.where(self.seg == 1012, 1, self.seg).astype("int16"),
            "mask": self.brain.astype("uint8"),
            "parc": self.seg,
        }.items():
            f = self.tmp / (k + ".nii.gz")
            nib.save(nib.Nifti1Image(arr, self.aff), f)
            self.products[k] = str(f)

    def test_transform_direction_composition_and_physical_units(self):
        rotate = np.eye(4)
        rotate[:3, :3] = Rotation.from_euler("z", 90, degrees=True).as_matrix()
        translate = np.eye(4)
        translate[:3, 3] = [3.0, -6.0, 0.0]
        p1 = affine_file(self.tmp / "r.txt", [rotate], (4.0, -2.0, 1.0))
        p2 = affine_file(self.tmp / "t.txt", [translate])
        np.testing.assert_allclose(pull_chain([p1, p2]), rotate @ translate, atol=1e-8)
        self.assertAlmostEqual(displacement_mm(np.eye(4), translate, self.brain, self.aff), np.sqrt(45))
        f = np.zeros(self.shape)
        f[13, 10, 12] = 1
        moved = resample(f, self.aff, (self.shape, self.aff), translate, 0)
        self.assertEqual(np.unravel_index(moved.argmax(), moved.shape), (12, 12, 12))
        with self.assertRaises(ValueError):
            pull_chain([affine_file(self.tmp / "multi.txt", [rotate, rotate])])

    def test_oriented_image_on_common_grid(self):
        rng = np.random.default_rng(7)
        f = rng.normal(size=self.shape).astype(np.float32)
        # A flip and an axis permutation preserve world-space anatomy.
        img = nib.Nifti1Image(f, self.aff).as_reoriented(np.array([[1, -1], [0, 1], [2, 1]]))
        actual = resample(img.dataobj, img.affine, (self.shape, self.aff), order=0)
        np.testing.assert_allclose(f, actual)

    def test_boundary_rank_and_cropping(self):
        grid, brain, edge, roi = anatomy_grid(self.products)
        image = np.where(self.radius < 7, 90, np.where(self.brain, 200, 0)).astype(float)
        fit = spatial(image, brain, brain, edge)
        volumes = {key: path for key, path in self.products.items() if key != "parc"}
        vgrid, vbrain, vedge, vroi = anatomy_grid(volumes)
        np.testing.assert_array_equal(vedge, edge)
        self.assertIsNone(vroi)
        series = self.tmp / "series.nii.gz"
        nib.save(nib.Nifti1Image(np.stack([image + n for n in (0, 1, 3)], -1), self.aff), series)
        result = temporal(series, vgrid, None, vbrain, vroi, np.ones(3, dtype=bool), [0, 1, 2])
        self.assertGreater(result["tsnr"], 0)
        self.assertEqual(result["temporal_coverage"], 1)
        self.assertTrue(
            all(result[k] is None for k in ("roi_tsnr", "roi_coverage", "roi_signal_ratio"))
        )
        self.assertEqual(fit["dice"], 1)
        shifted = spatial(np.roll(image, 4, axis=0), brain, brain, edge)
        self.assertGreater(fit["boundary_rank"], shifted["boundary_rank"])
        cut = brain.copy()
        cut[:12] = False
        self.assertLess(spatial(image, cut, brain, edge)["coverage"], 0.8)

    def test_temporal_and_fd_denominator(self):
        n = 10
        matrices = np.tile(np.eye(4), (n, 1, 1))
        matrices[:, 0, 3] = np.arange(n) * 0.75
        motion = affine_file(self.tmp / "m.txt", matrices)
        fd = fd_series(motion, self.products["t1"])
        self.assertTrue(np.isnan(fd[0]))
        np.testing.assert_allclose(fd[1:], 0.75)
        a = self.brain[..., None] * (100 + np.arange(n))
        bold = self.tmp / "e2.nii.gz"
        nib.save(nib.Nifti1Image(a.astype("float32"), self.aff), bold)
        cf = self.tmp / "cf.tsv"
        cf.write_text("non_steady_state_outlier00\n1\n" + "0\n" * (n - 1))
        keep = keep_frames(cf, n)
        result = temporal(
            bold, (self.shape, self.aff), np.eye(4), self.brain, self.seg == 1012, keep, fd
        )
        self.assertAlmostEqual(
            result["tsnr"], np.mean(100 + np.arange(1, n)) / np.std(np.arange(1, n), ddof=1)
        )
        self.assertEqual(result["roi_coverage"], 1)
        self.assertEqual(result["n_frames"], 9)
        self.assertIsNone(result["fd_dvars_r"])
        with self.assertRaises(ValueError):
            keep_frames(cf, n + 1)

    def test_matched_frames_and_motion(self):
        row = dict(
            participant="103",
            session="02",
            task="mid",
            run=1,
            heldout=True,
            series="echo2",
            tsnr=2,
            condition="A",
            frame_key="xyz",
            motion_key="m",
        )
        b = {**row, "condition": "D", "tsnr": 4}
        motion = {(runkey(row), "m"): {"mean_fd": 0.2}}
        self.assertEqual(paired([row, b], motion, ["D-A"])[0]["difference"], 2)
        self.assertFalse(paired([row, {**b, "frame_key": "other"}], motion, ["D-A"]))
        self.assertFalse(paired([row, {**b, "motion_key": "other"}], motion, ["D-A"]))
        self.assertFalse(paired([row, {**b, "run": 2}], motion, ["D-A"]))
        descriptive = {**b, "heldout": False, "template_membership": "all-runs descriptive"}
        value = paired([row, descriptive], motion, ["D-A"])[0]
        self.assertTrue(value["all_runs_template"])
        self.assertFalse(value["heldout"])

    def test_incremental_report_and_figures(self):
        cfg = read(ROOT / "config/pilot.json")
        p = cfg["participants"][0]
        states = {}
        states["103.anatomy"] = {"status": "completed", "product": {"anatomy": self.products}}
        mat = affine_file(self.tmp / "coreg.txt", [np.eye(4)])
        data = np.where(self.brain, (self.seg == 2) * 20 + 100, 0).astype("float32")
        mfile = affine_file(self.tmp / "motion.txt", np.tile(np.eye(4), (4, 1, 1)))
        for i in ("A", "D"):
            im = self.tmp / (i + ".nii.gz")
            nib.save(nib.Nifti1Image(data, self.aff), im)
            product = dict(
                ref=str(im),
                mask=self.products["mask"],
                hmc_ref=str(im),
                motion=str(mfile),
                chain=[str(mat)],
                n_frames=4,
            )
            rec = {
                "level": "minimal",
                "condition": i,
                "runs": {f"sub-103_ses-{s}_task-mid_run-1": product for s in ("01", "02")},
            }
            path = self.tmp / i
            qc_stage(rec, self.products, p, path)
            states["103.spatial-" + i] = {"status": "completed", "product": {"qc": str(path)}}
        states["103.full-F"] = {"status": "failed"}
        n = render(self.tmp, self.tmp / "private", cfg, states)
        self.assertGreater(n, 0)
        for f in (
            "qc/report.md",
            "qc/metrics.tsv",
            "qc/jobs.tsv",
            "qc/pairs.tsv",
            "qc/contrasts.tsv",
            "figures/figure2.png",
            "figures/figure2.pdf",
            "private/figure1-sub-103.png",
            "private/figure1-sub-103.pdf",
        ):
            self.assertGreater((self.tmp / f).stat().st_size, 10)
        report = (self.tmp / "qc/report.md").read_text()
        self.assertIn("1 participant(s), 2 session(s)", report)
        self.assertIn("failed 1", report)
        lines = (self.tmp / "qc/pairs.tsv").read_text().splitlines()
        self.assertEqual(len(lines), 3)
        self.assertIn("cross-session", lines[1])

    def test_empty_report_has_no_empirical_estimate(self):
        c = read(ROOT / "config/pilot.json")
        render(self.tmp, self.tmp, c, {"103.smoke": {"status": "pending"}})
        self.assertIn("Paired estimates are pending", (self.tmp / "qc/report.md").read_text())
        self.assertFalse((self.tmp / "figures/figure2.png").exists())

    def test_partial_cohort_figures_and_bad_run(self):
        cfg = read(ROOT / "config/cohort.json")
        states = {}
        mat = affine_file(self.tmp / "coreg.txt", [np.eye(4)])
        mfile = affine_file(self.tmp / "motion.txt", np.tile(np.eye(4), (4, 1, 1)))
        data = np.where(self.brain, (self.seg == 2) * 20 + 100, 0).astype("float32")
        im = self.tmp / "ref.nii.gz"
        nib.save(nib.Nifti1Image(data, self.aff), im)
        product = dict(
            ref=str(im),
            mask=self.products["mask"],
            hmc_ref=str(im),
            motion=str(mfile),
            chain=[str(mat)],
            n_frames=4,
        )
        for person in cfg["participants"][:2]:
            sub = person["subject"]
            states[sub + ".anatomy"] = {"status": "completed", "product": {"anatomy": self.products}}
            for condition in ("A", "D"):
                label = sub + ".spatial-" + condition
                folder = self.tmp / label
                products = {
                    f"sub-{sub}_ses-{visit}_task-mid_run-1": product
                    for visit in ("01", "02", "07", "11")
                }
                products[f"sub-{sub}_ses-02_task-mid_run-2"] = {**product, "n_frames": 7}
                qc_stage(
                    dict(condition=condition, level="minimal", runs=products),
                    self.products,
                    person,
                    folder,
                )
                packet = read(folder / "metrics.json")
                self.assertEqual(len(packet["omitted"]), 1)
                states[label] = {
                    "status": "completed",
                    "product": {"qc": str(folder), "omitted": packet["omitted"]},
                }
        self.assertGreater(render(self.tmp, self.tmp / "private", cfg, states), 0)
        for sub in ("103", "104"):
            self.assertTrue((self.tmp / f"private/figure1-sub-{sub}.png").is_file())
        self.assertTrue((self.tmp / "figures/figure2.pdf").is_file())
        self.assertIn(
            "across 2 participant(s), 6 held-out visits and 6 paired runs",
            (self.tmp / "qc/report.md").read_text(),
        )
        self.assertIn("pooled\t2\t6\t6", (self.tmp / "qc/summary.tsv").read_text())
        self.assertEqual(len((self.tmp / "qc/omissions.tsv").read_text().splitlines()), 7)
