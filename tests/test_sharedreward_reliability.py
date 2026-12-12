"""Synthetic checks of matched Shared Reward first-level contrast reproducibility."""

import csv
import tempfile
import unittest
from pathlib import Path

import nibabel as nb
import numpy as np

from analysis.sharedreward.reliability import _summaries, summarize


class ReliabilityTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.out = Path(temp.name)
        self.brain = self.image("brain", np.ones((5, 5, 5)), np.diag([0.5, 0.5, 0.5, 1]))
        self.mask = self.image("mask", np.ones(8))
        self.x = self.image("x", np.arange(8))
        self.y = self.image("y", -np.arange(8))

    def image(self, stem, values, affine=None):
        path = self.out / (stem + ".nii.gz")
        data = np.array(values, dtype=np.float32)
        if data.ndim == 1:
            data = data.reshape(2, 2, 2)
        nb.save(nb.Nifti1Image(data, np.eye(4) if affine is None else affine), path)
        return str(path)

    def record(self, condition, session, **kwargs):
        row = dict(
            participant="103",
            session=session,
            run="1",
            condition=condition,
            role="held-out" if session == "02" else "training",
            frame_key="frames-" + session,
            anatomical_mask=self.brain,
            mask=self.mask,
            cope14=self.x,
            cope11=self.x,
        )
        return {**row, **kwargs}

    def rows(self, name, **matches):
        with (self.out / (name + ".tsv")).open() as f:
            return [
                r
                for r in csv.DictReader(f, delimiter="\t")
                if all(r[k] == v for k, v in matches.items())
            ]

    def one(self, name, cope="cope14", **matches):
        rows = self.rows(name, cope=cope, participant="103", session="02", run="1", **matches)
        self.assertEqual(len(rows), 1)
        return rows[0]

    def test_frozen_pairs_missing_partner_never_falls_back(self):
        records = [self.record("A", "02"), self.record("A", "03")]
        summarize(records, self.out)
        self.assertEqual(len(self.rows("pairs")), 24 * 7 * 2)
        self.assertEqual(len(self.rows("contrasts")), 24 * 7 * 2)
        self.assertEqual(len(self.rows("summary")), 14 * 2 * 5)
        row = self.one("pairs", condition="A")
        self.assertEqual(row["training_session"], "01")
        self.assertEqual(row["status"], "unavailable")
        self.assertIn("ses-01", row["reason"])
        self.assertTrue(all(r["reason"] and not r["r"] for r in self.rows("pairs")))
        self.assertTrue(all(not r["median"] for r in self.rows("summary")))
        summarize(records + [self.record("A", "01")], self.out)
        self.assertEqual(self.one("pairs", condition="A")["status"], "ok")
        self.assertEqual(self.one("contrasts", contrast="D-A")["status"], "unavailable")

    def test_joint_mask_recomputes_both_sides_and_separates_copes(self):
        exclude_first = self.image("first", [0, 1, 1, 1, 1, 1, 1, 1])
        exclude_last = self.image("last", [1, 1, 1, 1, 1, 1, 1, 0])
        exclude_second = self.image("second", [1, 0, 1, 1, 1, 1, 1, 1])
        exclude_seventh = self.image("seventh", [1, 1, 1, 1, 1, 1, 0, 1])
        anomaly = self.image("anomaly", [0, 1, 2, 3, 4, 5, -40, -50])
        summary = summarize(
            [
                self.record("A", "02", mask=exclude_first),
                self.record("A", "01", mask=exclude_second, cope14=anomaly),
                self.record("D", "02", mask=exclude_last),
                self.record("D", "01", mask=exclude_seventh, cope14=self.y),
            ],
            self.out,
        )
        raw = self.one("pairs", condition="A")
        self.assertLess(float(raw["r"]), 0.0)
        self.assertEqual(raw["voxels"], "6")
        delta = self.one("contrasts", contrast="D-A")
        self.assertEqual((delta["voxels"], delta["anatomical_voxels"]), ("4", "8"))
        self.assertAlmostEqual(float(delta["coverage"]), 0.5)
        self.assertAlmostEqual(float(delta["left_r"]), -1)
        self.assertAlmostEqual(float(delta["right_r"]), 1)
        self.assertAlmostEqual(float(delta["difference"]), -2)
        self.assertAlmostEqual(
            float(self.one("contrasts", cope="cope11", contrast="D-A")["difference"]), 0
        )
        agg = next(
            s
            for s in summary
            if s["contrast"] == "D-A" and s["participant"] == "pooled" and s["cope"] == "cope14"
        )
        self.assertEqual(
            (agg["participants"], agg["sessions"], agg["observations"], agg["unavailable"]),
            (1, 1, 1, 23),
        )
        self.assertAlmostEqual(agg["median"], -2)

    def test_inconsistent_frames_grid_missing_map_and_degenerate_data(self):
        wrong = self.image("wrong", np.arange(8), np.diag([2, 2, 2, 1]))
        invalid = self.image("invalid", [0, 1, 2, 3, 4, 5, 6, np.nan])
        small = self.image("small", [1, 0, 1, 0, 0, 0, 0, 0])
        records = [self.record(c, "01") for c in "ABCDEFG"]
        records.extend(
            [
                self.record("A", "02"),
                self.record("D", "02", frame_key="wrong"),
                self.record("B", "02", cope14=wrong),
                self.record("C", "02", cope14=invalid),
                self.record("E", "02", cope14=self.mask),
                self.record("F", "02", mask=small),
                self.record("G", "02", cope14=""),
            ]
        )
        summarize(records, self.out)
        self.assertEqual(self.one("pairs", condition="D")["status"], "ok")
        self.assertIn("frame key", self.one("contrasts", contrast="D-A")["reason"])
        for c, reason in [
            ("B", "grid"),
            ("C", "nonfinite"),
            ("E", "constant"),
            ("F", "three"),
            ("G", "missing"),
        ]:
            self.assertIn(reason, self.one("pairs", condition=c)["reason"])
        self.assertEqual(self.one("contrasts", contrast="B-A", cope="cope11")["status"], "ok")

    def test_duplicate_results_and_changed_roles_are_rejected(self):
        row = self.record("A", "01")
        with self.assertRaisesRegex(ValueError, "duplicate"):
            summarize([row, row], self.out)
        with self.assertRaisesRegex(ValueError, "role"):
            summarize([dict(row, role="held-out")], self.out)

    def test_session_first_then_equal_participant_medians(self):
        rows = []
        for subject, session, values in [
            ("101", "02", [0, 0]),
            ("101", "07", [1]),
            ("101", "11", [0.6]),
            ("103", "02", [-0.4]),
        ]:
            for value in values:
                rows.append(
                    dict(
                        cope="cope14",
                        contrast="D-A",
                        participant=subject,
                        session=session,
                        status="ok",
                        difference=value,
                    )
                )
        results = list(_summaries(rows, "delta_r", "contrast", "difference"))
        self.assertAlmostEqual(results[0]["median"], 0.6)
        self.assertAlmostEqual(results[-1]["median"], 0.1)
        self.assertEqual(results[-1]["observations"], 5)
        self.assertEqual(results[-1]["sessions"], 4)
        self.assertEqual(results[-1]["participants"], 2)

    def test_distinct_cope_grids_are_never_resampled(self):
        shifted = np.eye(4)
        shifted[0, 3] = 0.2
        d = self.image("shifted", np.arange(8).reshape(2, 2, 2, 1), shifted)
        m = self.image("shifted_mask", np.ones(8), shifted)
        data = [self.record("D", ses, cope14=d, mask=m) for ses in ("01", "02")]
        data.extend(self.record("A", ses) for ses in ("01", "02"))
        summarize(data, self.out)
        self.assertEqual(self.one("pairs", condition="D")["status"], "ok")
        self.assertIn(
            "grid mismatch across conditions", self.one("contrasts", contrast="D-A")["reason"]
        )
