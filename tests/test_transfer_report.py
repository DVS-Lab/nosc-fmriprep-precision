"""Synthetic tests of the common measurements under alternative registrations."""

import csv
from pathlib import Path
import tempfile
import unittest

import nibabel as nb
import numpy as np

from analysis.sharedreward import reliability as sr
from analysis.transfer import report


class TransferReportTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.qc = self.root / "qc"
        self.mask = self.image("mask", np.ones(8))
        self.x = self.image("x", np.arange(8))
        self.y = self.image("y", -np.arange(8))

    def image(self, name, values, shift=0):
        path = self.root / (name + ".nii.gz")
        affine = np.diag([3.0, 3.0, 3.0, 1.0])
        affine[0, 3] = shift
        data = np.asarray(values, np.float32).reshape(2, 2, 2)
        nb.save(nb.Nifti1Image(data, affine), path)
        return str(path)

    def record(self, condition, session, task="sharedreward", sub="103", run=1, **updates):
        prefix = f"sub-{sub}_ses-{session}_task-{task}_run-{run}"
        row = dict(
            prefix=prefix,
            condition=condition,
            mask=self.mask,
            anatomical_mask=self.mask,
            frame_key=prefix + "_frames",
        )
        if not any(k.startswith("cope") for k in updates):
            row["mean"] = self.x
        return {**row, **updates}

    def rows(self, name, **criteria):
        with (self.qc / (name + ".tsv")).open() as stream:
            return [
                row
                for row in csv.DictReader(stream, delimiter="\t")
                if all(row[key] == value for key, value in criteria.items())
            ]

    def contrast(self, label="E-A", measure="mean", task="sharedreward"):
        rows = self.rows(
            "contrasts",
            participant="103",
            session="02",
            run="1",
            task=task,
            contrast=label,
            measure=measure,
        )
        self.assertEqual(len(rows), 1)
        return rows[0]

    def test_frozen_matches_and_no_cherry_picking_a_later_visit(self):
        pairs = report.planned_pairs()
        self.assertEqual(len(pairs), 56)
        self.assertEqual(len({prefix for pair in pairs for prefix in pair}), 111)
        self.assertEqual(
            [
                (sub, held, train, run)
                for left, right in pairs
                for sub, held, task, run in [report.RUN.fullmatch(left).groups()]
                for train in [report.RUN.fullmatch(right)[2]]
                if task == "sharedreward"
            ],
            sr._frozen()[1],
        )
        self.assertIn(("sub-101_ses-11_task-rest_run-1", "sub-101_ses-03_task-rest_run-1"), pairs)
        records = [self.record(c, v) for c in "AE" for v in ("02", "03")]
        summary = report.summarize(records, self.qc)
        self.assertEqual(len(summary), 12 * 3 * 5)
        self.assertTrue(all(r["median"] == "" for r in summary))
        self.assertEqual(len(self.rows("contrasts")), 6 * (56 + 2 * 24))
        self.assertIn("ses-01", self.contrast()["reason"])
        self.assertEqual(self.contrast()["training_session"], "01")
        self.assertEqual(self.contrast()["status"], "unavailable")
        self.assertFalse(self.rows("pairs", measure="cope7"))

    def test_native_mean_and_task_rows_share_no_data_and_use_four_masks(self):
        masks = [self.image(f"mask{i}", np.arange(8) != i) for i in range(4)]
        altered = self.image("bad", [-100, -100, 200, 200, 4, 5, 6, 7])
        records = [
            self.record("A", "02", mask=masks[0]),
            self.record("A", "01", mask=masks[1], mean=altered),
            self.record("E", "02", mask=masks[2]),
            self.record("E", "01", mask=masks[3], mean=self.y),
        ]
        for condition in "AE":
            for visit in ("01", "02"):
                records.append(self.record(condition, visit, cope14=self.x, cope11=self.x))
        report.summarize(records, self.qc, model="motion-dct-acompcor", series="optcom")
        contrast = self.contrast()
        self.assertEqual((contrast["voxels"], contrast["anatomical_voxels"]), ("4", "8"))
        self.assertEqual(float(contrast["coverage"]), 0.5)
        self.assertAlmostEqual(float(contrast["difference"]), -2)
        self.assertEqual((contrast["series"], contrast["model"]), ("echo2", ""))
        for measure in sr.COPES:
            task = self.contrast(measure=measure)
            self.assertAlmostEqual(float(task["difference"]), 0)
            self.assertEqual(task["voxels"], "8")
            self.assertEqual((task["series"], task["model"]), ("optcom", "motion-dct-acompcor"))
        self.assertIn("six aCompCor", (self.qc / "report.md").read_text())

    def test_mid_is_opt_in_and_keeps_the_contrasts_separate(self):
        records = [
            self.record(
                c, s, task="mid", cope7=self.x, cope8=self.y if (c, s) == ("B", "02") else self.x
            )
            for c in "AB"
            for s in ("01", "02")
        ]
        with self.assertRaisesRegex(ValueError, "Unexpected task"):
            report.summarize(records, self.qc)
        report.summarize(records, self.qc, mid=True)
        self.assertIn("anticipation", (self.qc / "report.md").read_text())
        for name, delta in [("cope7", 0), ("cope8", -2)]:
            result = self.contrast("B-A", name, "mid")
            self.assertAlmostEqual(float(result["difference"]), delta)
            self.assertEqual(len(self.rows("pairs", condition="A", measure=name)), 24)
            self.assertTrue(all(r["task"] == "mid" for r in self.rows("pairs", measure=name)))

    def test_checks_frames_grids_support_and_input_integrity(self):
        shifted = self.image("shifted", np.ones(8), shift=0.2)
        nonfinite = self.image("nonfinite", [np.nan, *range(7)])
        records = [self.record(c, "01") for c in "ABCDEF"]
        records.extend(
            [
                self.record("A", "02"),
                self.record("B", "02", frame_key="other"),
                self.record("C", "02", anatomical_mask=shifted),
                self.record("D", "02", mean=self.mask),
                self.record("E", "02", mean=nonfinite),
                self.record("F", "02", mask=shifted),
            ]
        )
        report.summarize(records, self.qc)
        for label, reason in [
            ("B-A", "frame key"),
            ("C-A", "grid"),
            ("D-A", "constant"),
            ("E-A", "nonfinite"),
            ("F-D", "grid"),
        ]:
            self.assertIn(reason, self.contrast(label)["reason"])
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            report.summarize(records + [records[0]], self.qc)
        with self.assertRaisesRegex(ValueError, "Unknown"):
            report.summarize([self.record("G", "01")], self.qc)

    def test_invalidate_only_changed_pair_on_incremental_updates(self):
        records = [self.record(c, v) for c in "AE" for v in ("01", "02")]
        records[-1]["mean"] = self.image("replacement", -np.arange(8))
        report.summarize(records, self.qc)
        before = report._measure.cache_info()
        report.summarize(records, self.qc)
        self.assertEqual(before.misses, report._measure.cache_info().misses)
        self.assertAlmostEqual(float(self.contrast()["difference"]), -2)
        self.image("replacement", np.arange(8))
        report.summarize(records, self.qc)
        self.assertEqual(before.misses + 1, report._measure.cache_info().misses)
        self.assertAlmostEqual(float(self.contrast()["difference"]), 0)

    def test_balancing_within_visit_then_person(self):
        records = []
        for sub, held, train, run, reversed_map in [
            ("101", "02", "01", 1, True),
            ("101", "02", "01", 2, True),
            ("101", "07", "06", 1, False),
            ("101", "11", "10", 1, False),
            ("103", "02", "01", 1, True),
        ]:
            for c in "AE":
                for v in (held, train):
                    mean = self.y if reversed_map and c == "E" and v == held else self.x
                    records.append(self.record(c, v, sub=sub, run=run, mean=mean))
        report.summarize(records, self.qc)
        rows = self.rows("summary", metric="delta_r", contrast="E-A", measure="mean")
        by_sub = {r["participant"]: r for r in rows}
        self.assertAlmostEqual(float(by_sub["101"]["median"]), 0)
        self.assertAlmostEqual(float(by_sub["103"]["median"]), -2)
        self.assertAlmostEqual(float(by_sub["pooled"]["median"]), -1)
        self.assertEqual(by_sub["pooled"]["observations"], "5")
        self.assertEqual(by_sub["pooled"]["sessions"], "4")
        self.assertEqual(by_sub["pooled"]["participants"], "2")
        self.assertEqual(by_sub["pooled"]["expected"], "56")

    def test_added_components_use_paired_signals(self):
        self.qc.mkdir()
        base = [self.record("A", s, cope14=self.x, signal_key=s) for s in ("01", "02")]
        extra = [dict(base[0]), dict(base[1], cope14=self.y)]
        report.nuisance_comparison(base, extra, self.qc)
        row = self.rows("nuisance-summary", participant="pooled", contrast="A", cope="cope14")[0]
        self.assertEqual(row["observations"], "1")
        self.assertAlmostEqual(float(row["median"]), -2)
        extra[1]["signal_key"] = "wrong-source"
        report.nuisance_comparison(base, extra, self.qc)
        row = self.rows("nuisance-summary", participant="pooled", contrast="A", cope="cope14")[0]
        self.assertEqual(row["observations"], "0")
