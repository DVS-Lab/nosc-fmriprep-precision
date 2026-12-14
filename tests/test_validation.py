"""Regression tests for the downstream-only analysis using generated data."""

import os
import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
from analysis.transfer import inputs, jobs, report
from analysis.validation import maps, sources, tables, publish
from noscflow.config import save
from noscflow.engine import stamps
from noscflow.metrics import anatomy_grid
from test_transfer_runner import fixture


class ValidationTests(unittest.TestCase):
    def test_lookup_never_probes_other_projects(self):
        projects = self.root / "projects"
        unrelated = projects / "unrelated-private"
        allowed = projects / "nosc-sbref-backup"
        blocked = projects / "nosc-l1stats-old"
        extra = projects / "renamed"
        for path in (allowed, unrelated, extra, blocked):
            (path / "noscflow").mkdir(parents=True)
            (path / "noscflow/config.py").touch()
        (projects / "nosc-sbref-link").symlink_to(unrelated)
        stat = Path.stat

        def guard(path, *args, **kwargs):
            if path == unrelated or unrelated in path.parents:
                raise AssertionError(f"Unrelated lookup at {path}")
            if blocked in path.parents:
                raise PermissionError("unreadable study copy")
            return stat(path, *args, **kwargs)

        with patch.multiple(
            sources,
            PROJECTS=projects,
            COHORT=projects / "nosc-fmriprep-precision-cohort",
            SPATIAL=projects / "nosc-sbref",
            L1=projects / "nosc-l1stats",
        ), patch.object(sources, "host", return_value={}), patch.object(
            sources, "revision", return_value="test"
        ) as revision, patch.dict(
            os.environ, {"NOSC_VALIDATION_CHECKOUTS": str(extra)}
        ), patch.object(
            Path, "stat", guard
        ):
            result = sources.inventory()["checkouts"]
        self.assertEqual({call.args[0] for call in revision.call_args_list}, {allowed, extra})
        self.assertNotIn(unrelated.name, result)
        self.assertIn("unverified", result[blocked.name])
        self.assertIn("unverified", result["nosc-sbref-link"])

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.data, _, self.regs = fixture(self.root / "raw", dim=14)
        self.prefix = self.data["prefix"]
        grid, brain, boundary, _ = anatomy_grid(self.data["anatomy"])
        self.anatomy = maps.Anatomy(grid, brain, boundary, {"brain": brain})

    def test_receipt_recheck_and_shift(self):
        job = jobs.Task(self.prefix, "mean", "sharedreward", True)
        with patch.object(inputs, "resolve", return_value=self.data), patch.object(
            inputs, "registration", side_effect=lambda ctx, key, c: self.regs[c]
        ), patch.object(sources, "context"):
            state = jobs.evaluate(self.root, None, job, "optcom", execute=True)
            self.assertEqual(state["errors"], [])
            before = {p: p.stat().st_mtime_ns for p in self.root.rglob("*")}
            issues, rows = [], []
            images = maps.load_run(self.root, self.prefix, "mean", self.anatomy, issues)["mean"]
            self.assertEqual(issues, [])
            maps.alignment(rows, self.prefix, images, self.anatomy, self.regs)
            self.assertEqual(before, {p: p.stat().st_mtime_ns for p in self.root.rglob("*")})
            get = {(r["metric"], r["comparison"]): r["value"] for r in rows}
            self.assertAlmostEqual(get["between_rms_mm", "B-A"], 3)
            self.assertAlmostEqual(get["between_rms_mm", "E-A"], 0)
            self.assertAlmostEqual(get["boundary_rank", "D-A"], 0)
            self.assertIsNotNone(get["boundary_rank", "A"])
            Path(state["records"][0]["mean"]).write_bytes(b"invalid")
            partial = maps.load_run(self.root, self.prefix, "mean", self.anatomy, issues)["mean"]
            self.assertEqual(len(partial), 5)
            self.assertIsNone(maps.common_support(partial, report.CONDITIONS))
            self.assertTrue(issues)

    def test_boundary_on_same_support(self):
        domain = np.ones((24, 24, 24), bool)
        boundary = np.zeros_like(domain)
        boundary[12, 2:-2, 2:-2] = True
        x = np.indices(domain.shape)[0]
        aligned = maps.gradient_rank(x >= 12, domain, domain, boundary)
        shifted = maps.gradient_rank(x >= 18, domain, domain, boundary)
        self.assertGreater(aligned, shifted)
        domain[12] = False
        self.assertIsNone(maps.gradient_rank(x >= 12, domain, np.ones_like(domain), boundary))

    def test_mask_matching_and_interaction(self):
        a = np.arange(30, dtype=float)

        def make(values, mask, signal="same"):
            return maps.Image(values, mask, "native", signal)

        mask = a >= 0
        held = {"A": make(a, mask), "D": make(a, a > 0)}
        train = {"A": make(np.where(a == 0, 500, a), mask), "D": make(a, a > 0)}
        rows = []
        maps.repeatability(rows, self.prefix, "other", "mean", "mean", held, train, {"brain": mask})
        scores = {r["comparison"]: r for r in rows if r["metric"] == "r"}
        self.assertAlmostEqual(scores["D-A"]["value"], 0)
        self.assertEqual(scores["D-A"]["voxels"], 29)
        self.assertLess(scores["A"]["value"], scores["D"]["value"])
        self.assertIsNone(scores["E-A"]["value"])
        added = {**train, "D": make(-a, a > 5)}
        rows = []
        maps.nuisance(
            rows, self.prefix, "other", "cope14", (held, train), (held, added), {"brain": mask}
        )
        effect = next(r for r in rows if r["comparison"] == "D-A")
        self.assertAlmostEqual(effect["value"], -2)
        self.assertEqual(effect["voxels"], 24)
        added["D"].signal = "different"
        with self.assertRaisesRegex(ValueError, "different signals"):
            maps.nuisance(
                [], self.prefix, "other", "cope14", (held, train), (held, added), {"brain": mask}
            )

    def test_balanced_summaries_keep_unavailable(self):
        rows = []
        for sub, ses, run, value in [
            ("103", "01", 1, 0),
            ("103", "01", 2, 2),
            ("103", "02", 1, 7),
            ("104", "01", 1, 0),
            ("105", "01", 1, None),
        ]:
            tables.observe(
                rows,
                f"sub-{sub}_ses-{ses}_task-mid_run-{run}",
                "alignment",
                "mean",
                "mean",
                "brain",
                "boundary_rank",
                "D-A",
                value,
            )
        visits, summary = tables.aggregate(rows)
        self.assertEqual(len(visits), 4)
        self.assertEqual(summary[-1]["median"], 2)
        self.assertEqual(summary[-1]["people"], 2)
        self.assertEqual(summary[-1]["expected"], 5)
        self.assertIn("incomplete", publish.narrative(summary, []))

    def test_stale_receipt_is_not_success(self):
        base = self.root / "study"
        save(
            base / "jobs/native.json", dict(status="completed", outputs=stamps([self.data["mask"]]))
        )
        self.assertEqual(sources.fit_label(base, "native", False, True), "stale")
        self.assertEqual(sources.fit_label(base, "missing", False, False), "missing")
        self.assertEqual(sources.fit_label(base, "missing", False, True, True), "blocked")
        self.assertEqual(sources.fit_label(base, "missing", False, True), "pending")
