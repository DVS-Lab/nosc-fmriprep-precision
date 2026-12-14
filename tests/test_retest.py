"""Paired ICC estimation, participant grouping, signed signatures and common-support tests."""

import tempfile
from pathlib import Path
import unittest
import numpy as np
from analysis.retest import stats, maps


def series():
    rng = np.random.default_rng(45)
    rows = []
    for person, b in enumerate([-3, -1, 1, 3], start=1):
        for visit in range(1, 12):
            state = rng.normal(scale=1.0)
            for run in (1, 2):
                fd = rng.uniform(0.03, 0.2)
                y = b + state + 0.15 * visit - 2 * fd + 0.3 * run + rng.normal(scale=0.45)
                rows.append(
                    dict(
                        sample="QA",
                        strategy="A",
                        participant=person,
                        session=visit,
                        run=run,
                        fd=fd,
                        value=y,
                        signal=f"{person}-{visit}-{run}",
                        model="test",
                        contrast=7,
                        measure="NAcc",
                    )
                )
    return rows


class Retest(unittest.TestCase):
    def test_unbalanced_complete_pairs_and_scale(self):
        sample = series()[:-1]
        a, people, visits = stats.estimates(sample)
        b = stats.estimates([dict(r, value=r["value"] * 10 + 3) for r in sample])[0]
        self.assertEqual(len(visits), 43)
        self.assertEqual(a["both_runs"]["n"], 87)
        self.assertEqual(a["session_means"]["n"], 43)
        self.assertEqual(people[-1]["pairs"], 10)
        self.assertAlmostEqual(a["nested"]["icc"], b["nested"]["icc"], places=6)
        self.assertAlmostEqual(
            b["nested"]["residual_var"] / a["nested"]["residual_var"], 100.0, places=4
        )
        self.assertGreater(a["nested"]["visit_var"], a["nested"]["residual_var"])
        self.assertGreater(a["nested"]["two_run_icc"], a["nested"]["icc"])
        self.assertGreater(a["nested"]["run2_minus_run1_fixed"], 0.0)

    def test_agreement_bias_and_variability(self):
        a = np.arange(10.0)
        result = stats.agreement(a, a + 5, a, a)
        self.assertAlmostEqual(result["pearson"], 1.0)
        self.assertLess(result["concordance"], 0.5)
        self.assertEqual(result["bias"], 5)
        self.assertEqual(result["adjusted_within_session_sd"], 0.0)

    def test_all_contrasts_and_strict_matching(self):
        rows = [
            dict(row, strategy=c, value=row["value"] + i)
            for i, c in enumerate("ABCDEF")
            for row in series()
        ]
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)
            out = stats.analyze(rows, folder)
            self.assertEqual(len(out["differences"]), 15)
            self.assertEqual(len(out["agreement"]), 30)
            for r in out["differences"]:
                self.assertAlmostEqual(r["icc"], 0, places=6)
            rows[-1]["signal"] = "wrong"
            with self.assertRaisesRegex(ValueError, "Unmatched"):
                stats.analyze(rows, folder)

    def test_signed_and_identical_support(self):
        shape = (10, 10, 10)
        signature = np.arange(1000.0).reshape(shape)
        mask = np.ones(shape, bool)
        other = mask.copy()
        other[0] = False
        a = -signature.copy()
        a[0] = 1e6
        atlas = ((shape, np.diag([2.7, 2.7, 2.97, 1.0])), dict(BRS=signature, NAcc=mask))
        estimates, q = maps.extract({"A": (a, mask), "D": (-signature, other)}, atlas)
        self.assertAlmostEqual(estimates["A", "native_fit"]["BRS"], -1)
        self.assertEqual(estimates["A", "post_z_5mm"], estimates["D", "post_z_5mm"])
        self.assertAlmostEqual(q["NAcc_fraction"], 0.9)

    def test_variance_change_is_additive(self):
        a = dict(person_var=1, visit_var=1, residual_var=2)
        b = dict(person_var=3, visit_var=0.5, residual_var=3)
        parts = stats.variance_contributions(a, b)
        self.assertAlmostEqual(sum(parts.values()), 3 / 6.5 - 0.25)
        self.assertLess(parts["icc_from_residual_var"], 0)
        self.assertGreater(parts["icc_from_person_var"], 0)

    def test_orientation_and_translation(self):
        grid = ((11, 12, 13), np.diag([-2.0, 2.0, 2.0, 1.0]))
        affine = np.eye(4)
        affine[0, 3] = 3
        physical = maps.world_map(affine, grid, grid)
        self.assertAlmostEqual(physical[0, 3], -3)
        vox = np.indices(grid[0])[0]
        import nibabel as nb

        xyz = nb.affines.apply_affine(grid[1], np.stack(np.indices(grid[0]), axis=-1))
        image, valid = maps.project((vox, vox >= 0, grid[1]), physical, xyz, vox >= 0)
        self.assertAlmostEqual(image[1, 1, 1], 2.5)
        self.assertFalse(valid[-1, 1, 1])
