"""Native L1stats keeps one task model and varies the nuisance block only."""

import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import nibabel as nb
import numpy as np

from analysis.sharedreward import model
from analysis.transfer import l1
from noscflow.config import read


class TransferL1Tests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.bold = self.root / "series.nii.gz"
        self.events = self.root / "events.tsv"
        self.cf = self.root / "confounds.tsv"
        self.arguments = (self.root, self.bold, self.cf, self.events)
        self.n = 265
        img = nb.Nifti1Image(np.ones((2, 2, 2, self.n), dtype=np.float32), np.eye(4))
        img.header.set_zooms((3, 3, 3, model.TR))
        nb.save(img, self.bold)
        self.terms = ["cosine00", "cosine01", "non_steady_state_outlier00", *model.MOTION]
        self.data = np.random.default_rng(47).normal(size=(self.n, len(self.terms) + 6))
        self.data[:, 2] = 0
        self.data[0, 2] = 1
        self.confounds()
        self.trials(model.EVS[2:])

    def confounds(self, sensitivity=False):
        fields = [*self.terms, *(model.ACOMPCOR if sensitivity else ())]
        np.savetxt(
            self.cf,
            self.data[:, : len(fields)],
            delimiter="\t",
            header="\t".join(fields),
            comments="",
        )

    def trials(self, types):
        self.events.write_text(
            "onset\tduration\ttrial_type\n"
            + "".join(f"{4 + i * 5}\t1.25\t{label}\n" for i, label in enumerate(types * 4))
        )

    def test_primary_needs_no_compcor_or_fd(self):
        design = l1.prepare(*self.arguments).read_text()
        audit = read(self.root / "timing.json")
        self.assertFalse(audit["acompcor"])
        self.assertEqual(audit["confound_columns"], self.terms)
        np.testing.assert_array_equal(np.loadtxt(self.root / "confounds.txt"), self.data[:, :9])
        for name, value in {
            "shape1": 10,
            "shape2": 10,
            "temphp_yn": 0,
            "smooth": 0,
            "prewhiten_yn": 1,
            "regstandard_yn": 0,
            "evs_real": 10,
            "ncon_real": 15,
            "ndelete": 0,
            "motionevs": 0,
        }.items():
            self.assertIn(f"set fmri({name}) {value}\n", design)
        with self.assertRaises(FileExistsError):
            l1.prepare(*self.arguments)

    def test_add_six_only(self):
        with self.assertRaisesRegex(ValueError, "missing"):
            l1.prepare(*self.arguments, acompcor=True)
        self.confounds(sensitivity=True)
        self.cf.write_text(
            "".join(
                line
                + ("\tframewise_displacement\ttrans_x_derivative1\n" if i == 0 else "\tn/a\tnan\n")
                for i, line in enumerate(self.cf.read_text().splitlines())
            )
        )
        for sensitivity in (False, True):
            dest = self.root / str(sensitivity)
            dest.mkdir()
            l1.prepare(dest, *self.arguments[1:], acompcor=sensitivity)
            names = self.terms + (list(model.ACOMPCOR) if sensitivity else [])
            self.assertEqual(read(dest / "timing.json")["confound_columns"], names)
            np.testing.assert_array_equal(
                np.loadtxt(dest / "confounds.txt"), self.data[:, : len(names)]
            )

    def test_invalid_confounds(self):
        good = self.cf.read_text()
        for bad in (
            good.replace("cosine01", "cosine00"),
            good.replace("cosine00", "drift").replace("cosine01", "other"),
            good.replace("rot_z", "rot_z_derivative1"),
            good.replace("cosine01", "cosine02"),
            "\n".join(good.splitlines()[:-1]),
        ):
            self.cf.write_text(bad)
            with self.assertRaises(ValueError):
                l1.prepare(*self.arguments)
        for col, value in [(2, 0.5), (4, np.inf), (5, np.nan), (6, 0.0)]:
            old = self.data[:, col].copy()
            self.data[:, col] = value
            self.confounds()
            with self.assertRaises(ValueError):
                l1.prepare(*self.arguments)
            self.data[:, col] = old

    def test_mid_keeps_original_six_ev_order_and_contrasts(self):
        self.trials(l1.MID_EVS + tuple(sorted(l1.MID_UNUSED)))
        text = l1.prepare(*self.arguments, task="mid").read_text()
        audit = read(self.root / "timing.json")
        self.assertEqual(audit["n_used"], 24)
        self.assertEqual(audit["n_unmodeled"], 20)
        self.assertEqual(set(audit["ev_counts"]), set(l1.MID_EVS))
        self.assertNotRegex(text, "EVDIR|CONFOUNDEVS|NVOLUMES|SMOOTH")
        for i, name in enumerate(l1.MID_EVS, 1):
            self.assertIn(f'set fmri(custom{i}) "{self.root}/evs/_{name}.txt"', text)
        for cope, expected in [(7, [1, -1, 0, 0, 0, 0]), (8, [0, 0, -1, 1, -1, 1])]:
            weights = re.findall(rf"set fmri\(con_real{cope}\.\d+\) (\S+)", text)
            self.assertEqual(list(map(float, weights)), expected)

    def test_invalid_task_or_trial(self):
        with self.assertRaisesRegex(ValueError, "Unknown task"):
            l1.prepare(*self.arguments, task="rest")
        with self.assertRaisesRegex(ValueError, "Unknown MID"):
            l1.prepare(*self.arguments, task="mid")
        self.trials(l1.MID_EVS[:-1])
        with self.assertRaisesRegex(ValueError, "Missing modeled"):
            l1.prepare(*self.arguments, task="mid")

    @unittest.skipUnless(shutil.which("feat_model"), "Requires FSL feat_model")
    def test_fsl_fitted_design(self):
        self.confounds(sensitivity=True)
        for task, evs in (("mid", l1.MID_EVS), ("sharedreward", model.EVS[2:])):
            self.trials(evs)
            for sensitivity in (True, False):
                directory = self.root / f"{task}-{sensitivity}"
                directory.mkdir()
                fsf = l1.prepare(directory, *self.arguments[1:], task=task, acompcor=sensitivity)
                feat = directory / "model.feat"
                feat.mkdir()
                shutil.copy(fsf, feat)
                subprocess.run(
                    ["feat_model", "design", str(directory / "confounds.txt")],
                    cwd=feat,
                    capture_output=True,
                    check=True,
                    timeout=60,
                )
                l1._diagnostics(directory)
                qc = read(directory / "design-qc.json")
                self.assertEqual(qc["rank"], len(evs) + len(self.terms) + (6 if sensitivity else 0))
                for cope in l1.COPES[task]:
                    self.assertGreaterEqual(
                        qc["unwhitened_variance_ratio_vs_task_only"][cope], 0.999
                    )
                np.savetxt(
                    directory / "confounds.txt",
                    np.zeros((self.n, len(self.terms) + (6 if sensitivity else 0))),
                )
                with self.assertRaisesRegex(ValueError, "nuisance EVs"):
                    l1._diagnostics(directory)
