"""Night Owls FEAT inputs and estimability on synthetic runs."""

import json
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import nibabel as nb
import numpy as np

from analysis.sharedreward.model import ACOMPCOR, EVS, MOTION, TR, prepare, verify_design


class SharedRewardModelTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.bold = self.root / "bold.nii.gz"
        self.events = self.root / "events.tsv"
        self.confounds = self.root / "confounds.tsv"
        self.inputs = (self.root, self.bold, self.confounds, self.events)
        self.trials = "onset\tduration\ttrial_type\n" + "".join(
            f"{4 + 5*i}\t1.125\t{trial}\n" for i, trial in enumerate(EVS[2:] * 4)
        )
        self.events.write_text(self.trials)
        self.columns = [
            "cosine00",
            "non_steady_state_outlier00",
            *MOTION,
            *ACOMPCOR,
            "framewise_displacement",
        ]
        self.series(265)

    def series(self, n, tr=TR):
        img = nb.Nifti1Image(np.ones((2, 2, 2, n), dtype="float32"), np.eye(4))
        img.header.set_zooms((3, 3, 3, tr))
        img.header.set_xyzt_units("mm", "sec")
        nb.save(img, self.bold)
        values = np.random.default_rng(23).normal(size=(n, len(self.columns) + 1))
        values[:, 1] = 0
        values[0, 1] = 1
        values[0, -2] = np.nan
        np.savetxt(
            self.confounds,
            values,
            delimiter="\t",
            comments="",
            header="\t".join(self.columns + ["ignored"]),
        )
        self.confounds.write_text(self.confounds.read_text().replace("nan", "n/a"))

    def test_template_settings_and_empty_trials(self):
        path = prepare(*self.inputs)
        self.assertEqual(path, self.root / "design.fsf")
        text = path.read_text()
        self.assertNotRegex(text, r"EVDIR|CONFOUNDEVS|SHAPE_MISSED|SMOOTH|NVOLUMES")
        for key, val in {
            "npts": 265,
            "tr": 1.615,
            "shape1": 10,
            "shape2": 10,
            "evs_real": 10,
            "ncon_real": 15,
            "smooth": 0,
            "ndelete": 0,
            "prewhiten_yn": 1,
            "thresh": 0,
            "poststats_yn": 0,
            "regstandard_yn": 0,
            "reghighres_yn": 0,
            "mc": 0,
            "st": 0,
            "temphp_yn": 0,
            "templp_yn": 0,
        }.items():
            self.assertIn(f"set fmri({key}) {val}\n", text)
        self.assertEqual(len(list((self.root / "evs").glob("*.txt"))), 8)
        self.assertEqual(
            (self.root / "evs/_guess_computer.txt").read_text().splitlines()[0], "4\t1.125\t1.0"
        )
        m = np.loadtxt(self.root / "confounds.txt")
        self.assertEqual(m.shape, (265, len(self.columns)))
        self.assertEqual(m[0, -1], 0)
        audit = json.loads((self.root / "timing.json").read_text())
        self.assertEqual(audit["confound_columns"], self.columns)
        for i, weights in [
            (11, [0, 0, 0, 0, -1, 0, 1, -1, 0, 1]),
            (14, [0, 0, 0, 0, 1, 0, -1, -1, 0, 1]),
        ]:
            values = re.findall(rf"set fmri\(con_real{i}\.\d+\) (\S+)", text)
            self.assertEqual([float(v) for v in values], weights)
        with self.assertRaises(FileExistsError):
            prepare(*self.inputs)

    def test_truncated_acquisition_and_misses(self):
        self.series(255)
        self.events.write_text(
            self.trials + "275\t2.8\tmiss_decision\n279\t1\tmiss_outcome\n"
            "411.500\t1.005\tguess_face\n411.825\t1\tguess_computer\n"
            "416.6\t1\tguess_face\n421.8\t1\toutcome_computer_reward\n"
        )
        text = prepare(*self.inputs).read_text()
        self.assertIn("set fmri(shape1) 3\n", text)
        self.assertIn("set fmri(shape2) 3\n", text)
        audit = json.loads((self.root / "timing.json").read_text())
        self.assertEqual(len(audit["excluded_after_end"]), 3)
        self.assertEqual(len(audit["partial_at_end"]), 1)
        self.assertEqual(audit["n_used"], 35)
        self.assertAlmostEqual(audit["acquisition_seconds"], 411.825)
        self.assertEqual(
            (self.root / "evs/_guess_face.txt").read_text().splitlines()[-1], "411.500\t1.005\t1.0"
        )

    def test_fail_closed_on_bad_inputs(self):
        self.series(265, 2)
        with self.assertRaisesRegex(ValueError, "TR"):
            prepare(*self.inputs)
        self.series(265)
        confounds = self.confounds.read_text()
        for bad in (
            confounds.replace("trans_x", "other"),
            confounds.replace("ignored", "rot_y"),
            "\n".join(confounds.splitlines()[:-1]),
            confounds.replace("n/a", "inf"),
        ):
            self.confounds.write_text(bad)
            with self.assertRaises(ValueError):
                prepare(*self.inputs)
        self.confounds.write_text(confounds)
        for bad in (
            self.trials.replace("guess_face", "typo"),
            self.trials.replace("guess_face", "guess_computer"),
            self.trials + "nan\t1\tguess_face\n",
            self.trials + "12\t-1\tguess_face\n",
        ):
            self.events.write_text(bad)
            with self.assertRaises(ValueError):
                prepare(*self.inputs)
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            verify_design(self.root)

    @unittest.skipUnless(shutil.which("feat_model"), "Requires FSL feat_model")
    def test_real_fsl_design(self):
        design = prepare(*self.inputs)
        feat = self.root / "model.feat"
        feat.mkdir()
        shutil.copy(design, feat)
        subprocess.run(
            ["feat_model", "design", str(self.root / "confounds.txt")],
            cwd=feat,
            capture_output=True,
            check=True,
            timeout=60,
        )
        verify_design(self.root)
        con = feat / "design.con"
        original = con.read_text()
        head, data = original.split("/Matrix")
        con.write_text(head + "/Matrix" + data.replace("-1.000000e+00", "0.000000e+00", 1))
        with self.assertRaisesRegex(ValueError, "weights differ"):
            verify_design(self.root)
        con.write_text(original)
        mat = feat / "design.mat"
        header, data = mat.read_text().split("/Matrix")
        matrix = np.loadtxt(data.splitlines())
        matrix[:, 6] = 0
        np.savetxt(mat, matrix, header=header + "/Matrix", comments="")
        with self.assertRaisesRegex(ValueError, "Non-estimable"):
            verify_design(self.root)
