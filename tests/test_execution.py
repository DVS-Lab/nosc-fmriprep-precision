"""Exercise full-stage inheritance without running a neuroimaging container."""

import tempfile
import importlib.util
import time
import unittest
from pathlib import Path
from unittest.mock import patch

import nibabel as nib
import numpy as np

from noscflow.cli import launch
from noscflow.config import ROOT, read, runs, save
from noscflow.derivatives import sidecar
from noscflow.engine import Job, active
from noscflow.run import Experiment, FunctionalCacheError
from test_metrics import affine_file


class ExecutionTests(unittest.TestCase):
    def test_failed_cache_has_one_fresh_recomputation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            c = read(ROOT / "config/pilot.json")
            c["paths"]["scratch"] = str(root / "scratch")
            c["resources"]["free_disk_gib"] = 0
            exp = Experiment(c)
            j = Job("103.full-A", "full", "103", condition="A")
            log = root / "job.log"
            with patch("noscflow.run.ROOT", root), patch.object(
                exp, "process", side_effect=[FunctionalCacheError("missing echo reference"), ("ok", [])]
            ) as process:
                self.assertEqual(exp(j, "attempt", log), ("ok", []))
            first, second = process.call_args_list
            self.assertEqual(second.kwargs, {"allow_cache": False})
            for index in (4, 5):
                self.assertNotEqual(first.args[index], second.args[index])
                self.assertTrue(first.args[index].is_dir() and second.args[index].is_dir())
            self.assertIn("Recomputing once", log.read_text())

    def test_detached_process_inherits_lock_and_logs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            exp = Experiment(read(ROOT / "config/pilot.json"))
            exp.base = root / ".nosc/spec"
            module = root / "noscflow"
            module.mkdir()
            (module / "__init__.py").touch()
            (module / "cli.py").write_text(
                "import os,time,sys\nfrom pathlib import Path\n"
                "assert os.getsid(0)==os.getpid() and sys.stdin.read()==''\n"
                "os.fstat(int(os.environ['NOSC_INHERITED_LOCK']))\n"
                "print('detached',flush=True)\n"
                "while not Path('release').exists(): time.sleep(.02)\n"
            )
            with patch("noscflow.cli.ROOT", root):
                try:
                    child = launch(exp, root / "dummy.json", None)
                    self.assertTrue(active(root / ".nosc/runner.lock"))
                    with self.assertRaises(RuntimeError):
                        launch(exp, root / "dummy.json", None)
                    log = Path(read(exp.base / "launch.json")["log"])
                    for _ in range(100):
                        if "detached" in log.read_text():
                            break
                        time.sleep(0.02)
                    self.assertIn("detached", log.read_text())
                finally:
                    (root / "release").touch()
                    child.wait(timeout=10)
                for _ in range(100):
                    if not active(root / ".nosc/runner.lock"):
                        break
                    time.sleep(0.02)
                self.assertFalse(active(root / ".nosc/runner.lock"))

    def test_condition_full_inherits_only_its_verified_minimum(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            c = read(ROOT / "config/pilot.json")
            exp = Experiment(c)
            exp.base = root / "state"
            exp.token = "fixture"
            p = c["participants"][0]
            r = runs(p)[0]
            subject = p["subject"]
            cond = c["conditions"][0]
            view = root / "bids"
            folder = view / r.folder
            folder.mkdir(parents=True)
            n = 32
            shape = (7, 8, 9)
            rng = np.random.default_rng(230)
            vol = rng.random(shape, dtype=np.float32)
            arr = rng.random((*shape, n), dtype=np.float32)

            def image(path, values):
                path.parent.mkdir(parents=True, exist_ok=True)
                nib.save(nib.Nifti1Image(values, np.eye(4)), path)

            image(folder / (r.prefix + "_echo-1_part-mag_bold.nii.gz"), arr)
            save(folder / (r.prefix + "_echo-2_part-mag_bold.json"), {"EchoTime": 0.031})
            anat = root / "anatomy"
            aseg = anat / ("sub-" + subject) / "anat" / "sub-103_desc-preproc_T1w.nii.gz"
            image(aseg, vol)
            fs = anat / "fs"
            fs.mkdir()
            data = {
                "data": {"view": str(view)},
                "anatomy": {"out": str(anat), "fs": str(fs), "anatomy": {"t1": str(aseg)}},
            }
            im4 = lambda path: image(path, arr)
            for level in ("minimal", "full"):
                j = Job("103." + level + "-A", level, "103", condition="A")
                out = root / level / "out"
                local = root / level / "local"
                out.mkdir(parents=True)
                local.mkdir()
                log = local / "container.log"
                log.write_text(
                    "ANAT Found preprocessed T1w\nANAT Found discrete segmentation\nANAT Found brain mask\n"
                    "Coregistration reference for MEDIC: mean-field\n"
                )

                def fake(mode, binds, argv):
                    self.assertEqual(mode, "run")
                    save(out / "dataset_description.json", {"Name": "fixture", "BIDSVersion": "1.8.0"})
                    func = out / r.folder
                    func.mkdir(parents=True)
                    if level == "minimal":
                        for suffix, values in [
                            ("space-orig_desc-hmc_boldref", vol),
                            ("space-run_boldref", vol),
                            ("space-run_desc-brain_mask", (vol > 0.1).astype("uint8")),
                        ]:
                            image(func / (r.prefix + "_" + suffix + ".nii.gz"), values)
                        affine_file(
                            func / (r.prefix + "_from-orig_to-run_mode-image_desc-hmc_xfm.txt"),
                            [np.eye(4)] * n,
                        )
                        affine_file(
                            func / (r.prefix + "_from-run_to-T1w_mode-image_desc-coreg_xfm.txt"),
                            [np.eye(4)],
                        )
                        fmap = func.parent / "fmap"
                        pre = f"sub-103_ses-01_run-1_fmapid-{r.field_id()}_desc-"
                        f = fmap / (pre + "preproc_fieldmap.nii.gz")
                        im4(f)
                        im4(fmap / (pre + "magnitude_fieldmap.nii.gz"))
                        save(sidecar(f), {"Units": "Hz", "B0FieldIdentifier": r.field_id()})
                    else:
                        prior = next(Path(s) for s, d, m in binds if d == "/prior")
                        self.assertTrue(any(prior.rglob("*_space-run_boldref.nii.gz")))
                        if importlib.util.find_spec("fmriprep"):
                            from fmriprep.utils.bids import collect_func_derivatives

                            cache = collect_func_derivatives(
                                [prior],
                                {"subject": r.sub, "session": r.ses, "task": r.task, "run": r.number},
                            )
                            self.assertEqual(set(cache["boldrefs"]), {"hmc", "run"})
                            self.assertEqual(set(cache["transforms"]), {"hmc", "run2anat"})
                        with log.open("a") as fd:
                            fd.write(
                                "Found HMC boldref\nFound motion correction transforms\n"
                                "Found coregistration reference - skipping Stage 4\n"
                                f"Precomputed B0 field inhomogeneity maps found for the following 1 estimator(s): {[r.field_id()]}.\n"
                            )
                        im4(func / (r.prefix + "_space-T1w_desc-preproc_bold.nii.gz"))
                        e = func / (r.prefix + "_echo-2_part-mag_desc-preproc_bold.nii.gz")
                        im4(e)
                        save(sidecar(e), {"EchoTime": 0.031})
                        (func / (r.prefix + "_desc-confounds_timeseries.tsv")).write_text(
                            "x\n" + "0\n" * n
                        )

                with patch("noscflow.run.verified_states", return_value={}):
                    record, expected = exp.process(
                        j, p, cond, [r], out, local, log, fake, data.__getitem__
                    )
                self.assertTrue(all(path.is_file() for path in expected))
                data[level + "-A"] = record
            row = record["runs"][r.prefix]
            self.assertEqual(row["n_frames"], 32)
            self.assertTrue(Path(row["echo2"]).is_file())
            self.assertEqual(record["cache_hits"], {"hmc": 1, "field": 1})
