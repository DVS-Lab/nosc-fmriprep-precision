"""Exercise full-stage inheritance without running a neuroimaging container."""

import tempfile
import importlib.util
import time
import unittest
from pathlib import Path
from unittest.mock import patch

import nibabel as nib
import numpy as np

from noscflow.cli import launch, switch_pilot
from noscflow.config import ROOT, read, runs, save
from noscflow.derivatives import sidecar
from noscflow.engine import Job, acquire, active
from noscflow.run import Experiment, FunctionalCacheError
from test_metrics import affine_file


class ExecutionTests(unittest.TestCase):
    def test_shared_volumetric_anatomy_reuses_only_matching_receipt(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = read(ROOT / "config/pilot.json")
            cfg["paths"].update(scratch=str(root / "scratch"), anatomical_candidates=[])
            cfg["resources"]["free_disk_gib"] = 0
            exp = Experiment(cfg)
            exp.software = {"image_sha256": "test-image", "template_sha256": {}}
            view = root / "raw"
            out = root / "derivatives" / exp.sig / "103.anatomy" / "first"
            folder = out / "sub-103/anat"
            dseg = np.zeros((5, 6, 7), dtype="uint8")
            dseg[1:4] = 1
            dseg[2:3] = 2
            for ses in ("01", "02"):
                raw = view / f"sub-103/ses-{ses}/anat/sub-103_ses-{ses}_T1w.nii.gz"
                raw.parent.mkdir(parents=True)
                nib.save(nib.Nifti1Image(dseg, np.eye(4)), raw)
                exp.records[str(raw.relative_to(view))] = {"sha256": "fixture-" + ses}

            def write_anatomy(args, *rest):
                self.assertIn("--fs-no-reconall", args)
                self.assertFalse(any(":/fs:" in arg for arg in args))
                folder.mkdir(parents=True)
                for suffix, data in [
                    ("desc-preproc_T1w", dseg),
                    ("desc-brain_mask", dseg > 0),
                    ("dseg", dseg),
                ]:
                    nib.save(
                        nib.Nifti1Image(data.astype("uint8"), np.eye(4)),
                        folder / f"sub-103_{suffix}.nii.gz",
                    )
                for ses in ("01", "02"):
                    affine_file(folder / f"sub-103_ses-{ses}_from-orig_to-T1w_xfm.txt", [np.eye(4)])
                save(out / "dataset_description.json", {"Name": "fixture"})

            log = root / "anat.log"
            with patch("noscflow.run.ROOT", root), patch.object(
                exp, "product", return_value={"view": str(view)}
            ), patch("noscflow.run.invoke", side_effect=write_anatomy):
                product, paths = exp(Job("103.anatomy", "anatomy", "103"), "first", log)
                self.assertEqual(product["n_t1w"], 2)
                self.assertEqual(set(product["anatomy"]), {"t1", "mask", "dseg"})
                self.assertIsNone(product["fs"])
                self.assertTrue(all(f.is_file() for f in paths))
                receipt = read(out / "nosc-anatomy.json")
                self.assertEqual(exp.external_anatomy(receipt["identity"], log), out)
                receipt["identity"].pop("registration")
                save(out / "nosc-anatomy.json", receipt)
                self.assertIsNone(
                    exp.external_anatomy({**receipt["identity"], "registration": "fsl-bbr"}, log)
                )

    def test_switch_only_retires_previous_verified_pilot(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            state = root / ".nosc"
            old = state / "old"
            (old / "logs").mkdir(parents=True)
            log = old / "logs/night.log"
            log.touch()
            config = root / "pilot.json"
            config.touch()
            save(old / "launch.json", {"pid": 101, "log": str(log)})
            procfs = root / "proc"
            for pid, parent, pgid, sid in [
                (101, 1, 101, 101),
                (102, 101, 102, 102),
                (103, 1, 103, 103),
            ]:
                proc = procfs / str(pid)
                proc.mkdir(parents=True)
                (proc / "stat").write_text(
                    f"{pid} (worker) name) S {parent} {pgid} {sid} " + "0 " * 15 + "876"
                )
            proc = procfs / "101"
            (proc / "cwd").symlink_to(root)
            (proc / "fd").mkdir()
            (proc / "fd/1").symlink_to(log)
            lock = state / "runner.lock"
            (proc / "fd/7").symlink_to(lock)
            exp = Experiment(read(ROOT / "config/pilot.json"))
            exp.base = old
            cmd = proc / "cmdline"
            cmd.write_bytes(b"unrelated\0")
            with acquire(lock) as held, patch("noscflow.cli.ROOT", root), patch(
                "os.getsid", return_value=101
            ), patch("os.getpgid", return_value=101), patch("os.killpg") as group, patch(
                "os.kill"
            ) as worker, patch(
                "noscflow.cli.launch"
            ) as start:
                with self.assertRaisesRegex(ValueError, "identify one detached runner"):
                    switch_pilot(exp, config, procfs)
                cmd.write_bytes(b"python\0-m\0noscflow.cli\0run\0--config\0" + bytes(config) + b"\0")
                switch_pilot(exp, config, procfs)
                group.assert_not_called()
                worker.assert_not_called()
                start.assert_not_called()
                exp.base = state / "new"

                def stop_group(pid, sig):
                    self.assertEqual(pid, 101)
                    held.close()
                    (proc / "stat").unlink()

                group.side_effect = stop_group
                worker.side_effect = lambda pid, sig: (procfs / str(pid) / "stat").unlink()
                switch_pilot(exp, config, procfs)
                self.assertEqual(worker.call_args.args[0], 102)
                self.assertTrue((procfs / "103/stat").is_file())
                start.assert_called_once_with(exp, config, None)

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
            data = {
                "data": {"view": str(view)},
                "anatomy": {"out": str(anat), "fs": None, "anatomy": {"t1": str(aseg)}},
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
                    self.assertIn("--fs-no-reconall", argv)
                    self.assertFalse(any(dest == "/fs" for _, dest, _ in binds))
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
                        transform = affine_file(
                            func / (r.prefix + "_from-run_to-T1w_mode-image_desc-coreg_xfm.txt"),
                            [np.eye(4)],
                        )
                        save(transform.with_suffix(".json"), {"GeneratedBy": [{"Name": "flirt"}]})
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
