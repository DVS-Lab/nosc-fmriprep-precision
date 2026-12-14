import os
import contextlib
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import nibabel as nb
import numpy as np

from analysis.split import experiment as exp, report, runner
from analysis.transfer import inputs
from analysis.sbref.runner import Study
from noscflow.config import read, save
from test_transfer_runner import fixture


class SplitTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.work = self.root / "work"

    def test_prespecified_plan(self):
        plan = runner.plan()
        self.assertEqual(Study().sig, inputs.SBREF)
        self.assertEqual(len(set(plan)), 56)
        self.assertEqual(len(set(p.split("_")[0] for p in plan[:4])), 4)
        self.assertEqual(len(plan) * len(exp.KEYS), 672)
        for run in plan:
            p = exp.frame_plan(run, 265, 3)
            self.assertEqual(p["gap"], 62)
            a, b = p["evaluation"].values()
            self.assertLess(max(a) + 20, min(b))
            self.assertEqual(a[0], 3)
            for side in exp.BLOCKS:
                block = set(p["evaluation"][side])
                prior = set()
                for n in exp.SIZES:
                    frames = p["references"][f"{side}_{n:03d}"]
                    self.assertEqual(len(set(frames)), n)
                    self.assertTrue(prior < set(frames) <= block)
                    prior = set(frames)
        with self.assertRaises(ValueError):
            exp.frame_plan(plan[0], 222, 3)

    def source(self):
        data, echoes, regs = fixture(self.root / "data", n=225, dim=12)
        return dict(data=data, echoes=echoes, controls={k: regs[k] for k in "AD"})

    def test_paired_images_resume_and_report(self):
        source = self.source()
        prefix = source["data"]["prefix"]
        base = self.root / "base"

        def shifts(folder, anat, fd):
            for key in exp.KEYS:
                # Three mm to the left on the early block vs identity on late.
                shift = 3.0 if key.startswith("early") else 0
                (folder / (key + ".txt")).write_text(
                    "#Transform 0\nTransform: AffineTransform_double_3_3\n"
                    f"Parameters: 1 0 0 0 1 0 0 0 1 {shift} 0 0\nFixedParameters: 0 0 0\n"
                )

        with patch.object(runner, "register", shifts):
            result = runner.process(base, self.work, source, 1)
        self.assertEqual(len(result["rows"]), 12)
        frames = read(self.work / "frames.json")
        first, second = [nb.load(p).get_fdata() for p in source["echoes"]["paths"][:2]]
        np.testing.assert_allclose(
            nb.load(self.work / "early_100.nii.gz").get_fdata(),
            first[..., 1:101].mean(axis=-1),
            atol=1e-4,
        )
        np.testing.assert_array_equal(
            nb.load(self.work / "early_001.nii.gz").get_fdata(),
            first[..., frames["references"]["early_001"][0]],
        )
        np.testing.assert_allclose(
            nb.load(self.work / "late_test.nii.gz").get_fdata(),
            second[..., -100:].mean(axis=-1),
            atol=1e-4,
        )
        for row in result["rows"]:
            self.assertAlmostEqual(row["split_rms_mm"], 3.0)
            self.assertAlmostEqual(row["full_D_minus_sbref"], 0.0)
            if row["test"] == "late":
                self.assertAlmostEqual(row["overlap"], row["sbref"])
                self.assertNotEqual(row["disjoint"], row["sbref"])
            else:
                self.assertAlmostEqual(row["disjoint_minus_sbref"], 0.0)
        self.assertEqual(runner.completed(base, {prefix: source}), {prefix: result})
        report.write(base / "qc", [prefix], {prefix: result}, final=True)
        self.assertTrue((base / "qc/split.png").stat().st_size > 1000)
        self.assertIn("1/1 matched", (base / "qc/report.md").read_text())
        with self.assertRaises(ValueError):
            report.summarize([prefix], {prefix: {"rows": result["rows"][:-1]}})
        (self.work / "early_001.txt").write_text("changed\n")
        self.assertFalse(runner.completed(base, {prefix: source}))

    def test_supervisor_rechecks_sources_and_reuses_only_verified_runs(self):
        source = self.source()
        inputs = ({source["data"]["prefix"]: source}, {"inputs": "synthetic"})
        path = self.root / "live.json"
        mock_info = dict(cpus=128, load=1, available_gib=60)

        def identity(folder, anat, fd):
            template = Path(source["controls"]["A"]["chain"][0]).read_bytes()
            for key in exp.KEYS:
                (folder / (key + ".txt")).write_bytes(template)

        with contextlib.ExitStack() as stack:
            stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
            stack.enter_context(patch.object(runner, "HOME", self.root))
            stack.enter_context(patch.object(runner.os, "nice", side_effect=PermissionError))
            stack.enter_context(patch.object(runner, "memory_cpu", return_value=mock_info))
            stack.enter_context(patch.object(runner.shutil, "disk_usage")).return_value.free = (
                2000 * 2**30
            )
            check = stack.enter_context(patch.object(runner, "preflight", return_value=inputs))
            fit = stack.enter_context(patch.object(runner, "register", side_effect=identity))
            runner.run({"status": str(path)}, 3, 1)
            self.assertEqual(read(path)["stage"], "Verified")
            self.assertEqual(check.call_count, 2)
            runner.run({"status": str(path)}, 3, 1)
            self.assertEqual(fit.call_count, 1)
            check.side_effect = [inputs, (inputs[0], {"inputs": "changed"})]
            with self.assertRaisesRegex(ValueError, "Final validation"):
                runner.run({"status": str(path)}, 3, 1)
            self.assertEqual(read(path)["stage"], "Stopped")

    def test_guards(self):
        self.work.mkdir()
        source = self.source()
        data, echoes = source["data"], source["echoes"]
        save(echoes["json"][0], {"EchoTime": 0.99})
        with self.assertRaisesRegex(ValueError, "Wrong native"):
            exp.prepare(self.work, data, echoes)
        with self.assertRaisesRegex(ValueError, "changed"):
            runner.check_source(source)

    def test_balancing_and_paired_differences(self):
        plan, results = [], {}
        for sub, visit, run, value in [
            (101, 1, 1, 0),
            (101, 1, 2, 10),
            (101, 2, 1, 1),
            (103, 1, 1, 7),
        ]:
            prefix = f"sub-{sub}_ses-{visit:02d}_task-mid_run-{run}"
            plan.append(prefix)
            rows = []
            for test, train in (exp.BLOCKS, exp.BLOCKS[::-1]):
                for n in exp.SIZES:
                    delta = value + (1 if test == "early" else -1)
                    rows.append(
                        dict(
                            run=prefix,
                            test=test,
                            train=train,
                            frames=n,
                            sbref=10.0,
                            full_D_minus_sbref=3.0,
                            boundary_fraction=0.9,
                            disjoint_minus_sbref=delta,
                            overlap_minus_disjoint=-1.0,
                            disjoint=delta if n == 100 else 0,
                            split_rms_mm=1.0,
                        )
                    )
            results[prefix] = dict(rows=rows)
        plan.append("sub-104_ses-01_task-rest_run-1")
        output = report.summarize(plan, results)
        row = next(
            r
            for r in output["summary"]
            if r["participant"] == "pooled" and r["comparison"] == "disjoint_100_minus_1"
        )
        self.assertEqual(
            (row["people"], row["visits"], row["observations"], row["expected"]), (2, 3, 4, 5)
        )
        self.assertEqual(row["median"], 5.0)
        self.assertEqual((row["minimum"], row["maximum"]), (3, 7))

    def test_container_mounts_and_headroom(self):
        source = self.source()
        with patch.object(runner, "invoke") as invoke:
            runner.register(self.work, source["data"]["anatomy"], 42)
        argv = invoke.call_args.args[0]
        self.assertEqual(argv[-15:-12], ["python", "-I", "/register.py"])
        self.assertEqual(tuple(argv[-12:]), exp.KEYS)
        self.assertEqual(sum(":/split-anat/" in a and a.endswith(":ro") for a in argv), 3)
        self.assertNotIn("recon-all", argv)
        info = dict(available_gib=64, load=5, cpus=128)
        self.assertEqual(runner.slots(6, 2, info, 2000), 4)
        self.assertEqual(runner.slots(6, 0, info, 701), 0)
        self.assertEqual(runner.slots(6, 0, dict(info, available_gib=26), 2000), 0)

    @unittest.skipUnless(os.environ.get("NOSC_NATIVE_INTEGRATION"), "Needs the rc1 workflow source")
    def test_registration_graph(self):
        from analysis.split.register import workflow

        for name in ("t1", "mask", "dseg", "early_001"):
            (self.root / (name + ".nii.gz")).touch()
        with patch("niworkflows.func.util.get_template", return_value=self.root / "t1.nii.gz"):
            wf = workflow(self.root, self.root, "early_001")
            nodes = wf.list_node_names()
            self.assertIn("fsl_bbr_wf.mri_coreg", nodes)
            self.assertIn("fsl_bbr_wf.flt_bbr", nodes)
            self.assertIn("save_transform", nodes)
            self.assertIn("enhance_and_skullstrip_bold_wf.n4_correct", nodes)
            self.assertEqual(wf.get_node("fsl_bbr_wf.flt_bbr").inputs.dof, 6)
            self.assertTrue(wf._create_flat_graph().nodes)


if __name__ == "__main__":
    unittest.main()
