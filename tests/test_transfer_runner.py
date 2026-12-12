"""Fixed-image comparisons, transform direction, launch capacity and native reuse."""

from __future__ import annotations
from contextlib import ExitStack
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
import os
import tempfile
import unittest
from unittest.mock import patch

import nibabel as nb
import numpy as np

from analysis.fit_resources import SCHEDULING_REVISIONS, record_software, result_id
from analysis.sharedreward import model
from analysis.sharedreward.inputs import digest
from analysis.sharedreward.jobs import fsl
from analysis.transfer import images, inputs, jobs, report, runner
from noscflow.config import checksum, read, save
from noscflow.engine import acquire, stamps


def fixture(root, n=12, dim=10):
    rng = np.random.default_rng(550)
    root.mkdir(exist_ok=True, parents=True)
    shape = (dim, dim, dim)
    x, y, z = np.mgrid[:dim, :dim, :dim]
    radius = np.sqrt(sum((a - dim / 2) ** 2 for a in (x, y, z)))
    inside = radius < dim * 0.42
    grid = np.diag([3.0, 3.0, 3.0, 1.0])

    def image(name, values):
        path = root / (name + ".nii.gz")
        img = nb.Nifti1Image(values.astype(np.float32), grid)
        if img.ndim == 4:
            img.header.set_zooms((3.0, 3.0, 3.0, 1.615))
        nb.save(img, path)
        return str(path)

    def transform(name, shift=0.0, frames=1):
        path = root / (name + ".txt")
        path.write_text(
            "".join(
                f"#Transform {i}\nTransform: AffineTransform_double_3_3\nParameters: 1 0 0 0 1 0 0 0 1 {shift} 0 0\nFixedParameters: 0 0 0\n"
                for i in range(frames)
            )
        )
        return str(path)

    reference = image("ref", inside * (1000 + 10 * x + y + z))
    mask = image("mask", inside)
    anatomy = dict(
        t1=reference, mask=mask, dseg=image("dseg", inside.astype(int) + (radius < dim * 0.25))
    )
    te = [0.0138, 0.03154, 0.04928, 0.06702]
    paths, meta = [], []
    for i, t in enumerate(te, 1):
        signal = inside * (1500 + 10 * x + y + z) * np.exp(-t / 0.05)
        values = signal[..., None] + rng.normal(size=(*shape, n)) * 6.0
        values[..., 0] += 400
        paths.append(image("echo" + str(i), values))
        meta.append(str(root / f"echo{i}.json"))
        save(meta[-1], {"EchoTime": t})
    cf = root / "confounds.tsv"
    columns = ["non_steady_state_outlier00", "cosine00", "cosine01", *model.MOTION, *model.ACOMPCOR]
    matrix = rng.normal(size=(n, len(columns)))
    matrix[:, 0] = np.arange(n) == 0
    np.savetxt(cf, matrix, comments="", header="\t".join(columns), delimiter="\t")
    events = root / "events.tsv"
    events.write_text(
        "onset\tduration\ttrial_type\n"
        + "".join(f"{5+i*5}\t1.2\t{name}\n" for i, name in enumerate(model.EVS[2:] * 8))
    )
    prefix = "sub-103_ses-01_task-sharedreward_run-1"
    data = dict(
        prefix=prefix,
        n_frames=n,
        mask=mask,
        echo2=paths[1],
        echo2_json=meta[1],
        confounds=str(cf),
        events=str(events),
        events_sha256=checksum(events),
        motion=transform("motion", frames=n),
        hmc_ref=reference,
        anatomy=anatomy,
        tr_s=1.615,
        echo_time_s=te[1],
        field=image("field", np.zeros((*shape, n))),
    )
    data["stamps"] = stamps(root.iterdir())
    echoes = dict(paths=paths, json=meta, echo_times_s=te, stamps=stamps(paths + meta))
    regs = {}
    for c in report.CONDITIONS:
        chain = [transform(c, 3.0 if c in "BE" else 0.0)]
        if c in "EF":
            chain.append(transform(c + "shared", -3.0 if c == "E" else 0.0))
        regs[c] = dict(data, condition=c, ref=reference, chain=chain, stamps=stamps(chain))
    return data, echoes, regs


class TransferTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.data, self.echoes, self.regs = fixture(self.root / "source")
        self.task = jobs.Task(self.data["prefix"], "mean", "sharedreward", True)

    def test_plan(self):
        tasks = jobs.plan(True, True)
        self.assertEqual(len(tasks), 201 + 179 * 2)
        self.assertEqual(len({j.name for j in tasks}), len(tasks))
        self.assertEqual(sum(j.kind == "primary" and j.paired for j in tasks), 96)
        self.assertEqual(sum(j.kind == "primary" for j in jobs.plan(False, False)), 90)
        self.assertEqual([j.task for j in tasks if j.kind == "primary"][:48], ["sharedreward"] * 48)

    def test_native_mean_excludes_initial_and_itk_sign(self):
        native = images.native_mean(self.root, self.data)
        mean = nb.load(native["mean"]).get_fdata()
        np.testing.assert_allclose(
            mean, nb.load(self.data["echo2"]).get_fdata()[..., 1:].mean(axis=3), atol=0.0001
        )
        for c in "ABE":
            folder = self.root / c
            folder.mkdir()
            out = images.project(folder, self.data, self.regs[c], native, "frames")
            actual = nb.load(out["mean"]).get_fdata()
            if c == "B":
                np.testing.assert_allclose(actual[1:], mean[:-1])
            else:
                np.testing.assert_allclose(actual, mean)
        with self.assertRaisesRegex(ValueError, "different field"):
            images.check_registration(self.data, dict(self.regs["A"], field=self.data["echo2"]))

    def test_combine_excludes_first_frame_and_checks_grid(self):
        folder = self.root / "combination"
        folder.mkdir()

        def fake(argv, **kw):
            self.assertEqual(argv[argv.index("--exclude") + 1], "0:1")
            self.assertIn("--interpolate-failing-voxels", argv)
            self.assertNotIn("participant", argv)
            nb.save(nb.load(self.data["echo2"]), folder / "desc-optcom_bold.nii.gz")

        with patch.object(images.subprocess, "run", side_effect=fake):
            self.assertIn("bold", images.combine(folder, self.data, self.echoes, 1))
        with self.assertRaisesRegex(ValueError, "Incompatible echo"):
            images.combine(
                folder, self.data, dict(self.echoes, echo_times_s=[0.012, 0.03, 0.05, 0.08]), 1
            )

    def test_missing_chain_then_resume_without_native_recomputation(self):
        def register(ctx, prefix, c):
            return self.regs[c]

        old = self.regs.pop("B")

        def evaluate():
            return jobs.evaluate(self.root, None, self.task, "echo2", execute=True)

        with patch.object(inputs, "resolve", return_value=self.data), patch.object(
            inputs, "registration", side_effect=register
        ):
            first = evaluate()
            self.assertFalse(first["errors"])
            self.assertEqual(len(first["records"]), 5)
            self.regs["B"] = old
            with patch.object(images, "native_mean", side_effect=AssertionError):
                second = evaluate()
                self.assertEqual(len(second["records"]), 6)
                self.assertFalse(second["errors"])
                self.assertEqual(len({r["frame_key"] for r in second["records"]}), 1)
                Path(second["records"][0]["mean"]).write_bytes(b"invalid")
                third = evaluate()
                self.assertNotEqual(third["records"][0]["mean"], second["records"][0]["mean"])
                self.assertEqual(third["records"][1], second["records"][1])

    def test_admission(self):
        q = jobs.plan(True, True)
        rows = {j.name: dict(work="mean" if j.kind == "mean" else "combine") for j in q}
        info = dict(cpus=128, load=8, available_gib=30)
        self.assertEqual(
            [j.kind for j in runner.admission(q, rows, [], info, 11000, 2, False)], ["mean"] * 2
        )
        info["available_gib"] = 110
        a = runner.admission(q, rows, [], info, 11000, 2, True)
        self.assertEqual(sum(j.kind == "primary" for j in a), 1)
        self.assertFalse(runner.admission(q, rows, [], info, 780, 2, True))
        self.assertFalse(any(j.kind == "sensitivity" for j in a))

        fits = [j for j in q if j.kind == "primary"][:4]
        for j in fits[1:]:
            rows[j.name]["work"] = "fit"
        info["available_gib"] = 28
        self.assertEqual(runner.admission(fits, rows, [], info, 11000, 4, False), fits[1:3])
        self.assertEqual(runner.admission(fits, rows, [], info, 812, 4, False), fits[1:2])
        self.assertEqual(runner.admission(fits, rows, [], info, 11000, 4, True), fits[1:2])
        self.assertFalse(runner.admission(fits[:2], rows, fits[2:], info, 11000, 2, False))

    def test_fit_budget_requires_a_verified_combination(self):
        j = jobs.Task(self.task.prefix, "primary", self.task.task, True)
        sensitivity = jobs.Task(j.prefix, "sensitivity", j.task, True)
        with patch.object(inputs, "resolve", return_value=self.data), patch.object(
            inputs, "echoes", return_value=self.echoes
        ), patch.object(images, "combine", side_effect=AssertionError), patch.object(
            jobs.l1, "fit", side_effect=AssertionError
        ):
            self.assertEqual(jobs.evaluate(self.root, None, j, "echo2")["work"], "fit")
            self.assertEqual(jobs.evaluate(self.root, None, j, "optcom")["work"], "combine")
            combined = self.root / "combined.nii.gz"
            combined.write_bytes(b"output")
            jobs.stage(
                self.root,
                j.prefix + ".optcom",
                [self.data, self.echoes],
                lambda d: jobs.artifacts({"bold": str(combined)}),
                True,
            )
            for task in [j, sensitivity]:
                self.assertEqual(jobs.evaluate(self.root, None, task, "optcom")["work"], "fit")
            projected = jobs.evaluate(
                self.root, None, j, "optcom", execute=True, admitted="project"
            )
            self.assertEqual((projected["errors"], projected["work"]), ([], "fit"))
            combined.unlink()
            changed = jobs.evaluate(self.root, None, j, "optcom", execute=True, admitted="fit")
            self.assertEqual(
                (changed["errors"], changed["work"], changed["ready"]), ([], "combine", True)
            )

    def test_fit_budget_reuses_legacy_results_and_records_current_software(self):
        with patch.object(runner, "fsl", return_value={"version": "6.0.7.18"}):
            for sw in [runner.software("echo2"), runner.identity(runner.fsl())]:
                files = sw["files"].copy()
                for name, (current, original) in SCHEDULING_REVISIONS.items():
                    if name in files:
                        self.assertEqual(files[name], current)
                        files[name] = original
                previous = {**sw, "files": files}
                self.assertEqual(result_id(sw), digest(previous))
                different = {
                    **sw,
                    "files": {**sw["files"], "analysis/sharedreward/model.py": "new"},
                }
                self.assertNotEqual(result_id(different), digest(previous))
                self.assertNotEqual(result_id({**sw, "fsl": "new"}), digest(previous))
                changed = {**sw, "files": {**sw["files"], "analysis/sharedreward/runner.py": "new"}}
                self.assertNotEqual(result_id(changed), digest(previous))
                base = self.root / digest(previous)[:16]
                record_software(base, previous)
                record_software(base, sw)
                self.assertEqual(read(base / "software.json"), sw)
                self.assertEqual(read(base / "software" / (digest(previous) + ".json")), previous)

    def test_detached_relaunch_guard(self):
        home = self.root / "h"
        lock = home / "runner.lock"
        base = home / "base"
        output = base / "qc"
        sw = {"test": True}
        args = SimpleNamespace(jobs=1, series="optcom", mid=True, sensitivity=True)
        popen = subprocess.Popen
        procs = []
        code = """import os,sys
fd=int(os.environ['L1_LOCK'])
assert os.getsid(0)==os.getpid()
assert '--mid' in sys.argv and '--sensitivity' in sys.argv
assert sys.stdin.read()==''
assert os.fstat(fd)
print('detached',flush=True)
"""

        def child(argv, **kwargs):
            proc = popen([sys.executable, "-c", code, *argv[3:]], **kwargs)
            procs.append(proc)
            return proc

        with patch.object(runner, "HOME", home), patch.object(runner, "LOCK", lock), patch.object(
            runner.subprocess, "Popen", side_effect=child
        ):
            with acquire(lock):
                with self.assertRaises(RuntimeError):
                    runner.launch(base, output, sw, args)
            runner.launch(base, output, sw, args)
            self.assertEqual(procs[0].wait(timeout=15), 0)
            last = read(home / "launch.json")
            self.assertEqual(Path(last["log"]).read_text().strip(), "detached")
            self.assertFalse(runner.locked(lock))

    @unittest.skipUnless(
        os.getenv("NOSC_NATIVE_INTEGRATION"), "requires host t2smap 26.1.0 and FSL"
    )
    def test_native_integration(self):
        data, echoes, regs = fixture(self.root / "integration", n=265, dim=24)

        # Use the real installed t2smap entry point, adapting only container paths.
        def local(c, mode, binds, argv):
            return [
                x.replace("/work/", str(binds[1][0]) + "/").replace(
                    "/echoes/", str(binds[0][0]) + "/"
                )
                for x in argv
            ]

        tasks = [
            jobs.Task(data["prefix"], k, "sharedreward", True)
            for k in ("mean", "primary", "sensitivity")
        ]
        sw = dict(fsl=fsl())
        args = SimpleNamespace(series="optcom", mid=False, sensitivity=True, jobs=2)
        base = self.root / "jobs-base"
        with ExitStack() as stack:
            stack.enter_context(patch.object(images, "apptainer", side_effect=local))
            stack.enter_context(patch.object(inputs, "resolve", return_value=data))
            stack.enter_context(patch.object(inputs, "echoes", return_value=echoes))
            stack.enter_context(
                patch.object(inputs, "registration", side_effect=lambda ctx, p, c: regs[c])
            )
            stack.enter_context(patch.object(inputs, "snapshot", return_value=None))
            stack.enter_context(patch.object(runner, "check_image"))
            stack.enter_context(
                patch.object(
                    runner, "memory_cpu", return_value=dict(available_gib=120, cpus=128, load=4)
                )
            )
            stack.enter_context(
                patch.object(runner.shutil, "disk_usage", return_value=SimpleNamespace(free=2**41))
            )
            stack.enter_context(patch.object(runner.os, "nice"))
            lock = stack.enter_context(acquire(self.root / "lock"))
            for _ in range(2):
                rc = runner.supervise(
                    base, self.root / "out", [self.root, self.root], sw, tasks, args, lock.fileno()
                )
                if rc:
                    for p in base.rglob("*.log"):
                        print(p.name, p.read_text()[-1600:])
                self.assertEqual(rc, 0)
            self.assertEqual(len(list(base.rglob("t2smap.log"))), 1)
            self.assertEqual(len(list(base.rglob("feat.log"))), 2)
            self.assertTrue((self.root / "out/nuisance.md").exists())
