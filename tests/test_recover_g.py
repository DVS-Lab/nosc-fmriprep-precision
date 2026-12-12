"""Exercise the one-time G handoff without Linux2, a container or imaging data."""

import importlib.util
import io
import os
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import nibabel as nb
import numpy as np

from noscflow import cli
from noscflow.config import ROOT, execution_token, read, runs, save, validate
from noscflow.engine import (
    acquire,
    getstate,
    schedule,
    selected_jobs,
    stamps,
    statefile,
    verified_states,
)
from noscflow.run import Experiment

spec = importlib.util.spec_from_file_location("recover", ROOT / "code/recover_g.py")
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)


class RecoveryTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.exp = exp = Experiment(validate(read(ROOT / "config/cohort.json")))
        self.assertEqual(exp.sig, g.TARGET)
        exp.c["paths"]["scratch"] = str(self.root / "scratch")
        exp.base = self.root / ".nosc" / exp.sig
        exp.public = self.root / "results" / ("cohort-" + exp.sig)
        self.base = self.root / ".nosc" / g.SOURCE
        mock = patch.object(g, "ROOT", self.root)
        mock.start()
        self.addCleanup(mock.stop)
        soft = dict(
            analysis_signature=g.SOURCE,
            workflow_commit=sorted(g.REVISIONS)[0],
            image_sha256="pinned",
            host_numpy="same",
        )
        save(self.base / "software.json", soft)
        save(self.base / "config.json", exp.c)
        exp.records = dict(acquisition=dict(sha256="abc", bytes=123))
        save(self.base / "files.json", exp.records)
        exp.software = dict(soft, analysis_signature=exp.sig, workflow_commit="new")
        exp.token = execution_token(exp.sig, exp.software)
        self.token = execution_token(g.SOURCE, soft)
        for job in exp.jobs:
            name = job.name
            if job.condition == "G":
                status = "failed" if job.kind == "static" else "blocked"
                state = dict(status=status, token=self.token, generation="old")
            else:
                path = self.root / name
                path.write_text("original")
                state = dict(
                    status="completed",
                    generation="old",
                    token=self.token,
                    deps={k: "old" for k in job.deps},
                    files=stamps([path]),
                    product={},
                )
            save(statefile(self.base, name), state)

    def test_only_g_runs_and_old_receipts_are_unchanged(self):
        exp = self.exp
        originals = {f: f.read_bytes() for f in (self.base / "jobs").iterdir()}
        calls = []

        def action(job, stamp, log):
            calls.append(job.name)
            return {}, [log]

        with redirect_stdout(io.StringIO()):
            g.import_products(exp)
            self.assertEqual(len(read(exp.base / "reuse.json")["jobs"]), 112)
            self.assertFalse(statefile(exp.base, "103.static-G").exists())
            self.assertTrue(
                schedule(
                    exp.base,
                    selected_jobs(exp.jobs, "G"),
                    exp.token,
                    action,
                    exp.c["resources"],
                    capacity=lambda n: 4,
                )
            )
        self.assertCountEqual(calls, [j.name for j in exp.jobs if j.condition == "G"])
        self.assertEqual(len(calls), 20)
        self.assertTrue(all(f.read_bytes() == b for f, b in originals.items()))
        self.assertTrue(
            all(
                s["status"] == "completed"
                for s in verified_states(exp.base, exp.jobs, exp.token).values()
            )
        )
        self.assertEqual(getstate(exp.base, "101.full-D")["imported_from"]["token"], self.token)

    def test_refuses_stale_dependencies_changed_software_and_conflicts(self):
        exp = self.exp
        with patch.object(exp, "token", "different"):
            with self.assertRaisesRegex(ValueError, "software"):
                g.import_products(exp)
        with patch.object(exp, "records", {}):
            with self.assertRaisesRegex(ValueError, "inputs"):
                g.import_products(exp)
        with patch.object(exp, "sig", "unreviewed"):
            with self.assertRaisesRegex(ValueError, "specific"):
                g.import_products(exp)
        name = "105.full-A"
        save(statefile(exp.base, name), {"status": "running"})
        with self.assertRaisesRegex(ValueError, "already has"):
            g.import_products(exp)
        self.assertFalse(statefile(exp.base, "103.t1").exists())
        (self.root / "101.t1").write_text("changed file")
        with self.assertRaisesRegex(ValueError, "stale"):
            g.import_products(exp)

    def test_saved_extractions_check_and_stop_on_wrong_value(self):
        exp = self.exp
        field = np.arange(16, dtype=np.uint16).reshape((2, 2, 2, 2))
        img = nb.Nifti1Image(field, np.eye(4))
        img.header.set_slope_inter(0.005125789903104305, -95.98323059082031)
        output = field[..., 0].astype(np.float32) * np.float32(0.005125789903104305) + np.float32(
            -95.98323059082031
        )
        nb.save(img, self.root / "src.nii")
        nb.save(nb.Nifti1Image(output, np.eye(4)), self.root / "dst.nii.gz")
        for p in exp.c["participants"]:
            key = Path(g.SOURCE) / (p["subject"] + ".static-G") / "old"
            save(
                self.root / "work" / key / "static-errors.json",
                {r.prefix: "G frame-zero extraction mismatch" for r in runs(p)},
            )
            for r in runs(p):
                stem = r.prefix.replace("_task-", "_acq-")
                a = self.root / "scratch" / key / r.prefix / (stem + "_fieldmaps.nii")
                b = (
                    self.root
                    / "bids"
                    / key
                    / r.folder.parent
                    / "fmap"
                    / (stem + "_fieldmap.nii.gz")
                )
                a.parent.mkdir(parents=True, exist_ok=True)
                b.parent.mkdir(parents=True, exist_ok=True)
                os.link(self.root / "src.nii", a)
                os.link(self.root / "dst.nii.gz", b)
        with redirect_stdout(io.StringIO()):
            self.assertEqual(g.check_fields(exp), 201)
        self.assertFalse(exp.base.exists())
        nb.save(nb.Nifti1Image(output + np.float32(0.01), np.eye(4)), self.root / "dst.nii.gz")
        with self.assertRaisesRegex(ValueError, "value mismatch"):
            g.check_fields(exp)

    def test_queue_exclusive_and_old_monitor_until_handoff(self):
        exp = self.exp
        with acquire(exp.base / "recovery.lock"), self.assertRaisesRegex(
            RuntimeError, "lock is held"
        ):
            g.queue(exp, 201)
        save(exp.base / "launch.json", dict(pid=123, waiting_for=g.SOURCE, log="new.log"))
        with patch.object(cli, "ROOT", self.root), patch.object(
            cli, "Experiment", return_value=exp
        ), patch.object(cli, "show_status") as show, redirect_stdout(io.StringIO()):
            cli.main(["status", "--config", str(ROOT / "config/cohort.json")])
            self.assertEqual(show.call_args.args[0].base, self.base)
            self.assertEqual(show.call_args.args[0].token, self.token)

    def test_detached_handoff_respects_runner_lock(self):
        """Use the real queue, locks, handoff and import. Replace only container work."""
        import time
        import subprocess

        exp = self.exp
        save(self.root / "config/cohort.json", exp.c)
        fake = self.root / "worker.py"
        fake.write_text(
            f"""import os, sys, importlib.util
from pathlib import Path
spec = importlib.util.spec_from_file_location("recovery",{g.__file__!r})
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)
g.ROOT = Path.cwd()
import noscflow.run
noscflow.run.ROOT = g.ROOT
g.head = lambda: "same"
def preflight(exp):
    exp.software = {exp.software!r}
    exp.token = {exp.token!r}
    exp.records = {exp.records!r}
def run(exp, only):
    assert os.getsid(0) == os.getpid()
    assert only == "G"
    assert (exp.base / "reuse.json").is_file()
    print("Verified handoff")
    return 0
g.Experiment.preflight = preflight
g.run_jobs = run
sys.exit(g.main())
"""
        )
        processes = []
        popen = subprocess.Popen

        def spawn(*args, **kwargs):
            processes.append(popen(*args, **kwargs))
            return processes[-1]

        with acquire(self.root / ".nosc/runner.lock"), patch.object(
            g, "head", return_value="same"
        ), patch.object(g, "__file__", str(fake)), patch.object(
            g.subprocess, "Popen", side_effect=spawn
        ):
            g.queue(exp, 201)
            receipt = read(exp.base / "launch.json")
            log = Path(receipt["log"])
            for _ in range(500):
                if "Waiting for" in log.read_text() or processes[0].poll() is not None:
                    break
                time.sleep(0.02)
            self.assertIn("Waiting for", log.read_text())
            self.assertFalse((exp.base / "reuse.json").exists())
            with self.assertRaisesRegex(RuntimeError, "lock is held"):
                g.queue(exp, 201)
        self.assertEqual(processes[0].wait(timeout=15), 0, log.read_text())
        self.assertIn("Verified handoff", log.read_text())
        self.assertNotIn("waiting_for", read(exp.base / "launch.json"))
