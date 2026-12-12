"""Cohort-to-Shared Reward handoff, identity and resource tests."""

import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import nibabel as nb
import numpy as np

from analysis.sharedreward import inputs, jobs, runner
from noscflow.config import ROOT, checksum, execution_token, read, save
from noscflow.engine import acquire, graph, stamps
from test_metrics import affine_file


def fixture(root, task):
    sub = task["participant"]
    name = task["prefix"]
    base = root / ".nosc" / inputs.ORIGINAL
    cfg = read(ROOT / "config/cohort.json")
    (root / "manifests").mkdir()
    shutil.copyfile(inputs.MANIFEST, root / "manifests/cohort-runs.tsv")
    save(base / "config.json", cfg)
    soft = dict(analysis_signature=base.name, fmriprep="26.0.0rc1")
    save(base / "software.json", soft)
    token = execution_token(base.name, soft)
    paths = {k: str(root / (k + ".nii.gz")) for k in ("combined", "hmc_ref", "mask")}
    img = nb.Nifti1Image(np.ones((3, 4, 5), dtype=np.float32), np.eye(4))
    for path in paths.values():
        nb.save(img, path)
    paths["motion"] = str(affine_file(root / "motion.txt", [np.eye(4)] * task["frames"]))
    confounds = root / "confounds.tsv"
    confounds.write_text("trans_x\tnon_steady_state_outlier00\n" + "0\t0\n" * task["frames"])
    paths["confounds"] = str(confounds)
    rel = f"sub-{sub}/ses-{task['session']}/func/{name}_events.tsv"
    event = root / rel
    event.parent.mkdir(parents=True)
    event.write_text("onset\tduration\ttrial_type\n1\t1\tguess_face\n")
    save(base / "files.json", {rel: dict(sha256=checksum(event))})
    products = {
        "data": dict(view=str(root), runs=[name]),
        "anatomy": dict(anatomy=dict(mask=paths["mask"])),
        "full-A": dict(
            level="full",
            condition="A",
            template_membership="run-level",
            runs={name: dict(paths, n_frames=task["frames"])},
        ),
    }
    for job in graph(cfg):
        if (
            job.sub == sub
            and job.kind in ("t1", "data", "anatomy", "smoke", "minimal", "full")
            and job.condition in ("", "A")
        ):
            save(
                base / "jobs" / (job.name + ".json"),
                dict(
                    status="completed",
                    token=token,
                    generation="gen",
                    deps={j: "gen" for j in job.deps},
                    files=stamps([*paths.values(), event]),
                    product=products.get(job.name.split(".")[1], {}),
                ),
            )
    return base, paths, event


class TaskTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.task = inputs.plan()[0]
        self.base, self.paths, self.events = fixture(self.root, self.task)

    def test_plan_and_resource_bounds(self):
        tasks = inputs.plan()
        self.assertEqual(len(tasks), 630)
        self.assertEqual(len(set(t["id"] for t in tasks)), 630)
        self.assertEqual(sum(t["role"] == "held-out" for t in tasks), 168)
        self.assertTrue(
            all(t["session"] in {"01", "02", "06", "07", "10", "11"} for t in tasks[:336])
        )
        self.assertEqual(sum(t["frames"] == 255 for t in tasks), 7)
        sat = dict(cpus=128, load=40, available_gib=40)
        self.assertEqual(runner.capacity(4, sat, 2000), 4)
        self.assertEqual(runner.capacity(4, dict(sat, available_gib=28), 2000), 2)
        self.assertEqual(runner.capacity(4, dict(sat, available_gib=25.9), 2000), 0)
        self.assertEqual(runner.capacity(4, sat, 816), 2)
        self.assertEqual(runner.capacity(4, sat, 802), 0)
        self.assertEqual(runner.capacity(4, dict(sat, load=115), 2000), 0)
        self.assertFalse(runner.upstream_active(self.root))
        with acquire(self.root / ".nosc" / inputs.RECOVERY / "recovery.lock"):
            self.assertTrue(runner.upstream_active(self.root))

    def test_only_verified_runs_and_handoff_preserves_identity(self):
        snap = inputs.snapshot(self.root)
        inventory, records, ready = runner.collect(
            self.root, [self.task, inputs.plan()[1]], snap, "test", set()
        )
        self.assertEqual([i["status"] for i in inventory], ["ready", "waiting"])
        _, data, sha, token = ready[0]
        first = inputs.validate_inputs(self.task, data, sha)
        with self.assertRaisesRegex(ValueError, "Event file"):
            inputs.validate_inputs(self.task, data, "wrong")
        dst = self.base.parent / inputs.RECOVERY
        shutil.copytree(self.base, dst)
        soft = read(dst / "software.json")
        soft["analysis_signature"] = dst.name
        save(dst / "software.json", soft)
        for path in (dst / "jobs").glob("*.json"):
            s = read(path)
            s["imported_from"] = dict(token=s["token"])
            s["token"] = execution_token(dst.name, soft)
            save(path, s)
        self.assertEqual(inputs.snapshot(self.root)[0], inputs.ORIGINAL)
        save(dst / "reuse.json", dict(source=inputs.ORIGINAL))
        second = inputs.snapshot(self.root)
        self.assertEqual(second[0], inputs.RECOVERY)
        self.assertEqual(
            runner.collect(self.root, [self.task], second, "test", set())[2][0][-1], token
        )
        path = Path(self.paths["confounds"])
        path.write_text(path.read_text().replace("0\t0", "0\t1", 1))
        self.assertNotEqual(first, inputs.validate_inputs(self.task, data, sha))
        self.assertFalse(
            runner.collect(self.root, [self.task], inputs.snapshot(self.root), "test", set())[2]
        )

    def test_invalid_membership_and_stale_output(self):
        states = inputs.snapshot(self.root)[1]
        f = states[self.task["job"]]["product"]
        f["template_membership"] = "all-runs descriptive"
        with self.assertRaisesRegex(ValueError, "membership"):
            inputs.resolve(self.task, states)
        state = dict(status="completed", token="xyz", outputs=stamps([self.events]))
        self.assertTrue(jobs.reusable(state, "xyz"))
        self.assertFalse(jobs.reusable(state, "old"))
        self.events.write_text("changed")
        self.assertFalse(jobs.reusable(state, "xyz"))

    def test_report_includes_missing_conditions(self):
        runner.report(self.root, [])
        report = (self.root / "qc/report.md").read_text()
        self.assertIn("0 of 630", report)
        self.assertIn("pending", report)
