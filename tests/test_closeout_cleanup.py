"""Exercise Linux2 cleanup only on synthetic, isolated job trees."""

from contextlib import ExitStack, redirect_stdout
import fcntl
from io import StringIO
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from noscflow import scratch
from noscflow.config import ROOT, VERSION, read, save
from noscflow.engine import stamps, statefile
from publication.closeout import cleanup as clean, reconcile


class CleanupTests(unittest.TestCase):
    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        self.tmp = Path(stack.enter_context(TemporaryDirectory())).resolve()
        stack.enter_context(redirect_stdout(StringIO()))
        self.pool = self.tmp / "scratch"
        self.projects = self.tmp / "projects"
        self.tool = self.projects / "new-checkout"
        stack.enter_context(
            patch.multiple(clean, SCRATCH=self.pool, PROJECTS=self.projects, ROOT=self.tool)
        )
        for repo, _ in clean.STUDIES.values():
            path = self.projects / repo / ".nosc/runner.lock"
            path.parent.mkdir(exist_ok=True, parents=True)
            path.touch()
        for name in ("split-reference", "retest", "sharedreward", "l1stats"):
            path = self.projects / ("nosc-" + name) / ".nosc" / name / "runner.lock"
            path.parent.mkdir(exist_ok=True, parents=True)
            path.touch()
        for names in clean.publish.EXPORTS.values():
            for name in names:
                path = self.tool / clean.publish.PUBLIC / name
                path.parent.mkdir(exist_ok=True, parents=True)
                path.write_bytes((reconcile.HERE / name).read_bytes())

        def collected(projects, tool):
            self.assertEqual(projects, self.projects)
            return {k: reconcile.rows(reconcile.HERE / k) for k in clean.publish.EXPORTS[tool]}

        self.collect = stack.enter_context(patch.object(clean.publish, "collect", side_effect=collected))
        self.pilot = self.projects / clean.PILOT
        self.sig = clean.PILOT_SIGNATURE
        self.stamp = "20261212T033500.000001Z"
        self.cfg = read(ROOT / "config/pilot.json")
        self.cfg["paths"]["scratch"] = str(self.pool)
        for root in (self.tool, self.pilot):
            save(root / "config/pilot.json", self.cfg)
        self.make_base(self.sig)
        with clean.study(self.sig) as exp:
            self.add_job(exp, "103.t1")
            self.add_job(exp, "103.data")
            self.add_job(exp, "103.anatomy")
            self.add_job(exp, "103.smoke")
            self.add_job(exp, "103.minimal-A")
            self.add_job(exp, "103.spatial-A")
            self.path = self.add_job(exp, "103.full-A", retry=True)
            self.qc = self.add_job(exp, "103.temporal-A")
            self.base = exp.base
        self.node = self.path / "fmriprep_26_0_wf/sub_103_wf/bold_apply_ses_01/node"
        self.node.mkdir(parents=True)
        self.file = self.node / "work.nii.gz"
        self.file.write_text("intermediate")
        os.utime(self.file, (1797046600, 1797046600))

    def make_base(self, sig):
        (self.pool / sig).mkdir(parents=True)
        name, revisions = clean.STUDIES[sig]
        base = self.projects / name / ".nosc" / sig
        save(
            base / "software.json",
            dict(
                analysis_signature=sig,
                workflow_commit=sorted(revisions)[0],
                registration="fsl-bbr",
                fmriprep=VERSION,
            ),
        )
        return base

    def add_job(self, exp, name, retry=False):
        job = next(j for j in exp.jobs if j.name == name)
        key = Path(exp.sig) / name / (self.stamp + ("-recompute" if retry else ""))
        log = exp.base / "logs" / (self.stamp + "_" + name + ".log")
        log.parent.mkdir(exist_ok=True)
        log.touch()
        root = exp.base.parents[1]
        out = root / "derivatives" / key
        out.mkdir(parents=True)
        product = dict(out=str(out), cache_recomputed=retry)
        f = out / "nosc-anatomy.json" if job.kind == "anatomy" else root / "work" / key / "verified.json"
        save(f, product)
        state = dict(
            status="completed",
            started=self.stamp,
            ended="20261212T043500.000001Z",
            generation=self.stamp,
            log=str(log),
            token=exp.token,
            files=stamps([f]),
            product=product,
            deps={n: self.stamp for n in job.deps},
        )
        save(statefile(exp.base, name), state)
        return self.pool / key

    def test_preview_opt_in_preserves_links_logs_failures_and_other_files(self):
        old = self.path.with_name(self.stamp)
        failed_g = self.pool / self.sig / "103.static-G" / self.stamp
        for p in (old, failed_g):
            p.mkdir(parents=True)
            (p / "diagnostic.nii").touch()
        (self.node / "logs.txt").touch()
        (self.node / "registration.h5").touch()
        later = self.node / "added-later.nii"
        later.touch()
        os.utime(later, (1798056600, 1798056600))
        (self.path / "elsewhere.nii").touch()
        (self.node / "link.nii").symlink_to(old / "diagnostic.nii")
        (self.node / "subdirectory").symlink_to(old, target_is_directory=True)
        (self.node / "hard.nii").hardlink_to(old / "diagnostic.nii")
        before = set(self.pool.rglob("*"))
        clean.run(pilot=True)
        clean.run(remove=True)
        self.assertEqual(set(self.pool.rglob("*")), before)
        self.collect.assert_not_called()
        clean.run(remove=True, pilot=True)
        self.assertEqual(self.collect.call_count, 4)
        self.assertEqual(set(self.pool.rglob("*")), before - {self.file})
        (receipt,) = (self.tool / "review/cleanup").glob("*.json")
        self.assertEqual(read(receipt)["status"], "verified")
        clean.run(remove=True, pilot=True)
        self.assertEqual(self.collect.call_count, 4)
        self.assertEqual(scratch.ROOT, ROOT)

    def test_busy_lock_or_wrong_audit_stops_before_deletion(self):
        with (self.pilot / ".nosc/runner.lock").open("rb") as fd:
            fcntl.flock(fd, fcntl.LOCK_EX)
            with self.assertRaisesRegex(ValueError, "Busy"):
                clean.run(True, True)
        (self.tool / clean.publish.PUBLIC / "retest-audit.tsv").write_text("wrong")
        with self.assertRaisesRegex(ValueError, "retest-audit.tsv"):
            clean.run(True, True)
        self.assertTrue(self.file.is_file())
        self.assertFalse((self.tool / "review").exists())

    def test_stale_qc_failed_attempt_and_missing_echo_are_ineligible(self):
        with clean.study(self.sig) as exp:
            f = statefile(self.base, "103.temporal-A")
            state = read(f)
            for s in (
                dict(state, status="running"),
                dict(state, status="failed"),
                dict(state, product={"echo2_unavailable": {"run": "missing"}}),
                dict(state, deps={}),
                dict(state, files={}),
            ):
                save(f, s)
                self.assertFalse(clean.plan(exp))
            save(f, state)
            rows = clean.plan(exp)
            self.assertEqual(len(rows), 1)
            self.file.write_text("newer data")
            with self.assertRaisesRegex(ValueError, "changed"):
                clean.apply(exp, rows)
            (self.node / "crash-1.txt").touch()
            with self.assertRaisesRegex(ValueError, "Crash"):
                clean.plan(exp)
        self.assertTrue(self.file.is_file())

    def test_cohort_needs_ownership_and_consumer_and_archives_diagnostics(self):
        cfg = clean.sb.config()
        cfg["paths"]["scratch"] = str(self.pool)
        sig = clean.sb.SOURCE
        base = self.make_base(sig)
        save(base / "config.json", cfg)
        with patch.object(clean.sb, "config", return_value=cfg), clean.study(sig) as exp:
            self.add_job(exp, "103.t1")
            self.add_job(exp, "103.data")
            path = self.add_job(exp, "103.anatomy")
            path.mkdir(parents=True)
            (path / "node.log").write_text("diagnostic")
            self.add_job(exp, "103.smoke")
            self.assertFalse(clean.plan(exp))
            job = next(j for j in exp.jobs if j.name == "103.anatomy")
            scratch.mark_success(exp, job, read(statefile(base, job.name)))
            rows = clean.plan(exp)
            self.assertEqual(len(rows), 1)
            clean.apply(exp, rows)
            self.assertFalse(path.exists())
            self.assertEqual(scratch.history(base)[0], 1)
            self.assertTrue(any((base / "scratch-history").glob("*.tar.gz")))
        self.assertTrue(self.file.is_file())
