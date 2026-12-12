"""Bounded read-ahead while the cohort scheduler waits."""

import hashlib
import importlib.util
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from noscflow.config import ROOT, read, save, signature
from noscflow.engine import acquire

spec = importlib.util.spec_from_file_location("prefetch", ROOT / "code/prefetch.py")
pf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pf)


class PrefetchTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.src = self.root / "source"
        self.prior = self.root / "pilot"
        self.cache = self.root / "cache"
        self.cache.mkdir()
        self.tmp = self.root / "temporary"
        self.c = read(ROOT / "config/cohort.json")
        self.c["cohort"]["pilot_root"] = str(self.prior)
        self.c["paths"]["sources"] = [str(self.cache)]
        self.base = self.root / ".nosc" / signature(self.c)
        self.raw = b"test image bytes"
        self.info = dict(sha256=hashlib.sha256(self.raw).hexdigest(), bytes=len(self.raw))
        self.names = [
            "sub-101_bold.nii.gz",
            "sub-103_T1w.nii.gz",
            "sub-104_bold.nii.gz",
            "sub-105_T1w.nii.gz",
        ]
        self.records = dict.fromkeys(self.names, self.info)
        for key in self.names:
            (self.cache / key).write_bytes(self.raw)

    def test_budget_and_priority(self):
        r = self.c["resources"]
        snap = dict(available_gib=54.23, load=6.71, cpus=128)
        self.assertEqual(pf.hold_reason(snap, r, 12655), "")
        self.assertEqual(pf.hold_reason(dict(snap, available_gib=37), r, 12655), "RAM")
        self.assertEqual(pf.hold_reason(snap, r, 703), "disk")
        self.assertEqual(pf.hold_reason(dict(snap, load=123), r, 12655), "CPU")
        self.prior.mkdir()
        self.src.mkdir()
        (self.prior / self.names[0]).touch()
        (self.src / self.names[-1]).touch()
        self.assertEqual(pf.missing(self.records, self.src, self.prior), self.names[1:3])

    def test_verified_streams_yield_without_job_receipts(self):
        with patch.object(pf, "ROOT", self.root), patch.object(
            pf, "inputs", return_value=self.records
        ), patch.object(pf.os, "nice"), patch.object(pf, "hold_reason", return_value=""), patch.object(
            pf, "memory_cpu", return_value={}
        ):
            self.assertFalse(pf.idle(self.base))
            with acquire(self.root / ".nosc/runner.lock"):
                self.assertTrue(pf.idle(self.base))
                pf.run(self.c, self.base)
                self.assertFalse((self.base / "jobs").exists())
                dest = self.root / "bids_source" / self.c["dataset"]["commit"]
                for key in self.names:
                    self.assertEqual((dest / key).read_bytes(), self.raw)
                    self.assertFalse((dest / key).stat().st_mode & 0o222)
                save(self.base / "jobs/101.t1.json", {"status": "running"})
                self.assertFalse(pf.idle(self.base))

    def test_racing_supervisor_wins(self):
        k = self.names[0]

        def publish():
            calls.append(1)
            if len(calls) == 2:
                self.src.mkdir()
                (self.src / k).write_bytes(b"supervisor")
            return True

        calls = []
        self.assertEqual(
            pf.fetch_one(k, self.records, self.src, self.tmp, [self.cache], None, publish), 0
        )
        self.assertEqual((self.src / k).read_bytes(), b"supervisor")
        self.assertFalse((self.tmp / k).exists())
        ready = iter([True, False])
        k = self.names[1]
        self.assertEqual(
            pf.fetch_one(k, self.records, self.src, self.tmp, [self.cache], None, lambda: next(ready)),
            0,
        )
        self.assertFalse((self.src / k).exists())
        self.assertFalse((self.tmp / k).exists())
