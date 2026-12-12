"""Test read-only handoff, registration filters and independent restart behavior."""

from contextlib import redirect_stdout
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from analysis.sbref import runner as sr
from analysis.sbref.__main__ import SharedGovernor, update
from noscflow.config import execution_token, read, runs, save, signature
from noscflow.derivatives import sidecar
from noscflow.engine import schedule, stamps, statefile, verified_states
from noscflow.resources import Governor


class RerunTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        exp = self.exp = sr.Study(self.root / "original")
        exp.base = self.root / "new" / exp.sig
        exp.public = self.root / "results"
        exp.token = "new"
        self.sub = exp.c["participants"][0]["subject"]
        self.person = exp.c["participants"][0]
        self.r = runs(self.person)[0]
        self.old = exp.source / ".nosc" / sr.SOURCE
        self.soft = dict(
            analysis_signature=sr.SOURCE, workflow_commit=sorted(sr.LEGACY_REVISIONS)[0]
        )

    def fixtures(self):
        exp = self.exp
        exp.c["participants"] = [self.person]
        self.person["functional"] = [
            dict(session=self.r.ses, task=self.r.task, runs=[self.r.number])
        ]
        exp.jobs = [j for j in exp.jobs if j.sub == self.sub]
        self.view = self.root / "original" / "view"
        self.folder = self.view / self.r.folder
        self.folder.mkdir(parents=True)
        for i in range(1, 5):
            name = self.r.prefix + f"_echo-{i}_"
            image = self.folder / (name + "sbref.nii.gz")
            image.write_bytes(b"magnitude")
            save(sidecar(image), dict(ImageTypeText=["M"], EchoTime=i * 0.01))
            save(self.folder / (name + "part-mag_bold.json"), dict(EchoTime=i * 0.01))
        self.hmc = self.old / "hmc.nii.gz"
        self.mag_uri = f"bids:raw:{self.r.folder}/{self.r.prefix}_echo-1_part-mag_bold.nii.gz"
        save(sidecar(self.hmc), dict(Sources=[self.mag_uri]))
        self.uri = f"bids:raw:{self.r.folder}/{self.r.prefix}_echo-1_sbref.nii.gz"
        save(self.old / "config.json", sr.config())
        save(self.old / "software.json", self.soft)
        for job in exp.jobs:
            file = self.old / job.name
            file.write_text(job.name)
            product = {}
            files = [file]
            if job.kind == "data":
                files.extend(self.folder.iterdir())
                product = dict(view=str(self.view), runs=[self.r.prefix])
            if job.kind == "minimal":
                method = next(c for c in exp.c["conditions"] if c["id"] == job.condition)
                ref = self.old / (job.name + ".nii.gz")
                hmc = f"bids:prior:{self.r.folder}/{self.r.prefix}_part-mag_space-orig_desc-hmc_boldref.nii.gz"
                save(sidecar(ref), dict(Sources=[hmc]))
                product = dict(
                    condition=job.condition,
                    coreg=method["coreg"],
                    level="minimal",
                    reference=method["reference"],
                    runs={self.r.prefix: dict(ref=str(ref), hmc_ref=str(self.hmc))},
                )
                files.append(sidecar(ref))
            save(
                statefile(self.old, job.name),
                dict(
                    token=execution_token(sr.SOURCE, self.soft),
                    deps={d: "old" for d in job.deps},
                    status="completed",
                    generation="old",
                    files=stamps(files),
                    product=product,
                ),
            )

    def test_full_coverage_preserves_original_recovery(self):
        self.assertEqual(signature(sr.config()), sr.RECOVERY)
        self.assertNotIn(self.exp.sig, (sr.SOURCE, sr.RECOVERY))
        self.assertEqual(len(self.exp.jobs), 64)
        self.assertEqual(sum(len(runs(p)) for p in self.exp.c["participants"]), 201)
        self.assertEqual(
            [
                j.condition
                for j in self.exp.jobs
                if j.sub == self.sub and j.kind == "minimal" and not sr.imported(j)
            ],
            list("ABCE"),
        )
        self.assertTrue(all(j.kind not in ("static", "full", "temporal") for j in self.exp.jobs))
        self.assertEqual(self.exp.sig, sr.Study().sig)

    def test_resume_cannot_import_old_registrations(self):
        self.fixtures()
        exp = self.exp
        original = {p: p.read_bytes() for p in self.old.rglob("*.json")}
        called = []

        def action(j, stamp, log):
            called.append(j.name)
            return {}, [log]

        for n in range(2):
            with redirect_stdout(io.StringIO()):
                exp.import_verified(*exp.source_info())
                self.assertTrue(
                    schedule(
                        exp.base,
                        exp.jobs,
                        exp.token,
                        action,
                        exp.c["resources"],
                        capacity=lambda n: 3 - n,
                    )
                )
            v = verified_states(exp.base, exp.jobs, exp.token)
            self.assertTrue(all(r["status"] == "completed" for r in v.values()))
            self.assertEqual(
                {name for name, s in v.items() if s["generation"] == "old"},
                {j.name for j in exp.jobs if sr.imported(j)},
            )
        self.assertEqual(sorted(called), sorted(j.name for j in exp.jobs if not sr.imported(j)))
        self.assertTrue(all(file.read_bytes() == data for file, data in original.items()))

    def test_reject_stale_source_and_mismatched_config(self):
        self.fixtures()
        (self.old / (self.sub + ".anatomy")).write_text("changed")
        with self.assertRaisesRegex(ValueError, "stale"):
            self.exp.import_verified(*self.exp.source_info())
        self.assertFalse((self.exp.base / "jobs").exists())
        save(self.old / "config.json", dict(sr.config(), random_seed=999))
        with self.assertRaisesRegex(ValueError, "configuration"):
            self.exp.source_info()

    def test_filtered_registration_checks_sources_even_on_cache_retry(self):
        self.fixtures()
        exp = self.exp
        command = []
        hmc = self.hmc
        ref = self.root / "fresh.nii.gz"

        def process(self, job, p, cond, runlist, out, local, log, call, get, allow_cache):
            call("run", [], ["--medic-boldref", cond["reference"]])
            return dict(
                condition=cond["id"],
                reference=cond["reference"],
                level="minimal",
                coreg=cond["coreg"],
                runs={runlist[0].prefix: dict(ref=str(ref), hmc_ref=str(hmc))},
            ), [ref]

        with patch.object(sr.Experiment, "process", process), redirect_stdout(io.StringIO()):
            for j in exp.jobs:
                if j.kind != "minimal" or sr.imported(j):
                    continue
                c = next(k for k in exp.c["conditions"] if k["id"] == j.condition)
                for cache in [True, False]:

                    def call(mode, binds, args):
                        command.append(args)

                    args = (
                        j,
                        self.person,
                        c,
                        [self.r],
                        self.root,
                        self.root,
                        None,
                        call,
                        lambda name: dict(view=str(self.view)),
                        cache,
                    )
                    save(sidecar(ref), dict(Sources=[self.uri]))
                    product, files = exp.process(*args)
                    self.assertEqual(
                        command[-1][-2:], ["--bids-filter-file", "/check/sbref-filter.json"]
                    )
                    self.assertEqual(read(self.root / "sbref-filter.json"), sr.SBREF_FILTER)
                    self.assertIn(str(sidecar(ref)), files)
                    self.assertTrue(product["sbref_audit"][self.r.prefix]["used"])
                    save(sidecar(ref), dict(Sources=["bids::fallback_boldref.nii.gz"]))
                    with self.assertRaisesRegex(ValueError, "expected SBRef"):
                        exp.process(*args)

    def test_prior_choices_and_phase_motion_guard(self):
        self.fixtures()
        old = sr.previous_sources(self.old, self.exp.jobs, execution_token(sr.SOURCE, self.soft))
        self.assertEqual(old["A"], {"motion_reference": 1})
        save(sidecar(self.hmc), dict(Sources=[self.mag_uri.replace("part-mag", "part-phase")]))
        with redirect_stdout(io.StringIO()), self.assertRaisesRegex(
            ValueError, "motion reference source"
        ):
            self.exp.import_verified(*self.exp.source_info())

    def test_other_supervisor_reservations(self):
        g = object.__new__(SharedGovernor)
        g.exp = self.exp
        g.r = self.exp.c["resources"]
        g.free = {"jobs": 4, "cpus": 40, "memory_gib": 60}
        g.snap = dict(available_gib=200, cohort_anon_gib=0)
        for sub in ["101", "103", "104"]:
            save(statefile(self.old, sub + ".full-A"), dict(status="running", pid=1))
        with patch.object(Governor, "begin"), patch("os.path.isdir", return_value=True), patch(
            "analysis.sbref.__main__.process_usage", return_value=(0, 80)
        ):
            g.begin([])
        self.assertEqual(g.free["memory_gib"], 32)
        self.assertEqual(g.free["cpus"], 32)
        self.assertEqual(g.snap["other_cohort_jobs"], 3)

    def test_audit_table_contains_verified_references_only(self):
        self.fixtures()
        exp = self.exp
        with redirect_stdout(io.StringIO()):
            exp.import_verified(*exp.source_info())
        qc = exp.public / "qc"
        qc.mkdir(parents=True)
        (qc / "report.md").write_text(
            "G contrasts the legacy static workflow with the complete dynamic workflow."
        )
        with patch("noscflow.report.summarize"):
            update(exp)
        self.assertIn("SBRef", (qc / "report.md").read_text())
        rows = (qc / "reference-sources.tsv").read_text().splitlines()
        self.assertEqual([s.split("\t")[1] for s in rows[1:]], ["D", "F"])
        self.assertTrue(all(s.split("\t")[3] == "0" for s in rows[1:]))
