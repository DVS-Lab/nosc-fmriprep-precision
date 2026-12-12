"""Regressions for cohort scheduling, compatibility and held-out summaries."""

import copy
import csv
import io
import json
import os
import tempfile
import threading
import unittest
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import nibabel as nb
import numpy as np

from noscflow import dataset as ds
from noscflow.cohort import PILOT_SIGNATURE, PILOT_REVISION, check_run, pilot_candidates
from noscflow.config import ROOT, execution_token, holdouts, read, runs, save, signature, validate
from noscflow.derivatives import verify_members, reusable
from noscflow.engine import Job, graph, schedule, stamps, valid, verified_states
from noscflow.headers import check_headers
from noscflow.report import balanced_summary, matched_pairs, render
from noscflow.resources import Governor, allocated, limits, remaining
from noscflow.run import Experiment
from test_metrics import affine_file


class CohortTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.c = validate(read(ROOT / "config/cohort.json"))
        self.c["cohort"]["pilot_root"] = str(self.root)
        self.c["paths"]["scratch"] = str(self.root)
        self.exp = Experiment(self.c)
        self.exp.base = self.root / "state"

    def test_frozen_sample_and_resources(self):
        with (ROOT / "manifests/cohort-runs.tsv").open() as fd:
            rows = list(csv.DictReader(fd, delimiter="\t"))
        selected = {r.prefix: r.ses in holdouts(p) for p in self.c["participants"] for r in runs(p)}
        self.assertEqual(
            Counter(row["role"] for row in rows), {"training": 145, "held-out": 56, "excluded": 2}
        )
        self.assertEqual(selected, {r["run"]: r["role"] == "held-out" for r in rows if not r["reason"]})
        self.assertEqual(len({(r.sub, r.ses) for p in self.c["participants"] for r in runs(p)}), 45)
        self.assertEqual(sum(len(p["anatomical_sessions"]) for p in self.c["participants"]), 44)
        self.assertIn("sub-104_ses-05_task-mid_run-1", selected)
        pilot = Experiment(read(ROOT / "config/pilot.json"))
        self.assertNotEqual(self.exp.sig, pilot.sig)
        self.assertNotEqual(self.exp.public, pilot.public)
        self.assertNotEqual(PILOT_SIGNATURE, self.exp.sig)
        changed = copy.deepcopy(self.c)
        changed["resources"].update(jobs=3, max_cpus=64, max_memory_gib=100, downloads=4)
        changed["resources"]["stages"]["minimal"]["cpus"] = 12
        self.assertEqual(self.exp.sig, signature(validate(changed)))
        changed["participants"][0]["holdout_sessions"] = ["02", "05"]
        self.assertNotEqual(self.exp.sig, signature(changed))
        jobs = graph(self.c)
        names = [j.name for j in jobs]
        self.assertEqual(len(jobs), 132)
        self.assertEqual([j.kind for j in jobs[:4]], ["t1"] * 4)
        self.assertLess(names.index("101.minimal-D"), names.index("103.minimal-E"))
        self.assertLess(names.index("101.minimal-G"), names.index("103.minimal-B"))
        self.assertLess(names.index("101.minimal-C"), names.index("103.full-A"))
        self.assertTrue(
            all(names.index(k) < names.index(j.name) for j in jobs for k in (*j.deps, *j.after))
        )

    def test_measured_memory_is_not_charged_twice_and_smaller_jobs_fit(self):
        r = self.c["resources"]
        settings = limits(self.exp.base, r)
        free = remaining(
            settings,
            r,
            dict(cpus=128, busy_cpus=48, available_gib=100),
            [r["stages"]["full"]] * 2,
            40,
            60,
        )
        self.assertEqual(free["memory_gib"], 64)
        self.assertEqual(free["cpus"], 56)
        governor = Governor(self.exp)
        governor.free = dict(jobs=2, cpus=12, memory_gib=18)
        governor.shared = True
        governor.disk = [500, 500]
        governor.blocked = Counter()
        governor.admitted = []
        self.assertFalse(governor.admit(Job("103.full-A", "full", "103")))
        self.assertTrue(governor.admit(Job("104.anatomy", "anatomy", "104")))
        self.assertEqual(governor.free["memory_gib"], 6)
        governor.disk = [0, 0]
        self.assertFalse(governor.admit(Job("101.t1", "t1", "101")))
        self.assertEqual(governor.blocked["disk"], 1)
        a = self.root / "src"
        a.mkdir()
        (a / "file").write_bytes(os.urandom(20000))
        size = allocated([a])
        os.link(a / "file", a / "link")
        self.assertGreater(size, 0)
        self.assertEqual(allocated([a]), size)

    def test_live_admission_failure_recovery_and_reuse(self):
        exp = self.exp
        exp.src = self.root / "source"
        exp.base.mkdir()
        exp.token = "experiment"
        ran = Counter()
        simultaneous = threading.Barrier(4, timeout=8)
        out = io.StringIO()
        limits_path = exp.base / "limits.json"

        def execute(j, stamp, log):
            ran[j.name] += 1
            if j.kind == "t1":
                simultaneous.wait()
                if j.sub == "101":
                    save(limits_path, {"jobs": 5, "max_memory_gib": 100, "max_cpus": 64})
            if j.name == "101.anatomy" and ran[j.name] == 1:
                raise ValueError("one participant failed")
            if j.name == "104.minimal-D" and ran[j.name] == 1:
                raise ValueError("one comparison failed")
            log.write_text(stamp)
            missing = int(j.name == "105.data" and ran[j.name] == 1)
            return {"unavailable_files": missing}, [log]

        def launch():
            return schedule(
                exp.base, exp.jobs, exp.token, execute, self.c["resources"], governor=Governor(exp)
            )

        snap = dict(cpus=128, load=2.0, available_gib=168, memory_limit_gib=251)
        with patch("noscflow.resources.memory_cpu", side_effect=lambda: dict(snap)), patch(
            "noscflow.resources.process_usage", return_value=(0, 0)
        ), patch("noscflow.resources.cpu_ticks", return_value=(100, 95, 128)), patch(
            "noscflow.resources.shutil.disk_usage", return_value=SimpleNamespace(free=20 * 2**40)
        ), redirect_stdout(
            out
        ):
            self.assertFalse(launch())
            states = verified_states(exp.base, exp.jobs, exp.token)
            self.assertEqual(states["101.minimal-A"]["status"], "blocked")
            self.assertEqual(states["104.full-D"]["status"], "blocked")
            self.assertEqual(states["104.full-F"]["status"], "completed")
            self.assertEqual(states["103.full-A"]["status"], "completed")
            observations = [
                json.loads(s) for s in (exp.base / "utilization.jsonl").read_text().splitlines()
            ]
            self.assertEqual(observations[0]["active_count"], 4)
            self.assertEqual(observations[-1]["limits"]["jobs"], 5)
            self.assertEqual(observations[-1]["active_count"], 0)
            self.assertTrue(any(s["waiting"] for s in observations))
            self.assertTrue(launch())
            self.assertEqual(ran["103.full-A"], 1)
            self.assertEqual(ran["105.data"], 2)
            self.assertEqual(ran["105.anatomy"], 1)
            self.assertEqual(ran["105.minimal-A"], 2)
            self.assertEqual(ran["104.minimal-D"], 2)
            self.assertEqual(ran["104.minimal-E"], 1)
            self.assertEqual(ran["101.t1"], 1)
            self.assertEqual(len(ran), 132)

    def test_static_failure_preserves_successes_and_failed_files(self):
        exp = self.exp
        exp.c["resources"].update(exp.c["resources"]["stages"]["static"])
        person = {
            **self.c["participants"][0],
            "functional": [{"session": "01", "task": "mid", "runs": [1, 2]}],
        }
        a, b = runs(person)
        source = self.root / "dynamic"
        view = self.root / "G"
        work = self.root / "scratch"
        work.mkdir()
        folder = source / a.folder
        folder.mkdir(parents=True)
        voxels = np.arange(480, dtype="int16").reshape(4, 5, 6, 4)
        for run in (a, b):
            stem = run.prefix + "_echo-1_part-mag_bold"
            save(folder / (stem + ".json"), {"B0FieldIdentifier": run.field_id()})
            save(folder / (run.prefix + "_echo-1_part-phase_bold.json"), {})
            nb.save(nb.Nifti1Image(voxels, np.eye(4)), folder / (stem + ".nii.gz"))
        (folder.parent / "sub-103_ses-01_scans.tsv").write_text(
            "filename\n" + "".join("func/" + file.name + "\n" for file in folder.glob("*.nii.gz"))
        )

        def simulate(mode, binds, cmd, worker_dir):
            if worker_dir.name == b.prefix:
                (worker_dir / "failed.log").write_text("retained")
                raise RuntimeError("one fieldmap failed")
            if cmd[0] == "wk-medic":
                nb.save(
                    nb.Nifti1Image(voxels, np.eye(4)),
                    worker_dir / (Path(cmd[-1]).name + "_fieldmaps.nii"),
                )
            else:
                nb.save(
                    nb.Nifti1Image(voxels[..., 0], np.eye(4)),
                    view / Path(cmd[2]).relative_to("/static"),
                )

        clean, good, omitted = exp.static_view(source, view, person, self.root, work, simulate)
        self.assertEqual(good, [a])
        self.assertIn(b.prefix, omitted)
        self.assertTrue((work / b.prefix / "failed.log").exists())
        self.assertFalse(list(clean.rglob(b.prefix + "*")))
        self.assertTrue(list(view.rglob(b.prefix + "*")))
        self.assertNotIn(b.prefix, next(clean.rglob("*_scans.tsv")).read_text())
        self.assertEqual(len(list(clean.rglob("*_fieldmap.nii.gz"))), 1)

    def test_scratch_preview_checks_downstream_identity_and_protects_failed_attempt(self):
        import tarfile
        from noscflow.engine import acquire
        from noscflow.scratch import candidates, after_verification, history, mark_success, preview

        exp = self.exp
        exp.token = "verified"
        root = self.root.resolve()
        scratch = root / "scratch"
        exp.c["paths"]["scratch"] = str(scratch)
        job = Job("103.minimal-D", "minimal", "103", condition="D")
        gate = Job("103.spatial-D", "spatial", "103", deps=(job.name,), condition="D")
        exp.jobs = [job, gate]
        stamp = "20261212T033500.000001Z"
        folder = scratch / exp.sig / job.name
        failed = folder / stamp
        winner = folder / (stamp + "-recompute")
        for directory in (failed, winner):
            directory.mkdir(parents=True)
            (directory / "transient").write_text("work")
        (winner / "node.log").write_text("retained diagnostics")
        retained = root / "verified.txt"
        retained.write_text("saved")
        state = dict(
            status="completed",
            token=exp.token,
            generation=stamp,
            files=stamps([retained]),
            deps={},
            product={"cache_recomputed": True},
        )
        path = exp.base / "jobs" / (job.name + ".json")
        later = path.with_name(gate.name + ".json")
        save(path, state)
        mark_success(exp, job, state)
        self.assertFalse(candidates(exp))
        verified = {**state, "deps": {job.name: stamp}, "product": {}}
        save(later, verified)
        rows = preview(exp)
        self.assertEqual([row["path"] for row in rows], [str(winner)])
        self.assertTrue(winner.is_dir())
        after_verification(exp, gate.name)
        self.assertTrue(winner.is_dir())
        save(later, {**verified, "status": "running"})
        self.assertFalse(candidates(exp))
        save(later, {**verified, "product": {"omitted": {"run": "failed"}}})
        self.assertFalse(candidates(exp))
        save(later, verified)
        dependent = root / "dependent"
        dependent.symlink_to(winner / "transient")
        save(path, {**state, "files": stamps([dependent])})
        self.assertFalse(candidates(exp))
        save(path, state)
        with acquire(root / "runner.lock") as lock:
            exp.lock_fd = lock.fileno()
            exp.c["cohort"]["clear_verified_scratch"] = False
            after_verification(exp, gate.name)
            self.assertTrue(winner.is_dir())
            exp.c["cohort"]["clear_verified_scratch"] = True
            with patch("noscflow.scratch.archive_diagnostics", side_effect=OSError("archive failed")):
                after_verification(exp, gate.name)
            self.assertTrue(winner.is_dir())
            self.assertTrue(
                schedule(exp.base, exp.jobs, exp.token, exp, exp.c["resources"], capacity=lambda _: 2)
            )
            self.assertFalse(winner.exists())
            after_verification(exp, gate.name)
        self.assertEqual(history(exp.base)[0], 1)
        archive = next((exp.base / "scratch-history").glob("*.tar.gz"))
        with tarfile.open(archive, "r:gz") as tar:
            self.assertEqual(tar.extractfile("node.log").read(), b"retained diagnostics")
            self.assertNotIn("transient", tar.getnames())
        self.assertEqual((failed / "transient").read_text(), "work")
        self.assertEqual(retained.read_text(), "saved")
        self.assertEqual(
            verified_states(exp.base, exp.jobs, exp.token)[job.name]["status"], "completed"
        )
        self.assertFalse(candidates(exp))

    def test_multiple_holdouts_and_flexible_geometry(self):
        person = self.c["participants"][0]
        samples = runs(person)
        ref = self.root / "sub-103/func/sub-103_space-subject_boldref.nii.gz"
        ref.parent.mkdir(parents=True)
        ref.write_bytes(b"fixture")
        included = [r.prefix + "_bold.nii.gz" for r in samples if r.ses not in holdouts(person)]
        meta = ref.with_name(ref.name[:-7] + ".json")
        save(meta, dict(TemplateData=included, TemplateSpace=included))
        self.assertEqual(
            verify_members(self.root, samples, holdouts(person), "subject")[1], "intensity-held-out"
        )
        save(
            meta,
            dict(TemplateData=included + [samples[5].prefix + "_bold.nii.gz"], TemplateSpace=included),
        )
        with self.assertRaises(ValueError):
            verify_members(self.root, samples, holdouts(person), "subject")
        hdrs = {}
        for r in samples:
            for i in range(1, 5):
                for part in ("mag", "phase"):
                    hdrs[f"{r.prefix}_echo-{i}_part-{part}_bold.nii.gz"] = dict(
                        affine=np.eye(4),
                        shape=[10, 10, 12, 45 if r.task == "rest" else 50],
                        zooms=[2.7, 2.7, 2.97],
                        orientation="PSR" if r.task == "rest" else "LAS",
                    )
        self.assertEqual(len(check_headers(hdrs, person)), 54)
        for key in list(hdrs)[:8]:
            hdrs[key]["zooms"][-1] = 3.375
        with self.assertRaisesRegex(ValueError, "voxel sizes"):
            check_headers(hdrs, person)

    def test_verified_legacy_input_and_phase_mismatch_isolated(self):
        from noscflow.cohort import acquire_inputs

        p = self.c["participants"][0]
        p["functional"] = p["functional"][:4]
        rr = runs(p)
        raw = self.root / "bids_source" / self.c["dataset"]["commit"]
        self.exp.src = self.root / "cohort-source"
        raw.mkdir(parents=True)
        save(raw / "dataset_description.json", {"Name": "fixture", "BIDSVersion": "1.8.0"})
        for r in rr:
            save(raw / f"task-{r.task}_bold.json", {"RepetitionTime": 1.6})
            folder = raw / r.folder
            folder.mkdir(parents=True, exist_ok=True)
            for echo in range(1, 5):
                for part in ["mag", "phase"]:
                    name = f"{r.prefix}_echo-{echo}_part-{part}_bold"
                    save(
                        folder / (name + ".json"),
                        dict(
                            EchoTime=echo * 0.014,
                            TotalReadoutTime=0.02,
                            PhaseEncodingDirection="j-",
                            Units="arbitrary",
                        ),
                    )
                    n = 35 if r == rr[1] and part == "phase" else 36
                    img = nb.Nifti1Image(
                        np.arange(60 * n, dtype=np.int16).reshape((3, 4, 5, n)), np.eye(4)
                    )
                    nb.save(img, folder / (name + ".nii.gz"))
        from noscflow.config import checksum

        self.exp.records = {
            str(f.relative_to(raw)): {"sha256": checksum(f), "bytes": f.stat().st_size}
            for f in raw.rglob("*")
            if f.is_file()
        }
        for f in raw.rglob("*"):
            if f.is_file():
                f.chmod(0o440)
        with self.assertRaisesRegex(ValueError, "frame mismatch"):
            check_run(raw, rr[1])
        view = self.root / "view"
        with patch.object(self.exp, "validate_view", return_value=[]), patch.object(
            ds, "fetch_one", side_effect=AssertionError("unexpected fetch")
        ):
            result, _ = acquire_inputs(
                self.exp,
                Job("103.data", "data", "103"),
                p,
                view,
                self.root,
                self.root / "job.log",
                None,
            )
        self.assertEqual(set(result["omitted"]), {rr[1].prefix})
        self.assertEqual(len(result["runs"]), len(rr) - 1)
        self.assertFalse(list(view.rglob(rr[1].prefix + "_*")))
        for r in (rr[0], rr[-1]):
            path = r.folder / (r.prefix + "_echo-1_part-mag_bold.nii.gz")
            self.assertTrue((view / path).samefile(raw / path))
            table = next((view / r.folder.parent).glob("*_scans.tsv"))
            with table.open() as fd:
                rows = list(csv.DictReader(fd, delimiter="\t"))
            self.assertEqual(
                next(
                    item["boldref_template"] for item in rows if item["filename"] == "func/" + path.name
                ),
                "n/a" if r.ses == "02" else "include",
            )

    def test_run_level_pairing_and_session_balancing(self):
        items = {}
        for ses in ("01", "02", "03", "07", "09"):
            items[ses] = dict(
                row=dict(
                    participant="103",
                    session=ses,
                    task="mid",
                    run=1,
                    evaluation_session=ses in ("02", "07"),
                )
            )
        self.assertEqual(list(matched_pairs(items)), [("02", "01"), ("07", "09")])
        delta = [
            dict(
                heldout=True,
                all_runs_template=False,
                participant=sub,
                contrast="D-A",
                series="reference",
                metric="boundary_rank",
                difference=value,
                observation=f"sub-{sub}_ses-{ses}_task-mid_run-{n}",
            )
            for n, (sub, ses, value) in enumerate(
                [("103", "02", 0), ("103", "02", 0), ("103", "07", 2), ("104", "02", 5)]
            )
        ]
        result = balanced_summary(delta)
        self.assertEqual([r["median"] for r in result], [1, 5, 3])
        self.assertEqual(result[-1]["participants"], 2)
        self.assertEqual(result[-1]["sessions"], 3)
        render(self.root, self.exp.base, self.c, {"103.smoke": {"status": "pending"}})
        self.assertIn("02, 07, 11", (self.root / "qc/report.md").read_text())
        self.assertEqual(len((self.root / "qc/omissions.tsv").read_text().splitlines()), 3)

    def test_legacy_pilot_import_is_scoped_to_verified_motion_and_fields(self):
        r = runs(self.c["participants"][0])[0]
        base = self.root / ".nosc" / PILOT_SIGNATURE
        sw = dict(
            workflow_commit=PILOT_REVISION, analysis_signature=PILOT_SIGNATURE, image_sha256="test"
        )
        save(base / "software.json", sw)
        self.exp.software = {**sw, "workflow_commit": "new", "analysis_signature": self.exp.sig}
        first = r.prefix + "_echo-1_part-mag_bold.nii.gz"
        raw = self.root / r.folder / first
        raw.parent.mkdir(parents=True)
        a = np.arange(4 * 5 * 6 * 35, dtype=np.float32).reshape(4, 5, 6, 35)
        nb.save(nb.Nifti1Image(a, np.eye(4)), raw)
        self.exp.records = {
            k: {"sha256": "abc"}
            for k in (str(r.folder / first), "task-mid_bold.json", "dataset_description.json")
        }
        save(base / "files.json", self.exp.records)
        folder = self.root / "work"
        obs = folder / "observed"
        func = obs / r.folder
        func.mkdir(parents=True)
        fmap = func.parent / "fmap"
        fmap.mkdir()
        motion = affine_file(
            func / (r.prefix + "_from-orig_to-run_mode-image_desc-hmc_xfm.txt"), [np.eye(4)] * 35
        )
        hmc = func / (r.prefix + "_space-orig_desc-hmc_boldref.nii.gz")
        nb.save(nb.Nifti1Image(a[..., 0], np.eye(4)), hmc)
        stem = "sub-103_ses-01_run-1_fmapid-" + r.field_id() + "_desc-"
        field = fmap / (stem + "preproc_fieldmap.nii.gz")
        field_ref = fmap / (stem + "magnitude_fieldmap.nii.gz")
        sidecar = fmap / (stem + "preproc_fieldmap.json")
        nb.save(nb.Nifti1Image(a, np.eye(4)), field)
        nb.save(nb.Nifti1Image(a[..., 0], np.eye(4)), field_ref)
        save(sidecar, dict(Units="Hz", B0FieldIdentifier=r.field_id()))
        row = dict(
            motion=str(motion),
            hmc_ref=str(hmc),
            field=str(field),
            field_ref=str(field_ref),
            field_json=str(sidecar),
            n_frames=35,
            chain=["old-registration"],
            template=["old-template"],
        )
        product = {"condition": "A", "reference": "mean-field", "runs": {r.prefix: row}}
        receipt = folder / "verified.json"
        save(receipt, product)
        token = execution_token(PILOT_SIGNATURE, sw)
        for job in graph(read(ROOT / "config/pilot.json")):
            if job.name not in ("103.t1", "103.data", "103.anatomy", "103.smoke", "103.minimal-A"):
                continue
            is_min = job.name == "103.minimal-A"
            files = stamps([motion, hmc, field, field_ref, sidecar, receipt] if is_min else [raw])
            state = dict(
                generation="ok",
                status="completed",
                product=product if is_min else {},
                token=token,
                deps={k: "ok" for k in job.deps},
                files=files,
            )
            save(base / "jobs" / (job.name + ".json"), state)

        def donors():
            return pilot_candidates(self.exp, "103", [r], self.root, io.StringIO())

        self.assertFalse(valid(state, execution_token(self.exp.sig, self.exp.software), state["deps"]))
        old = donors()
        self.assertEqual(len(old), 1)
        self.assertEqual(set(reusable(old[0], r, False, "A", "full")), {motion, hmc, field, field_ref})
        self.exp.records[str(r.folder / first)]["sha256"] = "other"
        self.assertEqual(donors(), [])
        self.exp.records[str(r.folder / first)]["sha256"] = "abc"
        self.exp.software["image_sha256"] = "other"
        self.assertEqual(donors(), [])
        self.exp.software["image_sha256"] = "test"
        motion.touch()
        motion.write_text("stale")
        self.assertEqual(donors(), [])
