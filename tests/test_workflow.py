import copy
import hashlib
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import nibabel as nib
import numpy as np

from noscflow import dataset as ds
from noscflow.config import ROOT, read, runs, save, signature, validate
from noscflow.derivatives import project, reusable, verify_members
from noscflow.engine import (
    Job,
    acquire,
    active,
    getstate,
    graph,
    schedule,
    selected_jobs,
    verified_states,
)
from noscflow.headers import check_headers, describe
from noscflow.platform import apptainer, container_check_args, fmriprep_args, invoke, slots
from noscflow.cli import PUBLIC


class TempTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.tmp = Path(temp.name)
        self.c = validate(read(ROOT / "config/pilot.json"))
        self.p = self.c["participants"][0]
        self.r = runs(self.p)[0]


class PlanTests(TempTest):
    def test_container_check_uses_standard_library_platform(self):
        command = container_check_args("environment")
        checker = ROOT / "noscflow/container_check.py"
        argv = apptainer(self.c, "exec", [], command)
        self.assertIn(f"{checker}:{command[2]}:ro", argv)
        self.assertEqual(command[:3], container_check_args("associations", "103", "dynamic")[:3])
        # Model both the old script directory and a host-injected Python path.
        (self.tmp / "platform.py").write_text("raise ImportError('shadowed platform')\n")
        script = self.tmp / checker.name
        script.write_text("import platform, numpy\nprint(platform.system())\n")
        command[0], command[2] = sys.executable, str(script)
        subprocess.run(
            command,
            check=True,
            capture_output=True,
            cwd=self.tmp,
            env={**os.environ, "PYTHONPATH": str(self.tmp)},
        )

    def test_failed_command_shows_only_current_diagnostics(self):
        log = self.tmp / "preflight.log"
        log.write_text("previous attempt\n")
        with self.assertRaises(RuntimeError) as caught:
            invoke([sys.executable, "-c", "raise ValueError('missing required input')"], log)
        message = str(caught.exception)
        self.assertIn("ValueError: missing required input", message)
        self.assertNotIn("previous attempt", message)
        self.assertEqual(message.count(str(log)), 1)

    def test_matrix_and_arguments(self):
        expected = {
            "A": ("run", "mean-field"),
            "B": ("run", "first-field"),
            "C": ("run", "early-field"),
            "D": ("run", "corrected-bold"),
            "E": ("subject", "mean-field"),
            "F": ("subject", "corrected-bold"),
            "G": ("run", "static-first"),
        }
        for cond in self.c["conditions"]:
            i = cond["id"]
            self.assertEqual((cond["coreg"], cond["reference"]), expected[i])
            for level in ("minimal", "full"):
                cmd = fmriprep_args(self.c, "103", level, cond, True)
                self.assertEqual(cmd.count("--derivatives"), 1)
                first = cmd.index("--derivatives") + 1
                self.assertEqual(cmd[first : first + 2], ["anat=/anat", "prior=/prior"])
                self.assertEqual(cmd[cmd.index("--level") + 1], level)
                self.assertEqual("--medic-boldref" in cmd, i != "G")
                self.assertEqual("medic" in cmd, i == "G")
                self.assertEqual("--me-output-echos" in cmd, level == "full")
                self.assertTrue({"unbiased", "mcflirt", "T1w", "fmap-jacobian"} <= set(cmd))
                self.assertFalse({"--boldref", "--fs-subjects-dir", "--session-label"} & set(cmd))
                self.assertIn("--fs-no-reconall", cmd)
                self.assertEqual(cmd[cmd.index("--force") + 1], "bbr")
        self.assertIn("--fs-no-reconall", fmriprep_args(self.c, "103", "anatomy"))
        legacy = self.c.copy()
        legacy.pop("registration")
        self.assertIn("--fs-subjects-dir", fmriprep_args(validate(legacy), "103", "anatomy"))
        self.assertNotEqual(signature(legacy), signature(self.c))
        self.assertEqual([v["id"] for v in self.c["conditions"]], list("ADEFBCG"))
        self.assertEqual(len(runs(self.p)), 8)
        self.assertEqual(self.p["holdout_session"], "02")

    def test_validation_and_identity(self):
        f = copy.deepcopy(self.c)
        f["conditions"][0]["reference"] = "first-field"
        self.assertNotEqual(signature(f), signature(self.c))
        f["conditions"][0]["reference"] = "imaginary"
        with self.assertRaises(ValueError):
            validate(f)
        f = copy.deepcopy(self.c)
        f["participants"][0]["functional"] *= 2
        with self.assertRaises(ValueError):
            validate(f)
        f = copy.deepcopy(self.c)
        f["resources"]["jobs"] = 2
        self.assertEqual(signature(f), signature(self.c))

    def test_priorities_and_failed_optional_independence(self):
        jobs = graph(self.c)
        names = [j.name for j in jobs]
        for j in jobs:
            self.assertTrue(all(names.index(d) < names.index(j.name) for d in j.deps))
        self.assertLess(names.index("103.anatomy"), names.index("103.data"))
        self.assertFalse("103.minimal-A" in next(j.deps for j in jobs if j.name == "103.minimal-F"))
        self.assertIn("103.minimal-A", next(j.after for j in jobs if j.name == "103.minimal-F"))
        selected = selected_jobs(jobs, "F")
        self.assertIn("103.smoke", [j.name for j in selected])
        self.assertNotIn("103.minimal-A", [j.name for j in selected])

    def test_resource_headroom(self):
        r = self.c["resources"]
        self.assertEqual(slots(r, {"cpus": 128, "available_gib": 168, "load": 3.42}, 0), 4)
        self.assertEqual(slots(r, {"cpus": 48, "available_gib": 80, "load": 5}, 0), 1)
        self.assertEqual(slots(r, {"cpus": 128, "available_gib": 168, "load": 3.42}, 4), 0)
        self.assertEqual(slots(r, {"cpus": 32, "available_gib": 29, "load": 5}, 0), 0)
        self.assertEqual(slots(r, {"cpus": 32, "available_gib": 80, "load": 27}, 0), 0)

    def test_resume_and_required_output(self):
        jobs = [
            Job("a", "t1", "103"),
            Job("b", "minimal", "103", ("a",)),
            Job("c", "minimal", "103", ("a",), after=("b",)),
            Job("d", "full", "103", ("b",)),
        ]
        calls = []
        failed = True

        def action(j, stamp, log):
            calls.append(j.name)
            path = self.tmp / (j.name + stamp)
            if not (failed and j.name == "b"):
                path.write_text(j.name)
            return {}, [path]

        def run():
            return schedule(self.tmp, jobs, "x", action, self.c["resources"], capacity=lambda n: 1)

        self.assertFalse(run())
        self.assertEqual(getstate(self.tmp, "c")["status"], "completed")
        self.assertEqual(getstate(self.tmp, "d")["status"], "blocked")
        failed = False
        self.assertTrue(run())
        self.assertEqual(calls.count("a"), 1)
        self.assertEqual(calls.count("b"), 2)
        self.assertTrue(run())
        path = Path(next(iter(getstate(self.tmp, "a")["files"])))
        path.write_text("changed")
        self.assertEqual(verified_states(self.tmp, jobs, "x")["c"]["status"], "stale")
        self.assertTrue(run())
        self.assertEqual(calls.count("c"), 2)
        self.assertEqual(verified_states(self.tmp, jobs, "changed")["a"]["status"], "stale")

    def test_stale_running_and_lock(self):
        job = Job("a", "data", "103")
        save(self.tmp / "jobs/a.json", {"status": "running", "pid": 22})
        with acquire(self.tmp / "lock"):
            self.assertTrue(active(self.tmp / "lock"))
            with self.assertRaises(RuntimeError):
                acquire(self.tmp / "lock")
        self.assertFalse(active(self.tmp / "lock"))
        path = self.tmp / "output"
        path.write_text("done")
        self.assertTrue(
            schedule(
                self.tmp, [job], "x", lambda *a: ({}, [path]), self.c["resources"], capacity=lambda n: 1
            )
        )

    def test_public_files(self):
        for name in (
            "bids/a.json",
            "qc/private.png",
            "figures/figure1.png",
            "work/a.txt",
            "logs/case.log",
            "big.nii.gz",
        ):
            self.assertEqual(
                subprocess.run(["git", "check-ignore", "-q", name], cwd=ROOT).returncode, 0
            )
            self.assertNotIn(name, PUBLIC)


class DataTests(TempTest):
    def test_public_inventory(self):
        import csv

        with (ROOT / "manifests/inventory.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(len(rows), 203)
        self.assertEqual(len({r["participant"] for r in rows}), 4)
        self.assertTrue(all(r["magnitude_echoes"] == r["phase_echoes"] == "1,2,3,4" for r in rows))
        self.assertEqual(sum(r["decision"] == "selected" for r in rows), 8)

    def test_inventory_and_exact_selection(self):
        p = {
            "subject": "103",
            "anatomical_sessions": ["01"],
            "functional": [{"session": "01", "task": "mid", "runs": [1]}],
        }
        r = self.r
        root = r.folder.parent / "anat"
        t = root / "sub-103_ses-01_T1w"
        entries = {
            k: None
            for k in (
                "dataset_description.json",
                str(t) + ".json",
                str(t) + ".nii.gz",
                "task-mid_bold.json",
                str(r.folder / (r.prefix + "_events.tsv")),
            )
        }
        for i in range(1, 5):
            for part in ("mag", "phase"):
                stem = str(r.folder / f"{r.prefix}_echo-{i}_part-{part}_bold")
                for ext in (".json", ".nii.gz"):
                    entries[stem + ext] = None
        for k in list(entries):
            if "run-1_" in k:
                entries[k.replace("run-1_", "run-10_")] = None
        grouped = ds.inventory(entries)
        subset = ds.selected_paths(entries, grouped, p, True)
        self.assertFalse(any("run-10_" in k for k in subset))
        del entries[next(k for k in subset if "_echo-4_part-phase_bold.nii" in k)]
        with self.assertRaises(ValueError):
            ds.selected_paths(entries, ds.inventory(entries), p, True)

    def test_metadata_and_conflict(self):
        md = {"EchoTime": 0.015, "Units": "arbitrary"}
        mag = ds.b0_metadata(md, self.r, "mag")
        ph = ds.b0_metadata(md, self.r, "phase")
        self.assertNotIn("B0FieldIdentifier", md)
        self.assertNotIn("B0FieldSource", ph)
        self.assertEqual(mag, ds.b0_metadata(mag, self.r, "mag"))
        with self.assertRaises(ValueError):
            ds.b0_metadata({**md, "B0FieldSource": "other"}, self.r, "mag")
        paired = {
            (i, t): {
                "EchoTime": i * 0.01,
                "Units": "arbitrary",
                "RepetitionTime": 1.5,
                "PhaseEncodingDirection": "j-",
                "TotalReadoutTime": 0.02,
            }
            for i in range(1, 5)
            for t in ("mag", "phase")
        }
        ds.validate_sidecars(self.r, paired)
        paired[2, "phase"]["EchoTime"] += 0.001
        with self.assertRaises(ValueError):
            ds.validate_sidecars(self.r, paired)

    def test_staging_independent_json_and_all_echo_labels(self):
        src = self.tmp / "source"
        dest = self.tmp / "view"
        records = {}
        save(src / "dataset_description.json", {"Name": "fixture", "BIDSVersion": "1.8.0"})
        records["dataset_description.json"] = {}
        rr = [r for r in runs(self.p) if r.number == 1 and r.task == "mid"]
        for r in rr:
            for i in range(1, 5):
                for t in ("mag", "phase"):
                    f = r.folder / f"{r.prefix}_echo-{i}_part-{t}_bold.json"
                    save(src / f, {"EchoTime": i * 0.01})
                    image = f.with_suffix(".nii.gz")
                    (src / image).write_bytes(b"image")
                    records[str(f)] = records[str(image)] = {}
        ds.stage_view(src, dest, records, self.p, rr, "02")
        for r in rr:
            scans = next((dest / r.folder.parent).glob("*_scans.tsv")).read_text().splitlines()[1:]
            self.assertEqual(len(scans), 8)
            self.assertEqual(sum(l.endswith("include") for l in scans), 4 if r.ses == "01" else 0)
            for original in (src / r.folder).glob("*.json"):
                staged = dest / original.relative_to(src)
                self.assertFalse(os.path.samefile(original, staged))
                self.assertNotIn("B0FieldIdentifier", read(original))

    def test_bad_local_payload_falls_back_to_verified_content(self):
        source = self.tmp / "local"
        source.mkdir()
        (source / "a.nii.gz").write_bytes(b"xxxx")
        data = b"good"
        f = self.tmp / "network"
        f.write_bytes(data)
        info = {"bytes": 4, "sha256": hashlib.sha256(data).hexdigest(), "url": f.as_uri()}
        events = []
        result = ds.fetch_one(self.tmp / "store", info, [source], "a.nii.gz", None, events.append)
        self.assertTrue(events[0].startswith("Copying local candidate"))
        self.assertTrue(events[1].startswith("Downloading a.nii.gz"))
        self.assertEqual(result.read_bytes(), data)
        self.assertEqual((source / "a.nii.gz").read_bytes(), b"xxxx")
        f.unlink()
        self.assertEqual(ds.fetch_one(result.parent, info, [], "a.nii.gz", None), result)

    def test_grid_and_affine_checks(self):
        p = self.p
        hdr = describe(nib.Nifti1Image(np.zeros((3, 4, 5, 35), np.int16), np.eye(4)).header)
        data = {
            f"{r.prefix}_echo-{i}_part-{part}_bold.nii.gz": copy.deepcopy(hdr)
            for r in runs(p)
            for i in range(1, 5)
            for part in ("mag", "phase")
        }
        self.assertEqual(len(check_headers(data, p)), 8)
        data[next(iter(data))]["affine"][0][3] = 3
        with self.assertRaises(ValueError):
            check_headers(data, p)

    def test_curated_reuse_matrix(self):
        r = self.r
        row = {k: k for k in ("field", "field_ref", "motion", "hmc_ref", "mask", "ref")}
        row.update(chain=["r2t", "t2a"], template=["tmpl"])
        rec = {"reference": "mean-field", "condition": "A", "level": "minimal", "runs": {r.prefix: row}}
        for target in ("D", "E", "F"):
            self.assertEqual(
                set(map(str, reusable(rec, r, False, target, "full"))),
                {"field", "field_ref", "motion", "hmc_ref"},
            )
        self.assertIn(Path("tmpl"), reusable(rec, r, False, "A", "full"))
        self.assertEqual(set(map(str, reusable(rec, r, True, "G", "minimal"))), {"motion", "hmc_ref"})
        src = self.tmp / "src"
        path = src / "sub-103/func/ref.nii.gz"
        path.parent.mkdir(parents=True)
        path.write_bytes(b"image")
        js = path.with_name("ref.json")
        save(js, {"Sources": []})
        dest = self.tmp / "cache"
        project(dest, [(src, path), (src, js)], "26.0.0rc1")
        self.assertEqual(read(dest / "sub-103/func/ref.json"), read(js))

    def test_holdout_artifact_mismatch(self):
        rr = runs(self.p)
        f = self.tmp / "sub-103/func/sub-103_space-subject_boldref.nii.gz"
        f.parent.mkdir(parents=True)
        f.write_bytes(b"ref")
        selected = [r.prefix + "_space-run_boldref.nii.gz" for r in rr if r.ses == "01"]
        meta = f.with_name(f.name[:-7] + ".json")
        save(meta, dict(TemplateData=selected, TemplateSpace=selected))
        self.assertEqual(
            verify_members(self.tmp, rr, "02", "subject"), ([f, meta], "intensity-held-out")
        )
        all_runs = [r.prefix + "_space-run_boldref.nii.gz" for r in rr]
        save(meta, dict(TemplateData=all_runs, TemplateSpace=all_runs))
        self.assertEqual(verify_members(self.tmp, rr, "02", "subject")[1], "all-runs descriptive")
        save(
            meta,
            dict(TemplateData=selected + [rr[-1].prefix + "_boldref.nii.gz"], TemplateSpace=selected),
        )
        with self.assertRaises(ValueError):
            verify_members(self.tmp, rr, "02", "subject")
