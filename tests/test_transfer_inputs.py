"""A synthetic pair of original and corrected receipts, without a live checkout."""

import json
import shutil
from pathlib import Path
import tempfile
import unittest

from analysis.sbref import runner as sr
from analysis.transfer import inputs
from noscflow.config import Run, checksum, execution_token, read, save
from noscflow.derivatives import sidecar
from noscflow.engine import graph, stamps, statefile


class SourceTests(unittest.TestCase):
    def setUp(self):
        self.fixture("sharedreward")

    def fixture(self, task):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.old = self.root / "old"
        self.new = self.root / "sbref"
        self.a = self.old / ".nosc" / inputs.ORIGINAL
        self.b = self.new / ".nosc" / inputs.SBREF
        self.r = Run("103", "01", task, 1)
        self.prefix = self.r.prefix
        self.view = self.old / "view"
        self.event = self.view / self.r.folder / (self.prefix + "_events.tsv")
        self.event.parent.mkdir(parents=True)
        self.event.write_text("events")
        records = {self.event.relative_to(self.view).as_posix(): {"sha256": checksum(self.event)}}
        for root, base, cfg in [
            (self.old, self.a, sr.config()),
            (self.new, self.b, sr.spatial_config()),
        ]:
            (root / "manifests").mkdir(parents=True)
            shutil.copy(inputs.MANIFEST, root / "manifests")
            save(base / "config.json", cfg)
            save(base / "files.json", records)
            save(
                base / "software.json",
                dict(
                    workflow_commit=(
                        sorted(sr.LEGACY_REVISIONS)[0] if base == self.a else "corrected"
                    ),
                    analysis_signature=base.name,
                    registration="fsl-bbr",
                    fmriprep="26.0.0rc1",
                    image_sha256="frozen",
                ),
            )
            token = execution_token(base.name, read(base / "software.json"))
            for j in graph(cfg):
                if j.sub != self.r.sub or j.kind in {"spatial", "temporal", "static"}:
                    continue
                if base == self.b and sr.imported(j):
                    original = statefile(self.a, j.name)
                    row = read(original)
                    origin = dict(
                        signature=self.a.name, token=row["token"], receipt_sha256=checksum(original)
                    )
                    row.update(token=token, source_receipt=origin)
                    if j.kind == "minimal":
                        row["product"]["sbref_audit"] = self.audit(
                            row["product"]["runs"][self.prefix], True
                        )
                    save(statefile(base, j.name), row)
                    continue
                if j.condition and not (
                    (
                        base == self.a
                        and j.condition in "ADF"
                        and (j.kind == "minimal" or j.condition == "A")
                    )
                    or (base == self.b and j.condition in "AE")
                ):
                    continue
                directory = root / j.name
                directory.mkdir()
                data = {}
                files = [directory / "stamp"]
                files[0].touch()
                if j.kind == "anatomy":
                    data = dict(
                        anatomy={key: str(directory / key) for key in ("t1", "mask", "dseg")}
                    )
                    for path in data["anatomy"].values():
                        Path(path).touch()
                        files.append(path)
                if j.kind == "data":
                    data = dict(view=str(self.view), runs=[self.prefix])
                    files.append(self.event)
                if j.kind in ("minimal", "full"):
                    data = self.functional(directory, j, cfg)
                    files.extend(f for f in directory.rglob("*") if f.is_file())
                save(
                    statefile(base, j.name),
                    dict(
                        status="completed",
                        generation=j.name,
                        token=token,
                        files=stamps(files),
                        deps={d: d for d in j.deps},
                        product=data,
                    ),
                )

    def audit(self, row, control):
        src = (
            f"bids:prior:{self.r.folder}/" + Path(row["hmc_ref"]).name
            if control
            else f"bids:raw:{self.r.folder}/{self.prefix}_echo-1_sbref.nii.gz"
        )
        return {
            self.prefix: dict(
                used=not control,
                source=src,
                sidecar=str(sidecar(Path(row["ref"]))),
                motion_source=f"bids:raw:{self.r.folder}/{self.prefix}_echo-1_part-mag_bold.nii.gz",
            )
        }

    def functional(self, directory, j, cfg):
        c = next(c for c in cfg["conditions"] if c["id"] == j.condition)
        shared = c["coreg"] == "subject"
        root = directory / self.r.folder
        root.mkdir(parents=True)

        def f(name):
            path = root / name
            path.write_text(name)
            return str(path)

        target = "subject" if shared else "T1w"
        row = dict(
            n_frames={"mid": 283, "sharedreward": 265, "rest": 372}[self.r.task],
            ref=f(self.prefix + "_space-run_boldref.nii.gz"),
            hmc_ref=f(self.prefix + "_space-orig_desc-hmc_boldref.nii.gz"),
            motion=f(self.prefix + "_motion.txt"),
            field=f("sub-103_ses-01_fmapid-" + self.r.field_id() + "_desc-preproc_fieldmap.nii.gz"),
            chain=[f(self.prefix + "_from-run_to-" + target + "_desc-coreg_xfm.txt")],
            template=[],
        )
        if shared:
            row["chain"].append(f("sub-103_from-subject_to-T1w_desc-coreg_xfm.txt"))
            row["template"] = [f("sub-103_space-subject_boldref.nii.gz")]
        info = dict(
            level=j.kind,
            condition=j.condition,
            reference=c["reference"],
            coreg=c["coreg"],
            registration="fsl-bbr",
            template_membership="intensity-held-out" if shared else "run-level",
            runs={self.prefix: row},
            out=str(directory),
        )
        audit = self.audit(row, j.condition in "DF")
        save(sidecar(Path(row["ref"])), {"Sources": [audit[self.prefix]["source"]]})
        if directory.parent == self.new:
            info["sbref_audit"] = audit
        if j.kind == "full":
            row.update(confounds=f("confounds.tsv"), mask=f("mask.nii.gz"))
            for i in range(1, 5):
                path = Path(f(f"{self.prefix}_echo-{i}_part-mag_desc-preproc_bold.nii.gz"))
                save(sidecar(path), dict(EchoTime=i / 100))
                if i == 2:
                    observed = directory / "observed"
                    observed.mkdir()
                    for src in (path, sidecar(path)):
                        shutil.copy2(src, observed / src.name)
                    row["echo2"] = str(observed / path.name)
        return info

    def snapshot(self):
        return inputs.snapshot(self.old, self.new)

    def test_bound_origins_incremental_and_ignores_recovery(self):
        save(self.old / ".nosc" / sr.RECOVERY / "reuse.json", {"unrelated": True})
        ctx = self.snapshot()
        data = inputs.resolve(ctx, self.prefix)
        self.assertEqual(data["events_sha256"], checksum(self.event))
        self.assertEqual(data["echo_time_s"], 0.03154)
        self.assertIn(data["echo2_json"], data["stamps"])
        echo = inputs.echoes(ctx, self.prefix)
        self.assertEqual(len(echo["stamps"]), 8)
        self.assertEqual(echo["echo_times_s"][1], data["echo_time_s"])
        self.assertEqual(stamps(echo["stamps"]), echo["stamps"])
        self.assertNotEqual(data["echo2"], echo["paths"][1])
        for c in "ADEF":
            reg = inputs.registration(ctx, self.prefix, c)
            self.assertEqual(reg["audit"]["used"], c in "AE")
            self.assertEqual(len(reg["chain"]), 2 if c in "EF" else 1)
            self.assertEqual(reg, json.loads(json.dumps(reg)))
        with self.assertRaisesRegex(ValueError, "pending"):
            inputs.registration(ctx, self.prefix, "B")
        with self.assertRaisesRegex(ValueError, "Unknown"):
            inputs.registration(ctx, self.prefix, "G")
        with self.assertRaisesRegex(ValueError, "outside"):
            inputs.resolve(ctx, "sub-101_ses-09_task-rest_run-1")

    def test_rest_timing_and_mid_events(self):
        self.fixture("rest")
        rest = inputs.resolve(self.snapshot(), self.prefix)
        self.assertIsNone(rest["events"])
        self.assertIsNone(rest["events_sha256"])
        self.assertEqual((rest["tr_s"], rest["echo_time_s"]), (1.725, 0.03504))
        self.fixture("mid")
        mid = inputs.resolve(self.snapshot(), self.prefix)
        self.assertEqual(mid["events"], str(self.event))
        self.assertEqual(mid["events_sha256"], checksum(self.event))
        self.assertEqual((mid["tr_s"], mid["n_frames"]), (1.615, 283))

    def test_no_unstamped_native_echo_fallback(self):
        ctx = self.snapshot()
        echo = inputs.echoes(ctx, self.prefix)
        del ctx.cohort["103.full-A"]["files"][echo["paths"][3]]
        with self.assertRaisesRegex(ValueError, "verified source"):
            inputs.echoes(ctx, self.prefix)
        self.assertEqual(inputs.resolve(ctx, self.prefix)["n_frames"], 265)
        del ctx.cohort["103.full-A"]["product"]["runs"][self.prefix]["echo2"]
        with self.assertRaisesRegex(ValueError, "unavailable"):
            inputs.resolve(ctx, self.prefix)

    def test_refuse_stale_source_or_changed_control(self):
        self.event.write_text("changed after import")
        ctx = self.snapshot()
        with self.assertRaisesRegex(ValueError, "stale"):
            inputs.resolve(ctx, self.prefix)
        with self.assertRaisesRegex(ValueError, "stale"):
            inputs.registration(ctx, self.prefix, "A")

    def test_refuse_another_software_image(self):
        p = self.b / "software.json"
        save(p, dict(read(p), image_sha256="different"))
        with self.assertRaisesRegex(ValueError, "software"):
            self.snapshot()

    def test_refuse_invalid_held_out_audit_and_chain(self):
        ctx = self.snapshot()
        product = ctx.spatial["103.minimal-E"]["product"]
        product["template_membership"] = "all-runs descriptive"
        with self.assertRaisesRegex(ValueError, "membership"):
            inputs.registration(ctx, self.prefix, "E")
        product["template_membership"] = "intensity-held-out"
        product["sbref_audit"][self.prefix]["used"] = False
        with self.assertRaisesRegex(ValueError, "audit"):
            inputs.registration(ctx, self.prefix, "E")
        product["sbref_audit"][self.prefix]["used"] = True
        product["runs"][self.prefix]["chain"].reverse()
        with self.assertRaisesRegex(ValueError, "transform"):
            inputs.registration(ctx, self.prefix, "E")

    def test_refuse_wrong_control_generation(self):
        p = statefile(self.b, "103.minimal-D")
        save(p, dict(read(p), generation="other"))
        with self.assertRaisesRegex(ValueError, "import differs"):
            self.snapshot()
