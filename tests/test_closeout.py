"""Closeout arithmetic and read-only checks. All run-level fixtures are synthetic."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import tempfile
import unittest

from noscflow.config import checksum, save
from noscflow.dataset import tsv
from noscflow.engine import stamps
from publication.closeout import check_linux2 as audit, reconcile as rec


class CloseoutTests(unittest.TestCase):
    def test_evidence(self):
        with redirect_stdout(StringIO()):
            rec.review()
        table = rec.rows(rec.HERE / "reported-af.tsv")
        changes = rec.changes(table)
        self.assertEqual(changes, rec.rows(rec.HERE / "paired-changes.tsv"))
        self.assertEqual(changes[2]["session_means"], "+0.024851")
        self.assertEqual(changes[2]["sd_change_percent"], "-0.086")
        self.assertEqual(changes[5]["session_means"], "-0.013616")
        self.assertEqual(changes[5]["sd_change_percent"], "-2.286")
        other = rec.index(rec.rows(rec.HERE / "reported-dg.tsv"), "DG")
        self.assertEqual(other["14", "NAcc", "G"]["both_runs"], "NA")
        self.assertEqual(other["14", "NAcc", "G"]["session_means"], "0")
        with self.assertRaises(ValueError):
            rec.changes(table[:-1])
        table[0]["runs"] = "88"
        with self.assertRaises(ValueError):
            rec.changes(table)

    def test_retest_matching(self):
        data = [
            dict(
                model="test",
                participant=str(p),
                session=str(s),
                run=str(r),
                signal="same",
                fd="0.1",
                value="3",
                contrast="11",
                measure="BRS",
                strategy=k,
            )
            for k in "ABCDEF"
            for p in range(4)
            for s in range(11)
            for r in (1, 2)
        ]
        audit.matched(data, "ABCDEF")
        data[-1]["signal"] = "other"
        with self.assertRaisesRegex(ValueError, "Different observations"):
            audit.matched(data, "ABCDEF")
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            table = base / "observations.tsv"
            rec.save(table, data)
            receipt = {"observations.tsv": checksum(table)}
            audit.hashes(base, receipt, {"observations.tsv"})
            table.write_text("")
            with self.assertRaisesRegex(ValueError, "hash differs"):
                audit.hashes(base, receipt, {"observations.tsv"})

    def test_split_receipts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            runs = audit.runner.plan()
            image = dict(image_sha256="fake", fmriprep="26.0.0rc1", registration="fsl-bbr")
            save(
                root / "nosc-fmriprep-precision-cohort" / ".nosc" / audit.inputs.ORIGINAL / "software.json",
                image,
            )
            code = {
                p.relative_to(rec.HERE.parents[1]).as_posix(): checksum(p)
                for p in (rec.HERE.parents[1] / "analysis/split").glob("*.py")
            }
            code["manifests/cohort-runs.tsv"] = checksum(audit.inputs.MANIFEST)
            sources = {}
            done = {}
            for prefix in runs:
                src = {"stamps": stamps([audit.inputs.MANIFEST])}
                sources[prefix] = dict(
                    data=dict(src, prefix=prefix, n_frames=250), echoes=src, controls={"A": src, "D": src}
                )
                done[prefix] = dict(
                    rows=[
                        dict(
                            run=prefix,
                            test=side,
                            train=train,
                            frames=n,
                            sbref=50.0,
                            full_D=51.0,
                            disjoint=51.0,
                            overlap=52.0,
                            disjoint_minus_sbref=1.0,
                            overlap_minus_disjoint=1.0,
                            full_D_minus_sbref=1.0,
                            split_rms_mm=0.2,
                            boundary_voxels=10,
                            boundary_fraction=0.75,
                        )
                        for side, train in (("early", "late"), ("late", "early"))
                        for n in rec.SIZES
                    ]
                )
            ident = dict(
                code=code,
                runs={k: audit.digest(v) for k, v in sources.items()},
                image="fake",
                cohort=audit.inputs.ORIGINAL,
                spatial=audit.inputs.SBREF,
                templates={},
            )
            base = root / audit.digest(ident)[:16]
            save(base / "inputs.json", ident)
            for prefix in runs:
                folder = base / "work" / prefix / "attempt"
                save(folder / "inputs.json", sources[prefix])
                save(folder / "scores.json", done[prefix])
                save(folder / "frames.json", audit.experiment.frame_plan(prefix, 250, 1))
                for key in audit.experiment.KEYS:
                    (folder / (key + ".txt")).write_text("synthetic")
                save(
                    base / "jobs" / (prefix + ".json"),
                    dict(
                        path=str(folder),
                        products=stamps(folder.iterdir()),
                        source=ident["runs"][prefix],
                        scores=checksum(folder / "scores.json"),
                    ),
                )
            q = base / "reports" / "example"
            q.mkdir(parents=True)
            for k, rows in audit.report.summarize(runs, done).items():
                (q / (k + ".tsv")).write_text(tsv(rows, list(rows[0])))
            for k in ("report.md", "split.png"):
                (q / k).write_text("fixture")
            save(
                q / "verified.json",
                dict(
                    inputs=audit.digest(ident),
                    runs=56,
                    revision="a" * 40,
                    outputs={p.name: checksum(p) for p in q.iterdir()},
                ),
            )
            log = StringIO()
            with redirect_stdout(log):
                tables = audit.split(q, root)
            rec.verify_export("split-reference", tables)
            self.assertEqual(len(tables["split-final.tsv"]), 27)
            self.assertIn("transforms 672", log.getvalue())
            self.assertIn("100 | +1.00000 [+1.00000,+1.00000] | +2.00000", log.getvalue())
            (folder / "early_100.txt").unlink()
            with self.assertRaises(OSError):
                audit.split(q, root)
