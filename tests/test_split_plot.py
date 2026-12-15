"""Read and plot saved displacement summaries without rerunning registrations."""

import contextlib
import csv
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest

from noscflow.config import ROOT

spec = importlib.util.spec_from_file_location("plot", ROOT / "code/plot_split_disagreement.py")
plot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plot)


class PlotTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.rows = []
        for key in (*plot.KEYS, plot.CHANGE):
            for i, name in enumerate(("a", "b", "c", "d", "pooled")):
                runs, visits = (56, 12) if name == "pooled" else (14, 3)
                value = (1.5 if name == "pooled" else i) * 0.01
                value += -0.02 if key == plot.CHANGE else 0.14
                self.rows.append([key, name, visits, runs, runs, value])

    def test_complete_summary_and_receipt(self):
        summary = self.root / "summary.tsv"
        with summary.open("w") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(
                "analysis region metric comparison participant visits observations expected median".split()
            )
            for row in self.rows:
                w.writerow(["split", "brain", "mm", *row])
            w.writerow(["split", "other", "points", "other_measure", "pooled", 12, 56, 56, 10])
        self.assertFalse(plot.load_summary(self.root)[-1])
        data = {
            "runs": 56,
            "outputs": {"summary.tsv": hashlib.sha256(summary.read_bytes()).hexdigest()},
        }
        (self.root / "verified.json").write_text(json.dumps(data))
        estimates = plot.load_summary(self.root)
        self.assertTrue(estimates[-1])
        with contextlib.redirect_stdout(io.StringIO()):
            fig = plot.render(estimates, self.root / "out")
        self.assertEqual(len(fig.axes), 1)
        self.assertEqual(len(fig.axes[0].lines), 5)
        self.assertEqual(list(fig.axes[0].lines[-1].get_xdata()), list(plot.SIZES))
        self.assertAlmostEqual(fig.axes[0].lines[-1].get_ydata()[0], 0.155)
        self.assertEqual(len(list((self.root / "out").iterdir())), 4)
        summary.write_text(summary.read_text() + "\n")
        with self.assertRaisesRegex(ValueError, "verification"):
            plot.load_summary(self.root)

    def test_partial_export(self):
        export = self.root / "export.txt"
        for row in self.rows:
            if row[1] in ("a", "pooled"):
                row[3] -= 1
        body = "\n".join(" ".join(map(str, r)) for r in self.rows)
        export.write_text("Interim\n" + body)
        people, values, counts, final = plot.load_summary(export)
        self.assertEqual(counts["pooled"], (12, 55, 56))
        self.assertAlmostEqual(values["pooled"][plot.CHANGE], -0.005)
        self.assertFalse(final)
        export.write_text("Verified\n" + body)
        with self.assertRaisesRegex(ValueError, "partial"):
            plot.load_summary(export)
        export.write_text("Interim\n" + body + "\n" + body.splitlines()[0])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            plot.load_summary(export)
