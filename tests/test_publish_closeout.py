"""Reject incomplete or private results. Publication tests use only a local bare Git remote."""

from contextlib import redirect_stdout
from io import StringIO
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from noscflow.config import save
from publication.closeout import publish as pub, reconcile as rec


def reviewed(study):
    return {k: rec.rows(rec.HERE / k) for k in rec.EXPORTS[study]}


class PublicationTests(unittest.TestCase):
    def test_current_data_and_separate_paired_estimands(self):
        # Independent identifiers printed by the Linux2 receipt checks, including audit fields.
        verified = {
            "split-reference": "split-reference-17fc177e73ff43c8",
            "retest": "retest-1b2d86fc05f1d4af",
        }
        for tool in rec.EXPORTS:
            export_id, files = pub.render(tool, reviewed(tool))
            self.assertEqual(export_id, verified[tool])
            for name, content in files.items():
                self.assertEqual(content, (rec.HERE / name).read_text())
        split = reviewed("split-reference")["split-final.tsv"]
        data = {r["comparison"]: r for r in split}
        self.assertGreater(float(data["disjoint_minus_sbref_100"]["minimum"]), 0)
        self.assertLess(float(data["rms_100_minus_1"]["maximum"]), 0)
        self.assertLess(float(data["disjoint_100_minus_1"]["minimum"]), 0)
        self.assertGreater(float(data["disjoint_100_minus_1"]["maximum"]), 0)
        self.assertEqual(data["overlap_minus_disjoint_100"]["median"], "+0.00495")
        doc = (rec.HERE / "README.md").read_text()
        for i, n in enumerate(rec.SIZES):
            (line,) = [s for s in doc.splitlines() if s.startswith(f"| {n} |")]
            for j, (cell, r) in enumerate(zip(line.strip("|").split("|")[1:], split[i * 4 : i * 4 + 4])):
                median = r["median"] if j != 3 else r["median"].lstrip("+")
                self.assertEqual(
                    cell.replace("**", "").strip(),
                    f'{median} [{r["minimum"].lstrip("+")}, {r["maximum"].lstrip("+")}]',
                )

    def test_no_free_text_and_no_partial_coverage(self):
        def reject(tool, filename, field, value):
            tables = reviewed(tool)
            tables[filename][0][field] = value
            with patch.object(pub, "git") as git, self.assertRaises(ValueError):
                pub.push(tool, tables)
            git.assert_not_called()

        reject("split-reference", "split-final.tsv", "participant", "private")
        reject("split-reference", "split-final.tsv", "minimum", "nan")
        reject("split-reference", "split-audit.tsv", "runs", "54")
        reject("split-reference", "split-audit.tsv", "minimum_gap", "19")
        reject("retest", "retest-audit.tsv", "revision", "private/path")
        reject("retest", "retest-deltas.tsv", "paired_lower", "4")
        reject("retest", "retest-deltas.tsv", "visit_icc_change", "-0.010504")
        reject("retest", "reported-af.tsv", "visit_var", "=unsafe")
        for tool, paths in rec.EXPORTS.items():
            ts = reviewed(tool)
            ts[paths[0]].pop()
            with self.assertRaises(ValueError):
                pub.render(tool, ts)

    def test_missing_final_receipts_do_not_fall_back(self):
        with TemporaryDirectory() as t, redirect_stdout(StringIO()):
            root = Path(t).resolve()
            for tool in rec.EXPORTS:
                home = root / ("nosc-" + tool) / ".nosc" / tool
                stamp = "20261215T000000.000000Z"
                status = home / "logs" / (stamp + ".json")
                q = home / stamp if tool == "retest" else home / ("a" * 16) / "reports" / stamp
                q.mkdir(parents=True)
                save(home / "launch.json", dict(results=str(q), log="selected", status=str(status)))
                (home / "runner.lock").touch()
                save(status, dict(stage="Verified"))
                if tool == "retest":
                    save(q / "ABCDEF" / "receipt.json", {})
                with self.assertRaises(ValueError):
                    pub.collect(root, tool)

    def test_real_git_publication_is_scoped_and_idempotent(self):
        with TemporaryDirectory() as t, redirect_stdout(StringIO()):
            root = Path(t).resolve()
            remote = root / "remote.git"
            git = pub.git
            with patch.object(pub, "ORIGIN", remote.as_uri()), patch.dict(
                os.environ,
                {
                    "GIT_CONFIG_GLOBAL": os.devnull,
                    "GIT_AUTHOR_NAME": "Test",
                    "GIT_COMMITTER_NAME": "Test",
                    "GIT_AUTHOR_EMAIL": "test@example.invalid",
                    "GIT_COMMITTER_EMAIL": "test@example.invalid",
                },
            ):
                git(root, "init", "--quiet", "--bare", "-b", "main", str(remote))
                git(root, "init", "--quiet", "-b", "main")
                base = root / pub.PUBLIC
                base.mkdir(parents=True)
                for name in rec.EXPORTS["retest"]:
                    (base / name).write_bytes((rec.HERE / name).read_bytes())
                git(root, "add", "--", str(pub.PUBLIC))
                git(root, "commit", "-qm", "Initial")
                git(root, "push", str(remote), "HEAD:main")
                first = git(root, "rev-parse", "HEAD").strip()
                self.assertEqual(pub.push("retest", reviewed("retest")), first)
                (root / "private.txt").write_text("never share")
                git(root, "add", "private.txt")
                tables = reviewed("split-reference")
                raced = []

                def moving_head(repo, *args):
                    if args[0] == "push" and not raced:
                        other = git(
                            remote, "commit-tree", "main^{tree}", "-p", "main", "-m", "Concurrent work"
                        ).strip()
                        git(remote, "update-ref", "refs/heads/main", other, first)
                        raced.append(other)
                    return git(repo, *args)

                with patch.object(pub, "git", side_effect=moving_head):
                    second = pub.push("split-reference", tables)
                self.assertEqual(git(remote, "rev-parse", "main^").strip(), raced[0])
                self.assertNotEqual(first, second)
                self.assertEqual(pub.push("split-reference", tables), second)
                self.assertEqual(git(remote, "rev-list", "--count", "main").strip(), "3")
                paths = git(remote, "diff", "--name-only", first, second).splitlines()
                self.assertEqual({Path(k).name for k in paths}, set(rec.EXPORTS["split-reference"]))
                self.assertEqual(git(root, "diff", "--cached", "--name-only").strip(), "private.txt")
