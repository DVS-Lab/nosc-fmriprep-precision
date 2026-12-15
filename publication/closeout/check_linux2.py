"""Read existing attempts, including older launches, without scheduling, refitting or writing."""

from collections import Counter, defaultdict
import csv
import io
import math
import os
from pathlib import Path
import re
from statistics import mean
import subprocess
import sys
from zipfile import ZipFile

from analysis.retest import assets
from analysis.sharedreward.inputs import digest
from analysis.sharedreward.runner import locked
from analysis.split import experiment, report, runner
from analysis.transfer import inputs
from analysis.validation.tables import aggregate, observe
from noscflow.config import checksum, read
from .reconcile import HERE, METRICS, OUTCOMES, SIZES, check, index, report_table, rows

CHECKOUT = re.compile(r"nosc-(?:split-reference|retest)(?:[-_.].+)?$")
STAMP = re.compile(r"\d{8}T\d{6}\.\d{6}Z$")
SPLIT_FILES = {"summary.tsv", "visits.tsv", "runs.tsv", "directions.tsv", "report.md", "split.png"}
RETEST_FILES = {
    x + ".tsv"
    for x in (
        "summary",
        "visits",
        "agreement",
        "models",
        "observations",
        "differences",
        "auxiliary-z",
        "coverage",
        "omissions",
    )
}


def hashes(folder, actual, expected):
    check(actual.keys() == expected, "Receipt file list differs")
    for name, sha in actual.items():
        check(checksum(folder / name) == sha, "Receipt hash differs for " + name)


def split_values(planned, done):
    """Add the same-block minus A contrast before averaging directions or taking medians."""
    tables = report.summarize(planned, done)
    extra = []
    for prefix in planned:
        values = done[prefix]["rows"]
        check(
            len({r["boundary_voxels"] for r in values}) == 1
            and len({r["boundary_fraction"] for r in values}) == 1
            and values[0]["boundary_voxels"] > 0
            and 0 < values[0]["boundary_fraction"] <= 1,
            "Inconsistent shared support",
        )
        for side in experiment.BLOCKS:
            check(
                len({(r["sbref"], r["full_D"]) for r in values if r["test"] == side}) == 1,
                "Control target changed",
            )
        for n in SIZES:
            pair = [r for r in values if r["frames"] == n]
            check(
                all(
                    math.isclose(r["disjoint"] - r["sbref"], r["disjoint_minus_sbref"])
                    and math.isclose(r["overlap"] - r["disjoint"], r["overlap_minus_disjoint"])
                    and math.isclose(r["full_D"] - r["sbref"], r["full_D_minus_sbref"])
                    and r["split_rms_mm"] >= 0
                    for r in pair
                ),
                "Direction score mismatch",
            )
            observe(
                extra,
                prefix,
                "split",
                "echo2",
                "mean",
                "boundary",
                "points",
                f"same_minus_A_{n}",
                mean(r["overlap"] - r["sbref"] for r in pair),
            )
    return tables, aggregate(extra)[1]


def split(q, projects):
    final = read(q / "verified.json")
    hashes(q, final["outputs"], SPLIT_FILES)
    base = q.parent.parent
    ident = read(base / "inputs.json")
    planned = runner.plan()
    check(
        final["runs"] == len(planned) == 56
        and set(ident["runs"]) == set(planned)
        and final["inputs"] == digest(ident)
        and base.name == digest(ident)[:16]
        and ident["cohort"] == inputs.ORIGINAL
        and ident["spatial"] == inputs.SBREF,
        "Wrong split population or input digest",
    )
    check(
        checksum(inputs.MANIFEST) == ident["code"]["manifests/cohort-runs.tsv"], "Different cohort manifest"
    )
    software = read(
        projects / "nosc-fmriprep-precision-cohort" / ".nosc" / inputs.ORIGINAL / "software.json"
    )
    check(
        ident["image"] == software["image_sha256"]
        and software["fmriprep"] == "26.0.0rc1"
        and software["registration"] == "fsl-bbr",
        "Cohort software differs",
    )
    check(all(checksum(p) == sha for p, sha in ident["templates"].items()), "Templates differ")
    check(
        all(
            checksum(HERE.parents[1] / "analysis/split" / f) == ident["code"]["analysis/split/" + f]
            for f in ("experiment.py", "register.py", "report.py", "runner.py")
        ),
        "Split code differs",
    )
    sources, gaps = {}, []
    for prefix in planned:
        receipt = read(base / "jobs" / (prefix + ".json"))
        folder = Path(receipt["path"])
        check(folder.resolve().parent == (base / "work" / prefix).resolve(), "Unexpected attempt")
        source = read(folder / "inputs.json")
        check(
            digest(source) == ident["runs"][prefix] and source["data"]["prefix"] == prefix,
            "Different run source",
        )
        frames = read(folder / "frames.json")
        check(
            frames == experiment.frame_plan(prefix, source["data"]["n_frames"], frames["skip"]),
            "Frame plan mismatch",
        )
        gaps.append(frames["gap"])
        for key in experiment.KEYS:
            p = folder / (key + ".txt")
            check(str(p) in receipt["products"] and p.stat().st_size > 0, "Transform missing")
        sources[prefix] = source
    done = runner.completed(base, sources)
    check(set(done) == set(planned), "Split input stamps, output stamps or score hashes changed")
    tables, same = split_values(planned, done)
    for name, rebuilt in tables.items():
        saved = rows(q / (name + ".tsv"))
        check(
            saved == [{k: str(v) if v is not None else "" for k, v in r.items()} for r in rebuilt],
            "Score reconstruction differs for " + name,
        )
    values = {r["comparison"]: r for r in tables["summary"] + same if r["participant"] == "pooled"}

    estimates = []

    def cell(key):
        row = values[key]
        check(
            row["observations"] == 56 and row["visits"] == 12 and row["people"] == 4,
            "Incomplete split coverage",
        )
        estimates.append(
            dict(
                comparison=key,
                unit=row["metric"],
                **{field: f"{row[field]:+.5f}" for field in ("median", "minimum", "maximum")},
            )
        )
        return "{median:+.5f} [{minimum:+.5f},{maximum:+.5f}]".format(**row)

    coverage = min(r["boundary_fraction"] for r in tables["directions"])
    print(
        "Split receipt and scores checked",
        final["revision"][:12],
        "runs",
        len(done),
        "transforms",
        len(done) * len(experiment.KEYS),
        "directions × sizes",
        len(tables["directions"]),
        "min gap",
        min(gaps),
        "min coverage",
        coverage,
    )
    print("Volumes | opposite-A | same-A | same-opposite (points) | RMS (mm), participant ranges")
    for n in SIZES:
        print(
            n,
            *(
                cell(k + str(n))
                for k in ("disjoint_minus_sbref_", "same_minus_A_", "overlap_minus_disjoint_", "split_rms_")
            ),
            sep=" | ",
        )
    for k in ("disjoint_100_minus_1", "rms_100_minus_1", "full_D_minus_sbref"):
        print(k, cell(k))
    audit = dict(
        revision=final["revision"][:12],
        runs=len(done),
        visits=12,
        people=4,
        transforms=len(done) * len(experiment.KEYS),
        direction_rows=len(tables["directions"]),
        minimum_gap=min(gaps),
        minimum_boundary_fraction=coverage,
    )
    return {"split-final.tsv": estimates, "split-audit.tsv": [audit]}


def matched(table, group):
    """Compare exact observation sets, including the native fit token or legacy frame key."""
    groups = defaultdict(lambda: defaultdict(set))
    for r in table:
        keys = tuple(r[k] for k in ("participant", "session", "run", "fd", "signal"))
        sample = groups[r["model"], r["contrast"], r["measure"]][r["strategy"]]
        check(
            keys not in sample and r["signal"] and math.isfinite(float(r["value"])), "Invalid observation"
        )
        sample.add(keys)
    check(groups, "Empty observations")
    for (_, c, _), by_strategy in groups.items():
        baseline = by_strategy[group[0]]
        check(
            set(by_strategy) == set(group) and all(x == baseline for x in by_strategy.values()),
            "Different observations, motion values or source tokens",
        )
        check(len({x[:3] for x in baseline}) == len(baseline), "Repeated participant-visit-run")
        pairs = Counter(x[:2] for x in baseline)
        check(
            {x[2] for x in baseline} == {"1", "2"}
            and len({x[0] for x in baseline}) == 4
            and (len(baseline), list(pairs.values()).count(2)) == ((87, 43) if c == "7" else (88, 44)),
            "Unexpected retest sample",
        )


def directions(agreement, model, c, m, contrast, field):
    people = defaultdict(dict)
    for r in agreement:
        if (r["model"], r["contrast"], r["measure"]) == (model, c, m) and r["participant"] != "pooled":
            value = float(r[field])
            check(
                math.isfinite(value) and value >= 0 and r["strategy"] not in people[r["participant"]],
                "Invalid individual SD",
            )
            people[r["participant"]][r["strategy"]] = value
    check(len(people) == 4, "Incomplete agreement")
    changes = [x[contrast[0]] - x[contrast[2]] for x in people.values()]
    return f"{sum(x < 0 for x in changes)}/{sum(x == 0 for x in changes)}/{sum(x > 0 for x in changes)}"


def retest(q, group, *, publish=False):
    rec = read(q / "receipt.json")
    hashes(q, rec["tables"], RETEST_FILES)
    info = read(q.parent / "sources.json")
    check(
        info["cohort"] == inputs.ORIGINAL
        and info["sbref"] == inputs.SBREF
        and info["assets"] == assets.HASHES
        and Path(info["l1"]).name == "3b880b418c4d3750",
        "Different retest sources",
    )
    places = info["atlas"]
    check(
        len(places) == 4
        and all(
            read(q.parent / sub / "placement.json") == item and item["dice"] >= 0.8
            for sub, item in places.items()
        ),
        "Check anatomical placement",
    )
    missing = rows(q / "omissions.tsv")
    print(
        group,
        "eligible/included",
        rec["eligible"],
        rec["paired"],
        "omitted",
        len(missing),
        "MRIQC only",
        rec["complete_on_mriqc"],
        "code",
        info["code"][:12],
    )
    check(
        rec["complete_on_mriqc"]
        and rec["omissions"] == missing
        and (rec["eligible"], rec["paired"]) == ((179, 175) if group == "ABCDEF" else (90, 88))
        and len(missing) == rec["eligible"] - rec["paired"]
        and all(r["reason"] == "Absent from archived MRIQC" for r in missing),
        "Check omissions",
    )
    obs = rows(q / "observations.tsv")
    matched(obs, group)
    motion = q.parent.parent / "assets" / assets.MOTION
    if motion.is_file():
        check(checksum(motion) == assets.HASHES[assets.MOTION], "Changed MRIQC archive")
        with ZipFile(motion) as z:
            src = io.StringIO(z.read("mriqc/mriqc_metrics.csv").decode())
        fd = {r["image"]: float(r["mean_fd"]) for r in csv.DictReader(src) if r["echo"] == "avg"}
        eligible = {
            r["run"]
            for r in rows(inputs.MANIFEST)
            if r["role"] != "excluded"
            and ("_task-sharedreward_" in r["run"] or (group == "ABCDEF" and "_task-mid_" in r["run"]))
        }
        check(eligible - set(fd) == {r["run"] for r in missing}, "Different MRIQC omissions")
        observed = set()
        for r in obs:
            key = f"sub-{r['participant']}_ses-{int(r['session']):02}_task-{r['task']}_run-{r['run']}"
            check(fd.get(key) == float(r["fd"]), "MRIQC mean FD mismatch")
            observed.add(key)
        check(observed == eligible.intersection(fd), "Unmatched task membership")
        print("MRIQC motion values and exact exclusions checked")
    else:
        check(not publish, "Cannot publish without independent MRIQC check")
        print("MRIQC source archive unavailable for independent FD check")
    coverage = rows(q / "coverage.tsv")
    check(len(coverage) == (263 if group == "ABCDEF" else 176), "Check coverage rows")
    auxiliary = rows(q / "auxiliary-z.tsv")
    check(
        len(auxiliary) == 2 * len(coverage)
        and all(checksum(row["path"]) == row["sha256"] for row in auxiliary),
        "Z image hashes differ",
    )
    published = rows(HERE / ("reported-af.tsv" if group == "ABCDEF" else "reported-dg.tsv"))
    snapshot = report_table((q / "report.md").read_text(), group)
    summary = rows(q / "summary.tsv")
    model = "motion_cosine_native_fit" if group == "ABCDEF" else "workflow_comparison_native_fit"
    current = index(snapshot, group)
    for key, row in current.items():
        (fit,) = [
            r
            for r in summary
            if (r["contrast"], r["measure"], r["strategy"]) == key and r["model"] == model
        ]
        check((fit["runs"], fit["visits"]) == (row["runs"], row["visits"]), "Report denominators differ")
        for field in METRICS:
            number = format(float(fit[field]), ".5g") if fit[field] else "NA"
            check(row[field] == number, "Printed estimate differs from hashed summary")
    print(
        "Table and Z hashes checked",
        len(auxiliary),
        "reported numbers match",
        current == index(published, group),
        "normalization",
        dict(Counter(x["method"] for x in places.values())),
        "min Dice",
        round(min(v["dice"] for v in places.values()), 3),
        "min NAcc coverage",
        round(min(float(x["NAcc_fraction"]) for x in coverage), 3),
    )
    flags = Counter(
        (x["level"], k)
        for x in rows(q / "models.tsv")
        if x["measure"] in ("BRS", "NAcc")
        for k in ("person_boundary", "visit_boundary")
        if x[k] == "True"
    )
    print("Zero-boundary flags across all models", dict(flags))
    agreement = rows(q / "agreement.tsv")
    diff = {
        (r["contrast"], r["measure"], r["comparison"], r["model"]): r for r in rows(q / "differences.tsv")
    }
    models = [model, model.replace("native_fit", "post_z_5mm")]
    if group == "ABCDEF":
        models += [k.replace("motion_cosine", "plus_acompcor") for k in models]
    print(
        "Change in visit ICC / paired SD for",
        *models,
        "then people lower/tied/higher for paired SD and visit SD (primary)",
    )
    deltas = []
    fits = {(r["contrast"], r["measure"], r["strategy"], r["model"]): r for r in summary}
    for comparison in ("D-A", "F-E") if group == "ABCDEF" else ("G-D",):
        for c, m in OUTCOMES:
            if c == "7" and group == "DG":
                continue
            counts = [
                directions(agreement, model, c, m, comparison, k)
                for k in ("adjusted_within_session_sd", "adjusted_session_mean_sd")
            ]
            cells = []
            for name in models:
                item = diff[c, m, comparison, name]
                keys = ("session_means", "adjusted_within_session_sd")
                if publish:
                    left, right = (fits[c, m, k, name] for k in comparison[::2])
                    for k in keys:
                        check(
                            math.isclose(float(item[k]), float(left[k]) - float(right[k]), abs_tol=1e-12),
                            "Inconsistent contrast",
                        )
                icc, sd = (f"{float(item[k]):+.6f}" if item[k] else "NA" for k in keys)
                cells.append(icc + "/" + sd)
                record = dict(
                    comparison=comparison,
                    contrast=c,
                    measure=m,
                    model=name,
                    visit_icc_change=icc,
                    paired_sd_change=sd,
                )
                for label, count in zip(("paired", "visit"), counts):
                    for key, value in zip(("lower", "tied", "higher"), count.split("/")):
                        record[label + "_" + key] = value if name == model else "NA"
                deltas.append(record)
            print(comparison, c, m, *cells, *counts)

    audit = dict(
        group=group,
        revision=info["code"][:12],
        eligible=rec["eligible"],
        included=rec["paired"],
        mriqc_omissions=len(missing),
        z_hashes=len(auxiliary),
        affine_placements=sum(
            x["method"] == "exploratory 12-parameter standard-to-T1w anatomical FLIRT"
            for x in places.values()
        ),
        minimum_dice=format(min(v["dice"] for v in places.values()), ".3f"),
        minimum_nacc_fraction=format(min(float(x["NAcc_fraction"]) for x in coverage), ".3f"),
    )
    for level in ("run1", "run2", "both_runs", "session_means", "nested"):
        audit[level + "_person_zero"] = flags[level, "person_boundary"]
    audit["nested_visit_zero"] = flags["nested", "visit_boundary"]
    filename = "reported-af.tsv" if group == "ABCDEF" else "reported-dg.tsv"
    primary = [current[c, m, k] for c, m in OUTCOMES if group == "ABCDEF" or c != "7" for k in group]
    return {"retest-deltas.tsv": deltas, "retest-audit.tsv": [audit], filename: primary}


def command(root, *args):
    return subprocess.run(
        args,
        cwd=root,
        text=True,
        capture_output=True,
        timeout=90,
        env={**os.environ, "GIT_OPTIONAL_LOCKS": "0"},
    )


def discover(projects):
    """Filter by name before accessing siblings. Also accept registered worktrees of these repos."""
    found = set()
    for root in sorted(projects.iterdir()):
        if not CHECKOUT.fullmatch(root.name) or root.is_symlink() or not root.is_dir():
            continue
        if root.stat().st_uid != os.getuid() or not (root / ".git").exists():
            continue
        found.add(root)
        for line in command(root, "git", "worktree", "list", "--porcelain").stdout.splitlines():
            if line.startswith("worktree "):
                other = Path(line[9:])
                if (
                    projects in other.parents
                    and other.is_dir()
                    and not other.is_symlink()
                    and other.stat().st_uid == os.getuid()
                ):
                    found.add(other)
    return sorted(found)


def inspect(root, tool, projects):
    home = root / ".nosc" / tool
    latest = home / "launch.json"
    if not (root / tool).is_file() or (not home.is_dir() and not root.name.startswith("nosc-" + tool)):
        return
    check(
        not (root / tool).is_symlink() and checksum(root / tool) == checksum(HERE.parents[1] / tool),
        "Wrapper differs from reviewed version",
    )
    launch = read(latest) if latest.is_file() else {}
    status = command(root, "./" + tool, "status")
    results = command(root, "./" + tool, "results")
    active = locked(home / "runner.lock")
    log = Path(launch.get("log", ""))
    lines = log.read_text(errors="replace").splitlines() if log.is_file() else []
    print(
        root.name,
        tool,
        "lock",
        "active" if active else "idle",
        "status/results return codes",
        status.returncode,
        results.returncode,
        "last log errors",
        sum("Traceback" in x or "stopped." in x.lower() for x in lines),
    )
    for line in status.stdout.splitlines():
        if (
            line.startswith(("Runner ", "Retest ", "No retest", "No split"))
            or "matched runs verified" in line
        ):
            print(line)
    if not home.is_dir():
        return
    if tool == "retest":
        candidates = sorted(p for p in home.iterdir() if STAMP.fullmatch(p.name))
    else:
        candidates = sorted(home.glob("*/reports/*"))
    if not candidates:
        print("No attempt here" if not launch else "Preflight or no report directory yet")
    for p in candidates:
        if p.is_symlink() or not p.is_dir():
            continue
        current = p == Path(results.stdout.strip()) if results.returncode == 0 else False
        print(p.name, "current" if current else "other attempt")
        if tool == "split-reference":
            saved = home / "logs" / (p.name + ".json")
            if saved.is_file():
                state = read(saved)
                print("Saved status", state["stage"], "completed", state.get("completed", "unknown"))
        for group in ("ABCDEF", "DG") if tool == "retest" else ("split",):
            path = p if group == "split" else p / group
            receipt = path / ("verified.json" if group == "split" else "receipt.json")
            if not receipt.is_file():
                state = home / "logs" / (p.name + ".json")
                stopped = state.is_file() and read(state).get("stage") == "Stopped"
                print(
                    group,
                    "no receipt",
                    (
                        "running"
                        if active and current
                        else (
                            "failed" if stopped or (p / (group + "-failure.log")).exists() else "incomplete"
                        )
                    ),
                )
                continue
            try:
                if group == "split":
                    split(p, projects)
                else:
                    retest(path, group)
            except (ValueError, KeyError, TypeError, IndexError, OSError) as exc:
                print(group, "UNVERIFIED", str(exc) if type(exc) is ValueError else type(exc).__name__)


def main():
    projects = Path(sys.argv[1]).resolve()
    roots = discover(projects)
    if not roots:
        print("No matching project checkout accessible")
    for root in roots:
        state = command(root, "git", "status", "--short", "--branch").stdout.splitlines()
        print(
            root.name,
            command(root, "git", "rev-parse", "HEAD").stdout.strip(),
            state[:1],
            "changes",
            len(state[1:]),
        )
        for tool in ("retest", "split-reference"):
            try:
                inspect(root, tool, projects)
            except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
                print(tool, "inaccessible or incomplete", type(exc).__name__)


if __name__ == "__main__":
    main()
