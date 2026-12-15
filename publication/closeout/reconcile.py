"""Check the public record. No images, individual results or new fits are required."""

import argparse
import csv
import re
from decimal import Decimal as D
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
PUB = HERE.parent
LABELS = {"MID anticipation": "7", "Shared Reward pooled": "11", "Shared Reward interaction": "14"}
OUTCOMES = [(c, m) for c in LABELS.values() for m in ("BRS", "NAcc")]
METRICS = (
    "mean_run_icc",
    "both_runs",
    "session_means",
    "person_var",
    "visit_var",
    "residual_var",
    "adjusted_within_session_sd",
)
FIELDS = ("contrast", "measure", "strategy", "runs", "visits", *METRICS)
SIZES = (1, 5, 10, 20, 50, 100)


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def save(path, table):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(table[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)


def report_table(text, group):
    """Whitelist just the two primary scalar outcomes in comparison.report, at display precision."""
    lines = [s.strip("|").split("|") for s in text.splitlines() if s.startswith("|")]
    check(
        lines
        and lines[0]
        == "Contrast|Measure|Strategy|Runs|Pairs|Run ICC|Both runs|Session means|Person variance|Visit variance|Residual variance|Paired SD".split(
            "|"
        ),
        "Unexpected report format",
    )
    result = []
    for label, measure, strategy, *items in lines[2:]:
        values = ["NA" if item == "—" else item for item in items]
        check(len(items) == len(FIELDS) - 3, "Missing report fields")
        result.append(dict(zip(FIELDS, [LABELS[label], measure, strategy, *values])))
    index(result, group)
    return result


def index(table, group):
    keys = {(c, m, s) for c, m in OUTCOMES if group == "ABCDEF" or c != "7" for s in group}
    lookup = {(r["contrast"], r["measure"], r["strategy"]): r for r in table}
    check(set(lookup) == keys and len(table) == len(keys), "Incomplete or duplicate report rows")
    for (c, m, s), r in lookup.items():
        counts = ("87", "43") if c == "7" else ("88", "44")
        check((r["runs"], r["visits"]) == counts, "Check run/visit membership before comparing")
        for k in METRICS:
            if r[k] == "NA" and k in METRICS[:2]:
                continue
            check(re.fullmatch(r"[0-9]+(?:\.[0-9]+)?(?:e[+-][0-9]+)?", r[k]), "Invalid report value")
    return lookup


def changes(table):
    """The paired design is enforced upstream by stats.analyze. Deltas use rounded report rows."""
    estimates = index(table, "ABCDEF")
    result = []
    for comparison in ("D-A", "F-E"):
        for c, m in OUTCOMES:
            lhs, rhs = (estimates[c, m, s] for s in comparison[::2])
            delta = dict(
                contrast=c, measure=m, comparison=comparison, runs=lhs["runs"], visits=lhs["visits"]
            )
            for k in METRICS[2:]:
                delta[k] = format(D(lhs[k]) - D(rhs[k]), "+f")
            base = D(rhs["adjusted_within_session_sd"])
            delta["sd_change_percent"] = (
                format(100 * D(delta["adjusted_within_session_sd"]) / base, "+.3f") if base else "NA"
            )
            result.append(delta)
    return result


def archive_ranges(folder):
    """Aggregate existing agreement estimates, withholding person and visit identities."""
    summary = rows(PUB / "retest/summary.tsv")
    observations = rows(folder / "observations.tsv")
    agreement = rows(folder / "agreement.tsv")
    results = []
    for c, m in OUTCOMES:

        def select(table):
            return [
                r
                for r in table
                if (r["contrast"], r["measure"], r["model"], r["strategy"])
                == (c, m, "multiecho_fmriprep", "archive")
            ]

        obs = select(observations)
        visits = {(r["participant"], r["session"]) for r in obs}
        check(
            len(obs) == len({(r["participant"], r["session"], r["run"]) for r in obs}) == 88
            and len(visits) == 44
            and {r["run"] for r in obs} == {"1", "2"},
            "Archive pairs differ",
        )
        people = [r for r in select(agreement) if r["participant"] != "pooled"]
        (pooled,) = [r for r in select(agreement) if r["participant"] == "pooled"]
        (original,) = select(summary)
        check(
            len(people) == len({r["participant"] for r in people}) == 4
            and all(int(r["pairs"]) == sum(p == r["participant"] for p, _ in visits) for r in people)
            and pooled["adjusted_within_session_sd"] == original["adjusted_within_session_sd"],
            "Unmatched archive agreement",
        )
        entry = dict(contrast=c, measure=m, people=4, visits=len(visits), runs=len(obs))
        for k in ("pairs", "adjusted_within_session_sd", "adjusted_session_mean_sd"):
            values = [D(r[k]) for r in people]
            entry[k + "_min"] = min(values)
            entry[k + "_max"] = max(values)
        results.append({k: str(v) for k, v in entry.items()})
    return results


def split_table(table):
    output = []
    for key in [f"split_rms_{n}" for n in SIZES] + ["rms_100_minus_1"]:
        group = [r for r in table if r["comparison"] == key and r["metric"] == "mm"]
        people = [r for r in group if r["participant"] != "pooled"]
        check(
            len(group) == 5 and len({r["participant"] for r in people}) == 4 and len(people) == 4,
            "Incomplete participant summaries",
        )
        (pool,) = [r for r in group if r["participant"] == "pooled"]
        check(
            all(r["visits"] == "3" and r["expected"] == "14" for r in people)
            and pool["visits"] == "12"
            and pool["expected"] == "56"
            and sum(int(r["observations"]) for r in people) == int(pool["observations"]),
            "Wrong coverage",
        )
        vals = [float(r["median"]) for r in people]
        check(abs(median(vals) - float(pool["median"])) < 1e-12, "Wrong pooled RMS")
        output.append(
            dict(
                comparison=key,
                runs=pool["observations"],
                planned="56",
                visits="12",
                people="4",
                median_mm=pool["median"],
                minimum_mm=str(min(vals)),
                maximum_mm=str(max(vals)),
            )
        )
    return output


def review():
    anatomy = rows(PUB / "anatomy.tsv")
    maps = rows(PUB / "reviewed.tsv")
    by_person = rows(PUB / "boundary-by-person.tsv")
    check(len(anatomy) == 23 and len(maps) == 75, "Unexpected reviewed record")
    for r in anatomy + maps:
        n = "56" if r["measure"] == "mean" else "24"
        check(
            r["people"] == "4"
            and r["visits"] == "12"
            and r.get("observations", r.get("pairs")) == r.get("expected", r.get("planned")) == n,
            "Review coverage",
        )
    a = {(r["metric"], r["comparison"]): D(r["median"]) for r in anatomy}
    people = [r for r in by_person if r["participant"] != "pooled"]
    check(
        len({r["participant"] for r in people}) == len(people) == 4
        and all(r["visits"] == "3" and r["observations"] == "14" for r in people),
        "Missing visits",
    )
    visits = [D(r[k]) for r in people for k in ("minimum", "median", "maximum")]
    score = median(D(r["median"]) for r in people)
    check(
        abs(score - a["boundary_rank", "D-A"]) < D("1e-14") and min(visits) > 0,
        "Check visit signs or participant median",
    )
    print("Positive visit medians", sum(x > 0 for x in visits), "of", len(visits))
    for metric in ("reference_rank", "matched_reference_rank", "matched_mean_rank", "boundary_rank"):
        print(metric, "D-A points", 100 * a[metric, "D-A"])
    print("D vs A RMS mm", a["between_rms_mm", "D-A"])
    for comparison in ("B-A", "C-A", "D-A"):
        print(comparison, "Figure 1 points", 100 * a["boundary_rank", comparison])
    scores = {(r["model"], r["measure"], r["comparison"]): D(r["median"]) for r in maps}
    print(
        "Mean r, A and paired B-A, C-A, D-A",
        *(scores["mean", "mean", c] for c in ("A", "B-A", "C-A", "D-A")),
    )
    print("Task r A, D, paired D-A primary, D-A sensitivity, eight-map interaction")
    for c in ("cope7", "cope8", "cope11", "cope14"):
        print(
            c,
            *(scores["primary", c, k] for k in ("A", "D", "D-A")),
            scores["sensitivity", c, "D-A"],
            scores["added", c, "D-A"],
        )

    archived = rows(PUB / "retest/summary.tsv")
    check(
        len(archived) == 27
        and all(r["runs"] == "88" and r["visits"] == "44" and r["strategy"] == "archive" for r in archived),
        "Archive coverage",
    )
    fits = {(r["model"], r["contrast"], r["measure"]): r for r in archived}
    iccs = rows(PUB / "retest/icc-check.tsv")
    errors = []
    for r in iccs:
        v = fits[r["model"], r["contrast"], r["measure"]][r["level"]]
        check(v == r["portable"], "Wrong archived model")
        if v == "NA":
            check(r["adjusted_icc"] == "NA", "Undefined ICC lost")
        else:
            errors.append(abs(D(v) - D(r["adjusted_icc"])))
    check(len(iccs) == 24 and len(errors) == 19 and max(errors) < D("5e-8"), "R ICC comparison")
    print(
        "R ICCs defined, undefined, maximum absolute error",
        len(errors),
        len(iccs) - len(errors),
        max(errors),
    )
    nested = rows(PUB / "retest/nested-check.tsv")
    check(
        len(nested) == 18
        and all(
            fits["multiecho_fmriprep", r["contrast"], r["measure"]][r["component"]] == r["portable"]
            for r in nested
        ),
        "Nested model mismatch",
    )
    print(
        "Maximum absolute variance difference from R",
        max(abs(D(r["R"]) - D(r["portable"])) for r in nested),
    )
    brs = [fits["multiecho_fmriprep", c, "BRS"] for c in LABELS.values()]
    for r in brs:
        print("Archive BRS", r["contrast"], *(r[k] for k in METRICS[:3]))
    print(
        "Archive BRS 14/11 ratios, participant and residual",
        *(D(brs[2][k]) / D(brs[1][k]) for k in ("person_var", "residual_var")),
    )


# No free-text fields in a public export. These are the only two study layouts.
EXPORTS = {
    "split-reference": ("split-final.tsv", "split-audit.tsv"),
    "retest": ("retest-deltas.tsv", "retest-audit.tsv", "reported-af.tsv", "reported-dg.tsv"),
}
DIRECTIONS = [f"{kind}_{sign}" for kind in ("paired", "visit") for sign in ("lower", "tied", "higher")]
FLAGS = "run1_person_zero run2_person_zero both_runs_person_zero session_means_person_zero nested_person_zero nested_visit_zero".split()


def numeric(r, fields, pattern):
    check(all(re.fullmatch(pattern, str(r[f])) for f in fields), "Invalid aggregate number")


def split_export(data, audit):
    (info,) = audit
    fields = "runs visits people transforms direction_rows minimum_gap".split()
    check(list(info) == ["revision", *fields, "minimum_boundary_fraction"], "Split audit fields")
    numeric(info, fields, r"[0-9]+")
    numeric(info, ["minimum_boundary_fraction"], r"[01](?:\.[0-9]+)?")
    counts = [int(info[k]) for k in fields]
    check(
        counts[:5] == [56, 12, 4, 672, 672]
        and counts[-1] >= 20
        and 0 < float(info["minimum_boundary_fraction"]) <= 1,
        "Split denominator, separation or support",
    )
    keys = [
        f"{k}_{n}"
        for n in SIZES
        for k in ("disjoint_minus_sbref", "same_minus_A", "overlap_minus_disjoint", "split_rms")
    ]
    keys += ["disjoint_100_minus_1", "rms_100_minus_1", "full_D_minus_sbref"]
    check([r["comparison"] for r in data] == keys, "Incomplete split estimates")
    for r in data:
        check(list(r) == ["comparison", "unit", "median", "minimum", "maximum"], "Split fields")
        numeric(r, ["median", "minimum", "maximum"], r"[+-][0-9]+\.[0-9]{5}")
        k = r["comparison"]
        check(r["unit"] == ("mm" if "rms" in k else "points"), "Wrong unit")
        lo, med, hi = [D(r[f]) for f in ("minimum", "median", "maximum")]
        check(lo <= med <= hi and (lo >= 0 or not k.startswith("split_rms")), "Invalid range")


def retest_export(data, audit, af, dg):
    fields = "eligible included mriqc_omissions z_hashes affine_placements".split()
    check([r["group"] for r in audit] == ["ABCDEF", "DG"], "Retest groups")
    for r, expected in zip(audit, ([179, 175, 4, 526], [90, 88, 2, 352])):
        check(
            list(r) == ["group", "revision", *fields, "minimum_dice", "minimum_nacc_fraction", *FLAGS],
            "Retest audit fields",
        )
        numeric(r, [*fields, *FLAGS], r"[0-9]+")
        numeric(r, ["minimum_dice", "minimum_nacc_fraction"], r"[01]\.[0-9]{3}")
        check(
            [int(r[k]) for k in fields[:4]] == expected
            and int(r["affine_placements"]) <= 4
            and 0.8 <= float(r["minimum_dice"]) <= 1
            and 0 < float(r["minimum_nacc_fraction"]) <= 1,
            "Retest coverage",
        )
    estimates = {"ABCDEF": index(af, "ABCDEF"), "DG": index(dg, "DG")}
    for r in af + dg:
        check(list(r) == list(FIELDS), "Primary report fields")
    expected = set()
    for comparison in ("D-A", "F-E", "G-D"):
        models = ("workflow_comparison",) if comparison == "G-D" else ("motion_cosine", "plus_acompcor")
        for c, m in OUTCOMES:
            if c == "7" and comparison == "G-D":
                continue
            for fit in models:
                for kind in ("native_fit", "post_z_5mm"):
                    expected.add((comparison, c, m, fit + "_" + kind))
    keys = ["comparison", "contrast", "measure", "model"]
    values = ["visit_icc_change", "paired_sd_change"]
    for r in data:
        check(list(r) == [*keys, *values, *DIRECTIONS], "Retest fields")
        key = tuple(r[k] for k in keys)
        check(key in expected, "Unexpected or duplicate retest result")
        expected.remove(key)
        comparison, c, m, model = key
        numeric(r, values, r"[+-][0-9]+\.[0-9]{6}")
        if model not in ("motion_cosine_native_fit", "workflow_comparison_native_fit"):
            check(all(r[k] == "NA" for k in DIRECTIONS), "Participant counts are primary only")
            continue
        numeric(r, DIRECTIONS, r"[0-4]")
        check(
            all(sum(int(r[k]) for k in fields) == 4 for fields in (DIRECTIONS[:3], DIRECTIONS[3:])),
            "Missing participant directions",
        )
        baseline = estimates["DG" if comparison == "G-D" else "ABCDEF"]
        for field, delta in zip(("session_means", "adjusted_within_session_sd"), values):
            a, b = [D(baseline[c, m, strategy][field]) for strategy in comparison[::2]]
            # Reports round each estimate to five significant digits. Linux2 rounds the difference last.
            tol = D("0.0000005") + sum(D("0.5").scaleb(v.adjusted() - 4) for v in (a, b) if v)
            check(abs(a - b - D(r[delta])) <= tol, "Contrast inconsistent with printed estimates")
    check(not expected, "Missing retest estimates")


def verify_export(tool, tables):
    check(set(tables) == set(EXPORTS[tool]), "Unexpected export files")
    data, audit, *reports = [tables[k] for k in EXPORTS[tool]]
    check(all(re.fullmatch("[0-9a-f]{12}", r["revision"]) for r in audit), "Invalid revision")
    if tool == "retest":
        retest_export(data, audit, *reports)
    else:
        split_export(data, audit)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="Regenerate aggregates for supplied inputs and A-F changes"
    )
    parser.add_argument("--archive", type=Path, help="Private retest archive output folder")
    parser.add_argument("--reports", type=Path, help="Check a retest attempt's printed reports")
    parser.add_argument("--interim", type=Path, help="Check the archived 45-run summary.tsv only")
    args = parser.parse_args()
    review()
    if args.archive:
        limits = archive_ranges(args.archive)
        dest = HERE / "archive-ranges.tsv"
        if args.write:
            save(dest, limits)
        check(limits == rows(dest), "Archive range mismatch")
    for group in ("ABCDEF", "DG"):
        filename = HERE / ("reported-af.tsv" if group == "ABCDEF" else "reported-dg.tsv")
        if args.reports:
            source = (args.reports / group / "report.md").read_text()
            report = report_table(source, group)
            if args.write:
                save(filename, report)
            check(rows(filename) == report, f"{group} report differs from snapshot")
        table = rows(filename)
        index(table, group)
        if group == "ABCDEF":
            derived = changes(table)
            target = HERE / "paired-changes.tsv"
            if args.write:
                save(target, derived)
            check(derived == rows(target), "Stale paired changes")
    target = HERE / "split-interim.tsv"
    if args.interim:
        extracted = split_table(rows(args.interim))
        check(all(r["runs"] == "45" for r in extracted), "Only the 45-run interim belongs here")
        if args.write:
            save(target, extracted)
        check(extracted == rows(target), "Interim split snapshot differs")
    interim = rows(target)
    check(len(interim) == 7 and all(r["runs"] == "45" for r in interim), "Interim coverage")
    for tool, paths in EXPORTS.items():
        verify_export(tool, {k: rows(HERE / k) for k in paths})
    print("Public split and retest aggregates checked. Receipt verification requires Linux2.")


if __name__ == "__main__":
    main()
