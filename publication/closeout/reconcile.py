"""Check the public record. No images, individual results or new fits are required."""

import argparse
import csv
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
            check(D(r[k]).is_finite() and D(r[k]) >= 0, "Invalid report value")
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
    print("Rounded reports and interim rows checked. Private Linux2 receipts are a separate check.")


if __name__ == "__main__":
    main()
