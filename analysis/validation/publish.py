"""Render manuscript tables, figures and a compact results extract from the same rows."""

from __future__ import annotations
import os

from analysis.transfer.report import CONDITIONS, CONTRASTS
from noscflow.config import checksum, save
from . import findings
from .tables import aggregate, write

TITLES = {
    "mean": "Mean echo 2",
    "cope14": "Shared Reward · partner difference",
    "cope11": "Shared Reward · all partners",
    "cope7": "MID · reward anticipation",
    "cope8": "MID · feedback",
}
METHODS = {
    "A": "Separate scan, mean field",
    "B": "Separate scan, first field",
    "C": "Separate scan, early field",
    "D": "Corrected run average",
    "E": "Separate scan + template",
    "F": "Run average + template",
}
CHANGES = {
    "D-A": "Run average vs separate scan",
    "F-E": "Same, with a template",
    "E-A": "Add template to separate scan",
    "F-D": "Add template to run average",
    "B-A": "First vs mean field",
    "C-A": "Early vs mean field",
}
PEOPLE = ("101", "103", "104", "105")


def number(val, sign=False):
    if val is None:
        return "—"
    return format(val, "+.5f" if sign else ".5f")


def lookup(summary):
    return {
        (
            r["analysis"],
            r["model"],
            r["measure"],
            r["region"],
            r["metric"],
            r["comparison"],
            r["participant"],
        ): r
        for r in summary
    }


def label(row):
    if not row or row["median"] is None:
        return "unavailable"
    return (
        f'{number(row["median"],True)} [{number(row["minimum"],True)}, '
        f'{number(row["maximum"],True)}] ({row["observations"]}/{row["expected"]})'
    )


def compact(summary):
    """Small, human-readable numerical extract for review from an offline host."""
    groups = lookup(summary)
    lines = ["analysis model measure metric comparison n/expected median min max"]
    for key, r in groups.items():
        analysis, model, measure, region, metric, comparison, person = key
        if person != "pooled" or region != "brain":
            continue
        show = (
            (
                analysis == "alignment"
                and (
                    comparison in ("D-A", "F-E")
                    or (metric == "boundary_rank" and comparison in (*CONDITIONS, *CONTRASTS))
                )
            )
            or (
                analysis == "repeatability"
                and (
                    comparison in ("A", "D", "D-A")
                    or (measure in ("mean", "cope14") and model != "sensitivity")
                )
                and metric == "r"
            )
            or (analysis == "maps" and comparison == "D-A" and metric == "apparent_fwhm_mm")
            or (analysis == "nuisance" and comparison in ("D", "A", "D-A"))
            or (analysis == "legacy" and comparison == "G-A")
        )
        if show:
            lines.append(
                " ".join(
                    [
                        analysis,
                        model,
                        measure,
                        metric,
                        comparison,
                        f'{r["observations"]}/{r["expected"]}',
                        number(r["median"]),
                        number(r["minimum"]),
                        number(r["maximum"]),
                    ]
                )
            )
    return "\n".join(lines) + "\n"


def narrative(summary, issues):
    data = lookup(summary)

    def take(section, model, measure, metric, comparison="D-A"):
        return data.get((section, model, measure, "brain", metric, comparison, "pooled"))

    boundary = take("alignment", "mean", "mean", "boundary_rank")
    control = take("alignment", "mean", "mean", "reference_rank")
    direction = "The matched boundary comparison is incomplete."
    if boundary and boundary["observations"] == 56 and boundary["people"] == 4:
        if boundary["maximum"] < 0:
            direction = "All four participant medians favored the separate scan for matched boundary alignment."
        elif boundary["minimum"] > 0:
            direction = "All four participant medians favored the corrected average for matched boundary alignment."
        else:
            direction = "The matched boundary scores did not consistently favor one approach across participants."
    lines = [
        "# Night Owls validation",
        "",
        f"{len(issues)} input or analysis exceptions recorded in issues.json.",
        "",
        "## OHBM draft",
        "",
        "**Methods.** We evaluated four intensively sampled participants in Night Owls using "
        "fMRIPrep 26.0.0rc1. We applied six registrations to each run's fixed second-echo mean "
        "and unthresholded native task effects. We measured functional gradient ranks at anatomical "
        "gray–white boundaries on common voxel support. We correlated maps across matched visits "
        "within participants, then summarized paired differences by visit and participant.",
        "",
        "**Results.** For the corrected run average minus the mean-field single-band reference, "
        f"boundary rank changed by {label(control)} on the reference images and {label(boundary)} "
        f"on the same functional measurements. {direction} "
        f"Mean-image repeatability changed by {label(take('repeatability','mean','mean','r'))}. "
        f"The Shared Reward partner contrast changed by {label(take('repeatability','primary','cope14','r'))} "
        f"and by {label(take('repeatability','sensitivity','cope14','r'))} with six aCompCor terms.",
        "",
        "Brackets give the range of participant medians. Counts show observed and expected "
        "run comparisons. These are descriptive measurements in four people. A change in map "
        "similarity can reflect blurring, coverage or task noise. It cannot establish true anatomical accuracy.",
        "",
        "## Registration definitions",
        "",
    ]
    lines += [f"- **{key}** {text}" for key, text in METHODS.items()]
    lines.extend(
        [
            "",
            "A–D register each run directly to anatomy. E and F use a within-person template "
            "built without intensities from the evaluation visits. E uses the mean field. "
            "B uses the first retained field and C averages early low-motion fields. "
            "All six use dynamic distortion correction for the time series.",
            "",
            "## Image and support checks",
            "",
            "On identical support across six references and six projected means, D minus A changed "
            f"boundary rank by {label(take('alignment','mean','mean','matched_reference_rank'))} "
            f"for reference images and {label(take('alignment','mean','mean','matched_mean_rank'))} "
            "for fixed echo means. This secondary check uses the same gradient estimator in both cases.",
            "",
            "## Absolute scores and paired changes",
            "",
            "MID denotes monetary incentive delay. Shared Reward contrasts compare reward with "
            "punishment, either across partners or for stranger minus computer. MID contrasts "
            "compare reward with neutral anticipation and positive with negative feedback.",
            "",
            "Single-method correlations use both visits' overlap. Each paired correlation "
            "difference uses all four maps' overlap. Subtracting displayed medians can give "
            "a different value. Coverage is a fraction, distance and apparent width are in mm.",
            "",
            "|Analysis|Model|Map|Metric|Method or change|Median [range] (runs)|",
            "|---|---|---|---|---|---|",
        ]
    )
    for r in summary:
        if (
            r["participant"] != "pooled"
            or r["region"] != "brain"
            or r["analysis"].endswith("_all_runs")
        ):
            continue
        if r["analysis"] == "maps" and r["metric"] not in ("coverage", "apparent_fwhm_mm"):
            continue
        if r["metric"] == "pair_coverage":
            continue
        lines.append(
            f'|{r["analysis"]}|{r["model"]}|{TITLES.get(r["measure"],r["measure"])}|'
            f'{r["metric"]}|{r["comparison"]}|{label(r)}|'
        )
    lines.extend(
        [
            "",
            "## Interpretation and next experiments",
            "",
            "Examine the matched rank alongside boundary coverage, apparent smoothness and "
            "transform displacement. A smaller difference after matching is consistent with "
            "reference contrast or coverage contributing to the initial comparison. The same "
            "BOLD run contributes to D/F registration and evaluation, which can favor those methods.",
            "",
            "Inspect both primary and sensitivity estimates. Fit task-specific models with "
            "independent physiological measurements to distinguish reproducible noise from task signal. "
            "An independent acquisition for evaluating registration would address shared-image bias. "
            "To isolate time-varying distortion, fix reference, transforms, masks, frames and model, "
            "then change only the field applied during resampling.",
            "",
            "See observations.tsv for matched supports, visits.tsv for the session distribution, "
            "summary.tsv for all participant and pooled estimates, and issues.json for missing data.",
        ]
    )
    return "\n".join(lines) + "\n"


def figures(summary, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "pdf.fonttype": 42,
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
            "axes.labelcolor": "#243b4b",
            "text.color": "#17334a",
            "xtick.color": "#405665",
            "ytick.color": "#17334a",
        }
    )
    data = lookup(summary)
    panels = [
        ("alignment", "mean", "mean", "boundary_rank", "Matched boundary rank"),
        ("repeatability", "mean", "mean", "r", "Mean image · change in r"),
        ("repeatability", "primary", "cope14", "r", "Shared Reward · change in r"),
    ]
    for filename, title, measures, labels in [
        (
            "registration",
            "Registration effects on identical functional measurements",
            panels,
            CHANGES,
        ),
        (
            "components",
            "Change in task repeatability with six aCompCor terms",
            [
                ("nuisance", "added", k, "delta_r", TITLES[k])
                for k in ("cope14", "cope11", "cope7", "cope8")
            ],
            METHODS,
        ),
    ]:
        fig, axes = plt.subplots(1, len(measures), figsize=(14 if len(measures) == 4 else 12, 5.3))
        fig.subplots_adjust(left=0.265, right=0.98, bottom=0.22, top=0.76, wspace=0.24)
        for j, (ax, (analysis, model, measure, metric, heading)) in enumerate(zip(axes, measures)):
            ax.axvline(0, color="#899da9", lw=1, zorder=1)
            ax.set_axisbelow(True)
            ax.grid(axis="x", color="#e5ebee", lw=0.7)
            for y, key in enumerate(labels):
                if y % 2 == 0:
                    ax.axhspan(y - 0.49, y + 0.49, color="#f4f7f8", zorder=-2)
                for i, person in enumerate((*PEOPLE, "pooled")):
                    row = data.get((analysis, model, measure, "brain", metric, key, person))
                    if row and row["median"] is not None:
                        pooled = person == "pooled"
                        ax.scatter(
                            row["median"],
                            y + (0 if pooled else (i - 1.5) * 0.14),
                            marker="D" if pooled else "o",
                            s=44 if pooled else 24,
                            color="#bb4819" if pooled else "#006c70",
                            edgecolors="white",
                            linewidths=0.6,
                            zorder=4 if pooled else 3,
                        )
            ax.set_yticks(
                range(len(labels)), [f"{k}   {v}" for k, v in labels.items()] if j == 0 else []
            )
            ax.set_ylim(len(labels) - 0.5, -0.5)
            ax.tick_params(length=0, pad=6)
            ax.xaxis.set_major_locator(MaxNLocator(4))
            ax.set_title(heading.replace(" · ", "\n"), fontsize=11, weight="bold", pad=10)
            ax.margins(x=0.12)
        fig.text(0.04, 0.92, title, fontsize=18, weight="bold")
        fig.text(
            0.04,
            0.085,
            "Circles show individual participant medians. Orange diamonds show their median. "
            "Positive values indicate higher scores with the change shown.",
            fontsize=10,
        )
        fig.text(
            0.04,
            0.035,
            "Each point summarizes visits within a person. See the summary table for available pairs. "
            "r is the within-person spatial correlation across visits.",
            fontsize=9,
            color="#405665",
        )
        for ext in ("pdf", "png"):
            fig.savefig(out / (filename + "." + ext), dpi=320)
        plt.close(fig)


def render(rows, out, issues, metadata):
    visits, summary = aggregate(rows)
    index = lookup(summary)
    findings.reconcile(index, out / "comparison-to-reviewed.tsv", issues)
    write(out / "observations.tsv", rows)
    write(out / "visits.tsv", visits)
    write(out / "summary.tsv", summary)
    write(out / "pooled.tsv", [r for r in summary if r["participant"] == "pooled"])
    save(out / "issues.json", issues)
    report = narrative(summary, issues)
    if metadata.get("extended"):
        report += findings.extended(index, metadata, out)
    (out / "report.md").write_text(report)
    text = compact(summary)
    (out / "readout.txt").write_text(text)
    print(text)
    os.environ["MPLCONFIGDIR"] = str(out / ".mpl")
    figures(summary, out)
    metadata["files"] = {p.name: checksum(p) for p in sorted(out.iterdir()) if p.is_file()}
    save(out / "provenance.json", metadata)
    return summary
