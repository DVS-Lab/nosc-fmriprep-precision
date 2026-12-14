"""Recreate the descriptive figures from the reviewed Linux2 aggregates."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

ROOT = Path(__file__).resolve().parent
INK, SECONDARY = "#152f41", "#435a69"
TEAL, ORANGE = "#00695f", "#b04515"


def read_table():
    result = {}
    with (ROOT / "reviewed.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            key = tuple(r[name] for name in ("analysis", "model", "measure", "comparison"))
            values = tuple(float(r[k]) for k in ("minimum", "median", "maximum"))
            if key in result or not -2 <= values[0] <= values[1] <= values[2] <= 2:
                raise ValueError(key)
            expected = 56 if r["measure"] == "mean" else 24
            if (int(r["people"]), int(r["visits"]), int(r["planned"])) != (4, 12, expected):
                raise ValueError("Check sampling for " + str(key))
            if int(r["pairs"]) != expected:
                raise ValueError("Update figure denominators for " + str(key))
            result[key] = values
    return result


def canvas(title, subtitle):
    fig = plt.figure(figsize=(11.2, 6.3))
    fig.text(0.032, 0.933, title, fontsize=18, weight="bold", color=INK)
    fig.text(0.033, 0.873, subtitle, fontsize=11.5, color=SECONDARY)
    return fig


def axis(fig, left, width, title, limits, ticks):
    ax = fig.add_axes([left, 0.205, width, 0.54])
    ax.set_xlim(limits)
    ax.set_ylim(3.5, -0.5)
    ax.set_xticks(ticks)
    ax.set_yticks([])
    ax.tick_params(axis="x", labelsize=9, length=0, pad=7, colors=SECONDARY)
    ax.spines[:].set_visible(False)
    ax.grid(axis="x", linewidth=0.7, color="#dce5e8")
    ax.axvline(0, color="#8499a4", lw=1.15)
    ax.set_title(title, fontsize=11.6, color=INK, pad=12, weight="bold")
    for y in (0.5, 1.5, 2.5):
        ax.axhline(y, color="#e4ebed", lw=0.75)
    return ax


def interval(ax, y, values, color, decimals, dy=0, **kwargs):
    minimum, median, maximum = values
    ax.plot([minimum, maximum], [y, y], lw=2.1, color=color, solid_capstyle="round")
    ax.scatter([minimum, maximum], [y, y], marker="|", s=46, color=color)
    ax.scatter([median], [y], s=63, color=color, zorder=4, edgecolors="white", linewidths=0.9)
    ax.annotate(
        f"{median:+.{decimals}f}".replace("-", "−"),
        (median, y),
        xytext=(0, dy or 8),
        textcoords="offset points",
        va="bottom" if dy >= 0 else "top",
        ha="center",
        fontsize=9.4,
        weight="bold",
        color=color,
        **kwargs,
    )


def finish(fig, name, foot, detail):
    fig.text(0.033, 0.084, foot, color=INK, fontsize=10.3)
    fig.text(0.033, 0.042, detail, color=SECONDARY, fontsize=9.4)
    for ext in ["pdf", "png"]:
        fig.savefig(
            ROOT / (name + "." + ext),
            dpi=320,
            facecolor="white",
            metadata={
                "Creator": "Night Owls analysis",
                **({"CreationDate": None} if ext == "pdf" else {}),
            },
        )
    plt.close(fig)


def boundaries():
    with (ROOT / "anatomy.tsv").open() as f:
        tests = {
            r["metric"]: r for r in csv.DictReader(f, delimiter="\t") if r["comparison"] == "D-A"
        }
    with (ROOT / "boundary-by-person.tsv").open() as f:
        people = list(csv.DictReader(f, delimiter="\t"))
    if len(people) != 5 or people[-1]["participant"] != "pooled":
        raise ValueError("Check participant coverage")

    def points(row):
        return tuple(100 * float(row[k]) for k in ("minimum", "median", "maximum"))

    if points(people[-1]) != points(tests["boundary_rank"]):
        raise ValueError("Pooled and participant tables differ")
    fig = canvas(
        "Testing the same functional image reverses the result",
        "Change in gray–white boundary rank in percentile points  ·  Corrected run average minus separate reference scan",
    )
    left = fig.add_axes([0.057, 0.305, 0.416, 0.395])
    right = fig.add_axes([0.61, 0.305, 0.343, 0.395])
    for ax, limits, ticks in (
        (left, (-2.50, 1.50), [-2, -1, 0, 1]),
        (right, (-0.025, 1.08), [0, 0.25, 0.5, 0.75, 1]),
    ):
        ax.set_xlim(*limits)
        ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(
            FuncFormatter(lambda x, _: "0" if x == 0 else f"{x:+g}".replace("-", "−"))
        )
        ax.set_axisbelow(True)
        ax.tick_params(axis="both", length=0, pad=8, labelsize=10, colors=SECONDARY)
        ax.spines[:].set_visible(False)
        ax.grid(axis="x", color="#dce5e8", lw=0.8)
        ax.axvline(0, color="#82909a", lw=1.2)
    fig.text(
        0.034, 0.783, "Same voxels, different test images", fontsize=13, weight="bold", color=INK
    )
    fig.text(
        0.531,
        0.783,
        "Common image, all 12 evaluation visits",
        fontsize=13,
        weight="bold",
        color=INK,
    )
    fig.add_artist(
        plt.Line2D([0.503, 0.503], [0.203, 0.805], transform=fig.transFigure, color="#dce5e8", lw=1)
    )
    left.set_ylim(0, 2)
    left.set_yticks([])
    for y, metric, label in (
        (1.28, "matched_reference_rank", "Each method’s own reference image"),
        (0.28, "matched_mean_rank", "Same second-echo mean image"),
    ):
        values = points(tests[metric])
        color = TEAL if values[1] > 0 else ORANGE
        left.text(
            -2.40,
            y + 0.51,
            label,
            color=INK,
            fontsize=11,
            weight="bold",
            bbox=dict(fc="white", ec="none", pad=1.0),
        )
        interval(left, y, values, color, 2, 6)
    right.set_ylim(3.6, -0.6)
    right.set_yticks(range(4), [row["participant"] for row in people[:-1]])
    pooled = points(people[-1])[1]
    right.axvline(pooled, ls=(0, (3, 3)), lw=1, color=TEAL, alpha=0.70)
    right.text(
        pooled,
        -0.72,
        f"Median {pooled:+.2f}",
        fontsize=10,
        color=TEAL,
        weight="bold",
        ha="center",
        va="bottom",
    )
    for y, row in enumerate(people[:-1]):
        if (int(row["visits"]), int(row["observations"])) != (3, 14):
            raise ValueError("Expected three visits per participant")
        # With exactly three visits these summaries recover all three visit medians.
        vals = points(row)
        right.plot([vals[0], vals[2]], [y, y], lw=1.6, color="#84b8b4", zorder=2)
        # Separate nearly coincident visits vertically, preserving every x value.
        levels = [y] * 3
        for i in (0, 1):
            if vals[i + 1] - vals[i] < 0.04:
                levels[i : i + 2] = [y - 0.105, y + 0.105]
        right.scatter(vals, levels, s=52, color=TEAL, edgecolors="white", lw=0.9, zorder=3)
    fig.text(
        0.034,
        0.189,
        "Dots show group medians. Lines span the four people.",
        fontsize=9.8,
        color=SECONDARY,
    )
    fig.text(
        0.531,
        0.189,
        "Each dot shows one visit median. Each row is one person.",
        fontsize=9.8,
        color=SECONDARY,
    )
    finish(
        fig,
        "boundary",
        "Positive values favor the corrected run average. All 12 visit medians were positive on the common image.",
        "Left uses voxels shared by all reference images and means. Right uses voxels shared by all six means. Axes differ.",
    )


def boldref(table):
    """Compare the four run-level references against the mean-field baseline."""
    with (ROOT / "anatomy.tsv").open() as f:
        anatomy = {
            row["comparison"]: row
            for row in csv.DictReader(f, delimiter="\t")
            if row["metric"] == "boundary_rank"
        }
    fig = canvas(
        "First, early and mean fieldmaps gave similar scores",
        "All changes are relative to a single-band reference scan corrected with the run’s mean field.",
    )
    labels = [
        ("B-A", "First retained field", "Correct the separate scan", TEAL),
        ("C-A", "Early low-motion fields", "Correct the separate scan", TEAL),
        ("D-A", "Corrected BOLD average", "Use the run itself as reference", ORANGE),
    ]
    for i, (_, label, detail, _) in enumerate(labels):
        fig.text(0.033, 0.625 - 0.17 * i, label, weight="bold", fontsize=12.5, color=INK)
        fig.text(0.033, 0.576 - 0.17 * i, detail, fontsize=10.6, color=SECONDARY)
    for i, (left, heading, units, ticks, limits) in enumerate(
        [
            (
                0.353,
                "Gray–white boundary score",
                "Change in percentile points",
                [0, 0.25, 0.5, 0.75, 1],
                (-0.15, 1.05),
            ),
            (
                0.688,
                "Similarity across visits",
                "Change in mean image correlation",
                [0, 0.0004, 0.0008, 0.0012],
                (-0.0002, 0.0013),
            ),
        ]
    ):
        ax = fig.add_axes([left, 0.204, 0.272, 0.51])
        ax.set_xlim(limits)
        ax.set_ylim(2.5, -0.5)
        ax.set_yticks([])
        ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: "0" if x == 0 else f"{x:+g}"))
        ax.tick_params(axis="x", labelsize=10, length=0, pad=6, colors=SECONDARY)
        ax.spines[:].set_visible(False)
        ax.grid(axis="x", linewidth=0.7, color="#dce5e8")
        ax.axvline(0, color="#8499a4", lw=1.15)
        for line in (0.5, 1.5):
            ax.axhline(line, color="#e4ebed", lw=0.75)
        fig.text(left + 0.136, 0.79, heading, ha="center", fontsize=12, color=INK, weight="bold")
        fig.text(left + 0.136, 0.747, units, ha="center", fontsize=10.1, color=SECONDARY)
        for j, (key, _, _, color) in enumerate(labels):
            if i == 0:
                r = anatomy[key]
                if (r["people"], r["visits"], r["observations"], r["expected"]) != (
                    "4",
                    "12",
                    "56",
                    "56",
                ):
                    raise ValueError("Check boundary coverage for " + key)
                values = tuple(100 * float(r[c]) for c in ("minimum", "median", "maximum"))
            else:
                values = table["registration", "mean", "mean", key]
            interval(
                ax,
                j + 0.11,
                values,
                color,
                5 if i else 3,
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.3},
            )
    finish(
        fig,
        "boldref",
        "Dots show median paired changes. Lines span the four participant medians. Higher scores favor the option shown.",
        "56 evaluation runs across 12 visits. All options used framewise distortion correction and direct registration to anatomy.",
    )


def main():
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "pdf.fonttype": 42, "axes.unicode_minus": True}
    )
    table = read_table()
    boldref(table)
    boundaries()
    fig = canvas(
        "How much did registration change repeatability?",
        "Four participants  ·  Three evaluation visits each  ·  Positive values favor the change shown",
    )
    labels = [
        ("D-A", "Use the corrected run average", "Compared with the separate scan"),
        ("B-A", "Use the first usable field", "Compared with the mean field"),
        ("E-A", "Add a participant template", "Using the separate scan"),
        ("F-D", "Add a participant template", "Using the corrected run average"),
    ]
    for i, (_, title, description) in enumerate(labels):
        fig.text(0.033, 0.667 - i * 0.135, title, fontsize=11.2, weight="bold", color=INK)
        fig.text(0.033, 0.623 - i * 0.135, description, fontsize=10.1, color=SECONDARY)
    for left, measure, model, heading, extent in [
        (0.368, "mean", "mean", "Mean image · 56 pairs", 0.001),
        (0.696, "cope14", "primary", "Shared Reward · 24 pairs", 0.01),
    ]:
        ax = axis(
            fig,
            left,
            0.265,
            heading,
            (-0.78 * extent, 1.57 * extent),
            [-0.5 * extent, 0, 0.5 * extent, extent],
        )
        ax.xaxis.set_major_formatter(
            FuncFormatter(lambda x, _: "0" if x == 0 else f"{x:+.4f}".replace("-", "−"))
        )
        for i, (contrast, _, _) in enumerate(labels):
            interval(ax, i + 0.1, table["registration", model, measure, contrast], TEAL, 5)
    finish(
        fig,
        "registration",
        "Dots show the median change in cross-visit spatial correlation. Lines span the four participant medians.",
        "Axes differ by a factor of ten. Shared Reward compares the reward–punishment effect for a stranger versus a computer.",
    )

    fig = canvas(
        "Adding aCompCor had different effects across tasks",
        "Change in cross-visit spatial correlation after adding six component time courses to each task model",
    )
    ax = axis(fig, 0.347, 0.612, "", (-0.159, 0.178), [-0.15, -0.10, -0.05, 0, 0.05, 0.10, 0.15])
    ax.xaxis.set_major_formatter(
        FuncFormatter(lambda x, _: "0" if x == 0 else f"{x:+.2f}".replace("-", "−"))
    )
    for i, (name, desc, measure) in enumerate(
        [
            ("Shared Reward", "Stranger versus computer", "cope14"),
            ("Shared Reward", "All partners", "cope11"),
            ("Monetary incentive delay", "Reward anticipation", "cope7"),
            ("Monetary incentive delay", "Feedback", "cope8"),
        ]
    ):
        fig.text(0.033, 0.677 - i * 0.135, name, fontsize=11.1, color=INK, weight="bold")
        fig.text(0.033, 0.637 - i * 0.135, desc, fontsize=10.3, color=SECONDARY)
        for j, (cond, color) in enumerate([("A", TEAL), ("D", ORANGE)]):
            interval(
                ax,
                i + (-0.135 if j == 0 else 0.135),
                table["nuisance", "added", measure, cond],
                color,
                4,
                6 if j == 0 else -6,
            )
    fig.text(0.349, 0.782, "●  Separate reference scan", fontsize=10.3, weight="bold", color=TEAL)
    fig.text(0.655, 0.782, "●  Corrected run average", fontsize=10.3, weight="bold", color=ORANGE)
    finish(
        fig,
        "components",
        "Dots show medians. Lines span the four participant medians. Positive changes indicate more repeatable task maps.",
        "Both tasks included all 24 matched run pairs across four participants and 12 evaluation visits.",
    )


if __name__ == "__main__":
    main()
