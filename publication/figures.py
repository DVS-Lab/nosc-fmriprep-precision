"""Recreate the two descriptive figures from the reviewed Linux2 aggregates."""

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
            if int(r["pairs"]) != (23 if r["measure"] in ("cope7", "cope8") else expected):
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


def interval(ax, y, values, color, decimals, dy=0):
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
    )


def finish(fig, name, foot, detail):
    fig.text(0.033, 0.084, foot, color=INK, fontsize=10.3)
    fig.text(0.033, 0.042, detail, color=SECONDARY, fontsize=9.4)
    for ext in ["pdf", "png"]:
        fig.savefig(
            ROOT / (name + "." + ext),
            dpi=320,
            facecolor="white",
            metadata={"Creator": "Night Owls analysis"},
        )
    plt.close(fig)


def main():
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "pdf.fonttype": 42, "axes.unicode_minus": True}
    )
    table = read_table()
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
        "Shared Reward included 24 of 24 matched run pairs. Monetary incentive delay included 23 of 24 pairs.",
    )


if __name__ == "__main__":
    main()
