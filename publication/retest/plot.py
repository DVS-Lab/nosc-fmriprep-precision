"""Publication graphic of the archived multiecho results. No participant-level inputs."""

import csv
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import MultipleLocator, FormatStrFormatter

mpl.rcParams["svg.hashsalt"] = "night-owls-archive"
home = Path(__file__).resolve().parent
with (home / "summary.tsv").open() as f:
    rows = {
        int(r["contrast"]): r
        for r in csv.DictReader(f, delimiter="\t")
        if r["model"] == "multiecho_fmriprep" and r["measure"] == "BRS"
    }
order = [7, 11, 14]
names = [
    "MID\nReward anticipation",
    "Shared Reward\nAcross partners",
    "Shared Reward\nPartner difference",
]
fig = Figure(figsize=(9.8, 3.9), dpi=200, facecolor="white")
ax, bx = fig.subplots(1, 2)
fig.subplots_adjust(top=0.78, left=0.18, right=0.97, bottom=0.27, wspace=0.25)
ink = "#19314A"
y = np.array([2, 1, 0])
for a, title in zip([ax, bx], ["A   Test–retest reliability", "B   Sources of variation"]):
    a.set_title(title, loc="left", fontsize=12, color=ink, fontweight="bold", pad=13)
    a.set_axisbelow(True)
    a.set_ylim(-0.47, 2.47)
    a.xaxis.grid(color="#DFE5E9", lw=0.7)
    a.set_yticks(y, labels=names if a is ax else [""] * 3)
    a.tick_params(axis="y", length=0, pad=9, labelsize=9, colors=ink)
    a.tick_params(axis="x", labelsize=8, colors=ink, length=2)
    for name in ["left", "right", "top"]:
        a.spines[name].set_visible(False)
    a.spines["bottom"].set_color("#8395A4")
for field, label, col, mark, dy in [
    ("mean_run_icc", "Run average", "#457EA9", "o", 0.18),
    ("both_runs", "Both runs", "#C96529", "s", 0),
    ("session_means", "Visit means", "#132F4A", "D", -0.18),
]:
    x = [float(rows[z][field]) for z in order]
    ax.scatter(x, y + dy, s=29, color=col, marker=mark, label=label, zorder=3)
    for v, h in zip(x, y + dy):
        ax.text(v + 0.018, h, f"{v:.2f}", fontsize=8, va="center", color=ink)
ax.set_xlim(0, 0.66)
ax.xaxis.set_major_locator(MultipleLocator(0.2))
ax.set_xlabel("Adjusted intraclass correlation", fontsize=9, color=ink)
left = np.zeros(3)
for field, label, col in [
    ("person_var", "Participant", "#215E83"),
    ("visit_var", "Visit", "#D98A46"),
    ("residual_var", "Residual", "#ADCAD6"),
]:
    width = np.array([float(rows[z][field]) * 1000 for z in order])
    bx.barh(y, width, left=left, height=0.48, color=col, label=label)
    left += width
bx.set_xlim(0, 2.1)
bx.xaxis.set_major_locator(MultipleLocator(0.5))
bx.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
bx.set_xlabel("Variance of signature scores (×10⁻³)", fontsize=9, color=ink)
for a in [ax, bx]:
    a.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.29),
        ncol=3,
        frameon=False,
        columnspacing=0.95,
        handlelength=1.1,
        handletextpad=0.35,
        fontsize=8,
        labelcolor=ink,
    )
fig.text(
    0.18,
    0.929,
    "Night Owls    /    Archived multiecho data    /    Brain Reward Signature",
    color="#4B6578",
    fontsize=10,
)
fig.savefig(home / "archive.png", dpi=210)
fig.savefig(home / "archive.svg", metadata={"Date": None})
vector = home / "archive.svg"
vector.write_text("\n".join(line.rstrip() for line in vector.read_text().splitlines()) + "\n")
