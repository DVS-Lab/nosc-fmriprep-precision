"""Make a displacement-only split-run figure from one frozen summary.tsv or mm extract."""

import argparse
import csv
from hashlib import sha256
import json
from math import isclose, isfinite
from pathlib import Path
from statistics import median

SIZES = (1, 5, 10, 20, 50, 100)
KEYS = tuple(f"split_rms_{n}" for n in SIZES)
CHANGE = "rms_100_minus_1"


def load_summary(source):
    """Use the existing visit-balanced estimates, preserving the paired change separately."""
    path = source / "summary.tsv" if source.is_dir() else source
    raw = path.read_bytes()
    lines = raw.decode("utf-8-sig").splitlines()
    final = False
    if lines and lines[0].strip() in {"Interim", "Verified"}:
        # Read-only export of fields 6, 7, 9, 10, 11 and 12 of the mm rows.
        final = lines[0].strip() == "Verified"
        rows = [line.split() for line in lines[1:] if line.strip()]
    else:
        receipt = path.with_name("verified.json")
        if receipt.exists():
            info = json.loads(receipt.read_text())
            if info["outputs"]["summary.tsv"] != sha256(raw).hexdigest() or info["runs"] != 56:
                raise ValueError("This summary does not match the final 56-run verification.")
            final = True
        rows = [
            [
                r[k]
                for k in (
                    "comparison",
                    "participant",
                    "visits",
                    "observations",
                    "expected",
                    "median",
                )
            ]
            for r in csv.DictReader(lines, delimiter="\t")
            if r["analysis"] == "split"
            and r["region"] == "brain"
            and r["metric"] == "mm"
            and r["comparison"] in (*KEYS, CHANGE)
        ]
    values, counts = {}, {}
    for key, sub, visits, runs, expected, value in rows:
        if key not in (*KEYS, CHANGE):
            continue
        tally = int(visits), int(runs), int(expected)
        if counts.setdefault(sub, tally) != tally or key in values.setdefault(sub, {}):
            raise ValueError("Unequal or duplicate coverage across reference sizes.")
        if not 0 < tally[0] <= tally[1] <= tally[2]:
            raise ValueError("Await measured runs from every participant.")
        val = float(value)
        if not isfinite(val) or (key != CHANGE and val < 0):
            raise ValueError("Invalid displacement.")
        values[sub][key] = val
    people = sorted(set(values) - {"pooled"})
    if (
        len(people) != 4
        or "pooled" not in values
        or any(set(row) != {*KEYS, CHANGE} for row in values.values())
    ):
        raise ValueError(
            "Expected all six sizes and the 100 minus 1 contrast for four people and pooled."
        )
    if any(counts[p][2] != 14 or counts[p][0] > 3 for p in people):
        raise ValueError("Unexpected participant coverage.")
    if tuple(map(sum, zip(*(counts[p] for p in people)))) != counts["pooled"]:
        raise ValueError("Totals do not match participant coverage.")
    if final and counts["pooled"] != (12, 56, 56):
        raise ValueError("Cannot label partial results as final.")
    for key in (*KEYS, CHANGE):
        if not isclose(median(values[p][key] for p in people), values["pooled"][key], abs_tol=1e-9):
            raise ValueError(f"Pooled value differs from the median of participants for {key}.")
    return people, values, counts, final


def render(data, folder):
    import matplotlib as mpl
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator, NullLocator, FormatStrFormatter

    people, values, counts, final = data
    visits, runs, total = counts["pooled"]
    name = "early-late-disagreement" + ("" if final else "-interim")
    folder.mkdir(exist_ok=True, parents=True)
    ink, secondary, line, accent = "#182B3D", "#43596C", "#8197A9", "#00675E"
    med = [values["pooled"][k] for k in KEYS]
    mpl.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "svg.hashsalt": name})
    fig = Figure(figsize=(7.6, 4.85), facecolor="white")
    fig.text(
        0.05, 0.919, "Early–late registration disagreement", weight="bold", fontsize=14.1, color=ink
    )
    detail = (
        f"4 participants   ·   {visits} visits   ·   {runs} runs"
        if final
        else (f"Interim   ·   {runs} of {total} runs   ·   {visits} visits   ·   4 participants")
    )
    fig.text(0.051, 0.858, detail, fontsize=10, color=secondary)
    ax = fig.add_axes([0.138, 0.165, 0.822, 0.63])
    ax.set_xscale("log")
    ax.set_xlim(0.80, 125)
    ax.set_xticks(SIZES, labels=[str(n) for n in SIZES])
    ax.xaxis.set_minor_locator(NullLocator())
    high = max(values[p][k] for p in people for k in KEYS)
    high = max(0.02, high, max(med) * 1.15)
    low = min(values[p][k] for p in people for k in KEYS)
    floor = max(0, int((low - 0.045 * high) / 0.05) * 0.05)
    ax.set_ylim(floor, high * 1.08)
    ax.yaxis.set_major_locator(MaxNLocator(7, steps=[1, 2, 2.5, 5, 10]))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_ylabel("RMS displacement (mm)", fontsize=10.7, color=ink, labelpad=8)
    ax.set_xlabel(
        "Volumes averaged per reference (log scale)", fontsize=10.7, color=ink, labelpad=7
    )
    ax.spines[["left", "right", "top"]].set_visible(False)
    ax.spines["bottom"].set_color("#8FA2AD")
    ax.tick_params(length=0, pad=6, colors=secondary, labelsize=9.5)
    ax.grid(axis="y", color="#DCE4E8", linewidth=0.75)
    for sub in people:
        ax.plot(
            SIZES,
            [values[sub][k] for k in KEYS],
            color=line,
            linewidth=1.25,
            marker="o",
            markersize=4,
            markeredgewidth=1,
            markerfacecolor="white",
            zorder=2,
        )
    ax.plot(
        SIZES,
        med,
        color=accent,
        linewidth=2.3,
        marker="o",
        markersize=7,
        markeredgewidth=0.95,
        markeredgecolor="white",
        zorder=4,
    )
    for x, y in zip(SIZES, med):
        cluster = [values[p][f"split_rms_{x}"] for p in people]
        label_y = max([y] + [v for v in cluster if y <= v <= y + 0.09 * (high - floor)])
        ax.annotate(
            f"{y:.3f}",
            (x, label_y),
            xytext=(0, 7.5),
            textcoords="offset points",
            va="bottom",
            ha="center",
            fontsize=9.4,
            color=accent,
            weight="bold",
            bbox={
                "boxstyle": "round,pad=.1",
                "facecolor": "white",
                "edgecolor": "none",
                "alpha": 0.93,
            },
        )
    fig.legend(
        handles=[
            Line2D(
                [], [], marker="o", color=accent, lw=2.6, ms=6, label="Median across participants"
            ),
            Line2D(
                [],
                [],
                marker="o",
                color=line,
                lw=1.25,
                ms=4.5,
                mfc="white",
                label="Individual participant",
            ),
        ],
        frameon=False,
        loc="upper right",
        bbox_to_anchor=(0.97, 0.959),
        fontsize=9.1,
        labelcolor=ink,
        handlelength=2.1,
        borderaxespad=0.1,
        labelspacing=0.6,
    )
    for ext in ("pdf", "png", "svg"):
        meta = {"Creator": "Night Owls"}
        if ext == "pdf":
            meta["CreationDate"] = None
        if ext == "svg":
            meta["Date"] = None
        fig.savefig(folder / f"{name}.{ext}", metadata=meta, dpi=350)
    with (folder / f"{name}.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "status",
                "volumes_per_reference",
                "matched_runs",
                "planned_runs",
                "visits",
                "median_mm",
                *[f"participant_{i}_mm" for i in range(1, 5)],
            ]
        )
        for n, k in zip(SIZES, KEYS):
            w.writerow(
                [
                    "Final" if final else "Interim",
                    n,
                    runs,
                    total,
                    visits,
                    values["pooled"][k],
                    *[values[p][k] for p in people],
                ]
            )
    print(detail)
    print("Volumes per reference", *SIZES)
    print("Median RMS (mm)", *[f"{v:.5f}" for v in med])
    print(f"Median paired change (100 minus 1) {values['pooled'][CHANGE]:+.5f} mm")
    print(folder / f"{name}.pdf")
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "source", type=Path, help="Split-run results directory, summary.tsv, or compact mm extract"
    )
    parser.add_argument("output", type=Path, help="Separate destination for the figure and data")
    args = parser.parse_args()
    render(load_summary(args.source), args.output)
