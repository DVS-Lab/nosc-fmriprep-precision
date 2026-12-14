"""Paired effects. Combine directions within each run before balancing visits and people."""

from __future__ import annotations

import io
from statistics import mean

from analysis.validation.tables import aggregate, observe
from noscflow.config import atomic, require
from noscflow.dataset import tsv
from .experiment import BLOCKS, SIZES


def summarize(planned, results):
    require(
        len(planned) == len(set(planned)) and set(results) <= set(planned),
        "Unexpected or duplicate run",
    )
    raw, measurements = [], []
    for prefix in planned:
        record = results.get(prefix)
        by_key = {}
        if record is not None:
            for row in record["rows"]:
                key = (row["test"], row["frames"])
                require(
                    row["run"] == prefix
                    and key not in by_key
                    and {row["test"], row["train"]} == set(BLOCKS),
                    "Duplicate or incorrectly paired direction",
                )
                by_key[key] = row
                raw.append(row)
            require(
                set(by_key) == {(side, n) for side in BLOCKS for n in SIZES},
                "Incomplete matched run",
            )

        def paired(n, field, subtract_first=False):
            if not by_key:
                return None
            return mean(
                by_key[side, n][field] - (by_key[side, 1][field] if subtract_first else 0)
                for side in BLOCKS
            )

        def add(metric, comparison, value):
            observe(
                measurements,
                prefix,
                "split",
                "echo2",
                "mean",
                "brain" if metric == "mm" else "boundary",
                metric,
                comparison,
                value,
                reason="missing matched run",
            )

        add("percentile", "SBRef", paired(1, "sbref"))
        add("points", "full_D_minus_sbref", paired(1, "full_D_minus_sbref"))
        add("fraction", "boundary_coverage", paired(1, "boundary_fraction"))
        for n in SIZES:
            for effect in ("disjoint_minus_sbref", "overlap_minus_disjoint"):
                add("points", f"{effect}_{n}", paired(n, effect))
            add("mm", f"split_rms_{n}", paired(n, "split_rms_mm"))
            if n > 1:
                add("points", f"disjoint_{n}_minus_1", paired(n, "disjoint", True))
                add("mm", f"rms_{n}_minus_1", paired(n, "split_rms_mm", True))

    visits, summary = aggregate(measurements)
    return dict(directions=raw, runs=measurements, visits=visits, summary=summary)


def figure(path, summary):
    from matplotlib.figure import Figure

    people = sorted({r["participant"] for r in summary if r["participant"] != "pooled"})
    values = {(r["participant"], r["comparison"]): r["median"] for r in summary}
    fig = Figure(figsize=(10.8, 3.8), dpi=200, facecolor="white")
    panels = [
        ("disjoint_minus_sbref", "Held-out vs SBRef", "Boundary score difference (points)"),
        ("overlap_minus_disjoint", "Same vs opposite block", "Boundary score difference (points)"),
        ("split_rms", "Early vs late registration", "RMS displacement (mm)"),
    ]
    for i, (key, title, unit) in enumerate(panels):
        ax = fig.add_subplot(1, 3, i + 1)
        if i != 2:
            ax.axhline(0, color="#758394", lw=0.8, ls="--")
        for person, color in zip(
            people + ["pooled"], ("#178573", "#447bbb", "#c16a25", "#9067af", "#182834")
        ):
            pooled = person == "pooled"
            ax.plot(
                range(len(SIZES)),
                [values[person, f"{key}_{n}"] for n in SIZES],
                color=color,
                label="Median" if pooled else person,
                lw=2.3 if pooled else 1,
                marker="o",
                ms=4 if pooled else 3,
                alpha=1 if pooled else 0.75,
            )
        ax.set_xticks(range(len(SIZES)), labels=SIZES)
        ax.set_title("ABC"[i] + "   " + title, loc="left", fontsize=10, fontweight="bold", pad=12)
        ax.set_ylabel(unit, fontsize=9)
        ax.set_xlabel("Volumes in reference", fontsize=9)
        ax.tick_params(labelsize=8)
        ax.spines[["right", "top"]].set_visible(False)
        if i == 0:
            fig.legend(
                *ax.get_legend_handles_labels(),
                loc="lower center",
                ncol=5,
                frameon=False,
                fontsize=9,
            )
    fig.subplots_adjust(wspace=0.42, left=0.07, right=0.98, bottom=0.26, top=0.85)
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    atomic(path, buf.getvalue())


def write(folder, planned, results, final=False):
    tables = summarize(planned, results)
    for name, rows in tables.items():
        if rows:
            atomic(folder / (name + ".tsv"), tsv(rows, list(rows[0])))
    complete = final and len(results) == len(planned)
    lines = [
        "# Split-run reference experiment",
        "",
        f"{'Verified' if complete else 'Preliminary'} · {len(results)}/{len(planned)} matched runs. "
        "The two block directions count once per run. We take medians within visits, then within participants, then across participants.",
        "",
    ]
    if complete:
        figure(folder / "split.png", tables["summary"])
        pooled = {r["comparison"]: r for r in tables["summary"] if r["participant"] == "pooled"}

        def cell(key):
            row = pooled[key]
            return f"{row['median']:+.3f} ({row['minimum']:+.3f} to {row['maximum']:+.3f})"

        lines += [
            "Each cell gives the median and range across participants. A positive difference in boundary points means stronger echo-2 edges at the anatomical gray–white boundary. Smaller displacement means the two registrations agree more closely.",
            "",
            "|Volumes|Opposite block − SBRef (points)|Same − opposite block (points)|Early vs late RMS (mm)|",
            "|---:|---:|---:|---:|",
        ]
        for n in SIZES:
            lines.append(
                f"|{n}|{cell(f'disjoint_minus_sbref_{n}')}|{cell(f'overlap_minus_disjoint_{n}')}|{cell(f'split_rms_{n}')}|"
            )
        lines += [
            "",
            f"Paired 100 minus 1 on the opposite block was {cell('disjoint_100_minus_1')} points. The corresponding change in transform disagreement was {cell('rms_100_minus_1')} mm.",
            "",
            f"The original whole-run corrected registration minus SBRef on these test blocks was {cell('full_D_minus_sbref')} points. It shares time points with both blocks.",
            "",
            f"Lowest run-level fraction of the anatomical boundary retained was {min(r['boundary_fraction'] for r in tables['directions']):.1%}.",
            "",
            "![Individual and median block comparisons](split.png)",
        ]
    else:
        lines.append(
            "Waiting for complete paired coverage and final source verification. Partial tables are for QC only."
        )
    lines += [
        "",
        "These exploratory measures assess alignment and agreement. They cannot establish anatomical accuracy or isolate signal-to-noise ratio. Block timing, motion and field estimation, possible slice timing interpolation, and the anatomical target are shared or confounded. See docs/split-reference.md.",
    ]
    atomic(folder / "report.md", "\n".join(lines) + "\n")
