"""Pool only validated jobs from one study generation and write compact descriptive results."""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .config import ROOT, atomic, read, require, save
from .dataset import tsv
from .engine import acquire, verified_states
from .metrics import anatomy_grid, displacement_mm, finite_corr


METRICS = [
    "boundary_rank",
    "dice",
    "coverage",
    "tsnr",
    "signal_sd",
    "roi_tsnr",
    "roi_coverage",
    "roi_signal_ratio",
    "temporal_coverage",
    "fd_dvars_r",
]
KEY = ["participant", "session", "task", "run"]
META = [*KEY, "heldout", "template_membership", "condition", "series", "motion_key"]
MOTION = ["mean_fd", "median_fd", "max_fd", "frac_fd_gt_0p5", "frac_fd_gt_1", "transitions"]
PAIR = [
    "participant",
    "condition",
    "left",
    "right",
    "scope",
    "heldout",
    "all_runs_template",
    "task",
    "r",
    "mean_fd",
    "motion_key",
]
DELTA = [
    "participant",
    "contrast",
    "series",
    "unit",
    "observation",
    "heldout",
    "all_runs_template",
    "metric",
    "difference",
    "mean_fd",
]


def runkey(row):
    return f"sub-{row['participant']}_ses-{row['session']}_task-{row['task']}_run-{row['run']}"


def paired(rows, motion, contrasts):
    grouped = {(r["condition"], runkey(r), r["series"]): r for r in rows}
    result = []
    for contrast in contrasts:
        to, origin = contrast.split("-")
        for (condition, k, series), a in grouped.items():
            if condition != origin or (to, k, series) not in grouped:
                continue
            b = grouped[to, k, series]
            if a["motion_key"] != b["motion_key"] or a.get("frame_key") != b.get("frame_key"):
                continue
            for m in METRICS:
                if a.get(m) is not None and b.get(m) is not None:
                    result.append(
                        {
                            "participant": a["participant"],
                            "contrast": contrast,
                            "series": series,
                            "unit": "run",
                            "observation": k,
                            "heldout": a["heldout"] and b["heldout"],
                            "all_runs_template": any(
                                x.get("template_membership") == "all-runs descriptive" for x in (a, b)
                            ),
                            "metric": m,
                            "difference": b[m] - a[m],
                            "mean_fd": motion[(k, a["motion_key"])]["mean_fd"],
                        }
                    )
    return result


def spatial_pairs(by_cond, brain, motion):
    result = []
    for condition, items in by_cond.items():
        for (left, a), (right, b) in itertools.combinations(sorted(items.items()), 2):
            x, y = a["row"], b["row"]
            if x["participant"] != y["participant"] or x["task"] != y["task"]:
                continue
            across = x["session"] != y["session"]
            if across and (x["run"] != y["run"] or x["evaluation_session"] == y["evaluation_session"]):
                continue
            require(
                a["ref"].shape == b["ref"].shape and np.allclose(a["affine"], b["affine"], atol=1e-5),
                "Run-pair QC grids disagree",
            )
            m = brain[x["participant"]]
            ar = np.where(a["mask"], a["ref"], 0)[m]
            br = np.where(b["mask"], b["ref"], 0)[m]
            result.append(
                dict(
                    participant=x["participant"],
                    condition=condition,
                    left=left,
                    right=right,
                    scope="cross-session" if across else "within-session",
                    heldout=x["heldout"] or y["heldout"],
                    all_runs_template=x["template_membership"] == "all-runs descriptive",
                    task=x["task"],
                    r=finite_corr(ar, br),
                    motion_key=x["motion_key"] + "-" + y["motion_key"],
                    mean_fd=np.mean(
                        [
                            motion[left, x["motion_key"]]["mean_fd"],
                            motion[right, y["motion_key"]]["mean_fd"],
                        ]
                    ),
                )
            )
    return result


def plot2(delta, contrasts, dest):
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    colors = plt.get_cmap("tab10")
    definitions = [
        ("boundary_rank", "reference", "Boundary alignment Δ (rank units)"),
        ("pearson_cross-session", "reference", "Held-out cross-session Δ Pearson r"),
        ("boundary_rank", "reference", "Held-out boundary Δ by motion"),
        ("tsnr", "echo2", "Echo 2 Δ temporal SNR"),
    ]
    for index, (ax, (metric, series, title)) in enumerate(zip(axes.flat, definitions)):
        ax.axhline(0, color="0.6", lw=0.8)
        labels, plotted = [], False
        for i, contrast in enumerate(contrasts):
            data = [
                d
                for d in delta
                if d["contrast"] == contrast
                and d["metric"] == metric
                and d["series"] == series
                and d["heldout"]
            ]
            labels.append(f"{contrast}\nn={len(data)}")
            if not data:
                continue
            plotted = True
            ys = np.asarray([d["difference"] for d in data])
            if index == 2:
                ax.scatter(
                    [d["mean_fd"] for d in data], ys, color=colors(i), s=26, label=contrast, alpha=0.8
                )
            else:
                ax.scatter(i + np.linspace(-0.12, 0.12, len(ys)), ys, s=24, alpha=0.75, color=colors(i))
                ax.plot([i - 0.22, i + 0.22], [np.median(ys)] * 2, color="black", lw=1.7)
        if index == 2:
            ax.set_xlabel("Invariant mean FD (mm)")
            if plotted:
                ax.legend(fontsize=7, ncol=3)
        else:
            ax.set_xticks(range(len(contrasts)), labels, fontsize=8)
        if not plotted:
            ax.text(
                0.5,
                0.55,
                "Awaiting matched observations",
                ha="center",
                transform=ax.transAxes,
                color="0.35",
            )
        ax.set_title(title, fontsize=12)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Paired differences on prespecified held-out runs", fontsize=15)
    save_figure(fig, dest, ["png", "pdf"])
    plt.close(fig)


def save_figure(fig, dest, formats):
    import io

    for fmt in formats:
        out = io.BytesIO()
        metadata = {"CreationDate": None, "ModDate": None} if fmt == "pdf" else None
        fig.savefig(out, format=fmt, dpi=150, bbox_inches="tight", metadata=metadata)
        atomic(dest.with_suffix("." + fmt), out.getvalue())


def plot1(by_cond, p, motions, brain, boundary, dest, conditions):
    # Choose high/low held-out motion from the invariant measurements, before inspecting images.
    held = {
        k: v["mean_fd"]
        for (k, _), v in motions.items()
        if v["participant"] == p["subject"] and v["heldout"]
    }
    if not held:
        return
    ordered = sorted(held, key=lambda k: (held[k], k))
    examples = list(dict.fromkeys([ordered[0], ordered[-1]]))
    available = [
        i
        for i in conditions
        if any(k in by_cond[i] and by_cond[i][k]["row"]["heldout"] for k in examples)
    ]
    if not available:
        return
    z = int(np.quantile(np.nonzero(brain)[2], 0.35))
    xy = np.where(brain[:, :, z])
    crop = (slice(min(xy[0]), max(xy[0]) + 1), slice(min(xy[1]), max(xy[1]) + 1))
    fig, axes = plt.subplots(
        len(examples),
        len(available),
        squeeze=False,
        figsize=(2.25 * len(available), 2.6 * len(examples)),
        layout="constrained",
    )
    for row, k in enumerate(examples):
        same = [
            v[k]["ref"][brain & v[k]["mask"]] for i, v in by_cond.items() if i in available and k in v
        ]
        if not same:
            for ax in axes[row]:
                ax.set_axis_off()
            continue
        low, high = np.percentile(np.concatenate(same), [2, 98])
        edge = boundary[:, :, z][crop].T
        for col, i in enumerate(available):
            ax = axes[row, col]
            if k in by_cond[i]:
                image = np.where(brain, by_cond[i][k]["ref"], 0)
                ax.imshow(image[:, :, z][crop].T, origin="lower", cmap="gray", vmin=low, vmax=high)
                if edge.any():
                    ax.contour(edge, levels=[0.5], colors=["#f5a63c"], linewidths=0.38)
            ax.set_title(f"{i}   FD {held[k]:.2f} mm", fontsize=9)
            ax.set_xlabel(k.replace("sub-" + p["subject"] + "_", ""), fontsize=7)
            ax.set_xticks([])
            ax.set_yticks([])
    fig.suptitle("Held-out run references with T1w gray–white boundary contours", fontsize=12)
    save_figure(fig, dest, ["png", "pdf"])
    plt.close(fig)


def summarize(exp, root=ROOT):
    base, c = exp.base, exp.c
    with acquire(root / ".nosc/report.lock"):
        states = verified_states(base, exp.jobs, exp.token)
        count = render(root, base, c, states)
        save(root / ".nosc/current-summary.json", {"token": exp.token})
        return count


def render(root, base, c, states):
    rows, motion, by_cond, brains, boundaries = [], {}, defaultdict(dict), {}, {}
    jobs = []
    for name, v in states.items():
        jobs.append(
            dict(
                job=name,
                status=v["status"],
                wall_seconds=v.get("seconds", ""),
                max_child_rss_kib=v.get("max_child_rss_kib", ""),
                hmc_cache_hits=v.get("product", {}).get("cache_hits", {}).get("hmc", ""),
                field_cache_hits=v.get("product", {}).get("cache_hits", {}).get("field", ""),
                recomputed_after_cache_failure=v.get("product", {}).get("cache_recomputed", ""),
                unavailable_echo2_runs=len(v.get("product", {}).get("echo2_unavailable", {})),
                verified_file_mib=round(sum(x[0] for x in v.get("files", {}).values()) / 2**20, 1),
            )
        )
        if v["status"] != "completed":
            continue
        product = v["product"]
        if "qc" not in product:
            continue
        folder = Path(product["qc"])
        packet = read(folder / "metrics.json")
        rows.extend(packet["rows"])
        for r in packet["motion"]:
            motion.setdefault((runkey(r), r["motion_key"]), r)
        for r in packet["rows"]:
            if r["series"] != "reference":
                continue
            sub, k = r["participant"], runkey(r)
            if sub not in brains:
                _, brains[sub], boundaries[sub], _ = anatomy_grid(
                    states[sub + ".anatomy"]["product"]["anatomy"]
                )
            with np.load(folder / (k + ".npz")) as arrays:
                by_cond[r["condition"]][k] = {**{n: arrays[n] for n in arrays.files}, "row": r}
    # Visit states in the frozen graph order. A anchors the estimates when available.
    canonical = {}
    for item in motion.values():
        canonical.setdefault(runkey(item), item)
    motion = {(k, item["motion_key"]): item for k, item in canonical.items()}
    eligible = [r for r in rows if (runkey(r), r["motion_key"]) in motion]
    for condition, items in list(by_cond.items()):
        by_cond[condition] = {k: v for k, v in items.items() if (k, v["row"]["motion_key"]) in motion}
    pairs = spatial_pairs(by_cond, brains, motion)
    delta = paired(eligible, motion, c["contrasts"])
    pair_map = {(p["condition"], p["left"], p["right"]): p for p in pairs}
    for contrast in c["contrasts"]:
        to, origin = contrast.split("-")
        for (i, left, right), a in pair_map.items():
            b = pair_map.get((to, left, right))
            if (
                i == origin
                and b
                and a["motion_key"] == b["motion_key"]
                and a["r"] is not None
                and b["r"] is not None
            ):
                delta.append(
                    dict(
                        participant=a["participant"],
                        contrast=contrast,
                        series="reference",
                        unit="pair",
                        observation=left + "|" + right,
                        heldout=a["heldout"] and b["heldout"],
                        all_runs_template=a["all_runs_template"] or b["all_runs_template"],
                        metric="pearson_" + a["scope"],
                        difference=b["r"] - a["r"],
                        mean_fd=a["mean_fd"],
                    )
                )
        for k, a in by_cond[origin].items():
            b = by_cond[to].get(k)
            if b and a["row"]["motion_key"] == b["row"]["motion_key"]:
                sub = a["row"]["participant"]
                require(np.allclose(a["affine"], b["affine"], atol=1e-5), "QC grids disagree")
                delta.append(
                    dict(
                        participant=sub,
                        contrast=contrast,
                        series="reference",
                        unit="run",
                        observation=k,
                        heldout=a["row"]["heldout"] and b["row"]["heldout"],
                        all_runs_template=any(
                            v["row"]["template_membership"] == "all-runs descriptive" for v in (a, b)
                        ),
                        metric="transform_rms_mm",
                        difference=displacement_mm(a["pull"], b["pull"], brains[sub], a["affine"]),
                        mean_fd=motion[k, a["row"]["motion_key"]]["mean_fd"],
                    )
                )
    qc = root / "qc"
    atomic(qc / "metrics.tsv", tsv(rows, [*META, *METRICS, "n_frames", "frame_key"]))
    atomic(qc / "motion.tsv", tsv(canonical.values(), [*KEY, "heldout", "motion_key", *MOTION]))
    atomic(qc / "pairs.tsv", tsv(pairs, PAIR))
    atomic(qc / "contrasts.tsv", tsv(delta, DELTA))
    atomic(qc / "jobs.tsv", tsv(jobs, list(jobs[0])))
    if delta:
        plot2(delta, c["contrasts"], root / "figures/figure2")
    elif (root / "figures/figure2.png").exists():
        # Replace any old-study plot with the current pending state.
        plot2([], c["contrasts"], root / "figures/figure2")
    for p in c["participants"]:
        if p["subject"] in brains:
            plot1(
                by_cond,
                p,
                motion,
                brains[p["subject"]],
                boundaries[p["subject"]],
                base / ("figure1-sub-" + p["subject"]),
                [i["id"] for i in c["conditions"]],
            )
    if c.get("registration", "freesurfer-bbr") == "fsl-bbr":
        registration_method = (
            "All conditions use FSL FLIRT boundary-based registration to a shared anatomical reference. "
            "Boundary QC uses gray–white contacts in the common T1w tissue segmentation. "
            "Regional orbitofrontal and ventral temporal QC is deferred because this pilot omits cortical parcellation. "
        )
    else:
        registration_method = (
            "All conditions use FreeSurfer bbregister and one cortical reconstruction per participant. "
        )
    text = [
        "# Night Owls precision imaging",
        "",
        "## Methods",
        "",
        "The prespecified experiment compares dynamic MEDIC reference construction and run-level versus subject-level BOLD registration "
        "in fMRIPrep 26.0.0rc1 using the prespecified subset of OpenNeuro ds006707 v1.1.3. "
        + registration_method
        + "The selected anatomical sessions are "
        + ", ".join(
            "sub-" + p["subject"] + " (" + ", ".join(p["anatomical_sessions"]) + ")"
            for p in c["participants"]
        )
        + ". "
        "The prespecified evaluation session supplies the held-out runs. The workflow verifies both template membership lists "
        "and maps each individual run reference to a common 3 mm T1w-aligned grid. Held-out estimates require exclusion of evaluation intensities from fitting. The release checks voxel sizes across all runs when choosing the template resolution. "
        "G contrasts the legacy static workflow with the complete dynamic workflow.",
        "",
        "## Results for the abstract",
        "",
    ]
    subjects = {r["participant"] for r in rows}
    sessions = {(r["participant"], r["session"]) for r in rows}
    text.append(
        f"Validated QC covers {len(subjects)} participant(s), {len(sessions)} session(s) and "
        f"{len({runkey(r) for r in rows})} unique run(s)."
    )
    if not delta:
        text.append("Paired estimates are pending.")
    text.extend(
        [
            "",
            "Held-out observations with matched acquisition and motion identities contributed the following estimates. "
            "Positive boundary-rank and correlation differences indicate higher spatial correspondence.",
            "",
            "|Contrast|Measure|Matched n|Median difference|Range|",
            "|---|---|---:|---:|---|",
        ]
    )
    for comparison in c["contrasts"]:
        for m in (
            "boundary_rank",
            "pearson_cross-session",
            "dice",
            "coverage",
            "transform_rms_mm",
            "tsnr",
        ):
            ds = [
                d["difference"]
                for d in delta
                if d["contrast"] == comparison
                and d["metric"] == m
                and d["heldout"]
                and (m != "tsnr" or d["series"] == "echo2")
            ]
            stat = f"{np.median(ds):.4g}|{min(ds):.4g} to {max(ds):.4g}" if ds else "pending|—"
            text.append(f"|{comparison}|{m}|{len(ds)}|{stat}|")
    for p in c["participants"]:
        result = states.get(p["subject"] + ".anatomy", {}).get("product", {})
        if result.get("n_t1w") == 1:
            text.extend(["", "Single usable T1w fallback for sub-" + p["subject"] + "."])
    vals = [
        d["difference"]
        for d in delta
        if d["contrast"] == "D-A" and d["metric"] == "boundary_rank" and d["heldout"]
    ]
    if vals:
        text.extend(
            [
                "",
                f"Across {len(vals)} matched held-out runs, corrected-BOLD minus mean-field run-level "
                f"registration had a median boundary-rank difference of {np.median(vals):+.3f} "
                f"(range {min(vals):+.3f} to {max(vals):+.3f}).",
            ]
        )
    text.extend(
        [
            "",
            "## Availability and interpretation",
            "",
            ", ".join(f"{k} {v}" for k, v in sorted(Counter(x["status"] for x in jobs).items())) + ".",
            "Per-job states, matched observations, mask coverage, FD and temporal results are in the accompanying TSV files. "
            "Missing echoes or mismatched motion/frame identities do not enter those paired estimates. "
            "The pilot is descriptive. Interpolation, averaging, physiology and task signal can influence the outcomes. "
            "Transform displacement quantifies disagreement in millimetres. Ground-truth accuracy and population effects remain open.",
            "",
            "Figure 1 shows private brain-masked axial sections of the lowest- and highest-motion held-out runs, "
            "with common scaling by run and anatomical contours. Figure 2 shows paired held-out observations, "
            "median bars and matched counts. The third panel uses invariant mean FD. Echo 2 contributes the temporal panel.",
        ]
    )
    text.extend(
        [
            "",
            "## Condition coverage",
            "",
            "|Participant|Condition|Minimal|Spatial QC runs|Full|Echo 2 QC runs|",
            "|---|---|---|---:|---|---:|",
        ]
    )
    for p in c["participants"]:
        sub = p["subject"]
        for condition in c["conditions"]:
            i = condition["id"]
            group = [r for r in rows if r["participant"] == sub and r["condition"] == i]
            status = lambda stage: states.get(sub + "." + stage + "-" + i, {}).get(
                "status", "not scheduled"
            )
            text.append(
                f"|{sub}|{i}|{status('minimal')}|{sum(r['series']=='reference' for r in group)}|"
                f"{status('full')}|{sum(r['series']=='echo2' for r in group)}|"
            )
    descriptive = [d for d in delta if d["all_runs_template"]]
    fallback = sorted(
        {
            (r["participant"], r["condition"])
            for r in rows
            if r["template_membership"] == "all-runs descriptive"
        }
    )
    if fallback:
        text.extend(
            [
                "",
                "## Descriptive all-runs templates",
                "",
                "Both template membership artifacts include every processed run for "
                + ", ".join(f"sub-{s} condition {i}" for s, i in fallback)
                + ". These observations are reported separately from held-out estimates.",
                "",
                "|Contrast|Measure|Matched n|Median difference|Range|",
                "|---|---|---:|---:|---|",
            ]
        )
        for contrast in c["contrasts"]:
            for metric in ("boundary_rank", "pearson_cross-session"):
                values = [
                    d["difference"]
                    for d in descriptive
                    if d["contrast"] == contrast and d["metric"] == metric
                ]
                if values:
                    text.append(
                        f"|{contrast}|{metric}|{len(values)}|{np.median(values):.4g}|{min(values):.4g} to {max(values):.4g}|"
                    )
    atomic(qc / "report.md", "\n".join(text) + "\n")
    return len(delta)
