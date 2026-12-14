"""Read only the completed FEAT jobs. Never submit a new fit."""

from __future__ import annotations
import csv
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import traceback

import numpy as np

from analysis.fit_resources import result_id
from analysis.sharedreward import inputs as old
from analysis.sharedreward.runner import collect
from analysis.transfer import inputs, jobs
from analysis.validation import sources, legacy, diagnostics
from noscflow.config import read, require, save, atomic, checksum
from noscflow.engine import stamps
from noscflow.metrics import pull_chain
from . import assets, maps, stats


def corrected(ctx, base, run):
    data = inputs.resolve(ctx, run.prefix)
    states = diagnostics.native_fits(base, run.prefix, run.task, data)
    trans = {}
    for cond in stats.STRATEGIES:
        reg = inputs.registration(ctx, run.prefix, cond)
        trans[cond] = pull_chain(reg["chain"])
        # Revalidate the original common-image projection that checked HMC,
        # fieldmap, grid and signal provenance. The Z maps use the same pull.
        for model, state in zip(("primary", "sensitivity"), states):
            job = run.prefix + "." + model + "." + cond
            prior = jobs.stage(base, job, [jobs.dependency(state), reg, data], None, False)
            require(
                prior and prior["product"]["condition"] == cond,
                f"Missing verified projection {job}",
            )
    return (
        {
            name: ({c: state["product"] for c in trans}, state["token"])
            for name, state in zip(("motion_cosine", "plus_acompcor"), states)
        },
        trans,
        data["confounds"],
    )


def shared_source():
    root = sources.PROJECTS / "nosc-sharedreward" / ".nosc/sharedreward"
    base = Path(read(root / "launch.json")["base"]).resolve()
    require(base.parent == root.resolve(), "Unexpected Shared Reward checkout")
    sw = sources.check_analysis(base)
    source = old.snapshot(sources.COHORT)
    require(source[0] == old.RECOVERY, "G recovery is unavailable")
    tasks = [t for t in old.plan() if t["condition"] in "DG"]
    _, records, _ = collect(base, tasks, source, result_id(sw), set())
    index = {
        (str(r["participant"]), int(r["session"]), int(r["run"]), r["condition"]): r
        for r in records
    }
    require(len(index) == len(records), "Duplicate Shared Reward jobs")
    return index, source[1]


def legacy_fits(extra, run):
    index, states = extra
    _, reference = legacy.audit(states, run, "full")
    records = {k: index[run.sub, int(run.ses), run.number, k] for k in "DG"}
    require(
        records["D"]["frame_key"] == records["G"]["frame_key"],
        "Motion, events or frame selection differs",
    )
    return (
        {"workflow_comparison": (records, records["D"]["frame_key"])},
        {k: np.eye(4) for k in records},
        reference,
    )


def measure(output, run, atlas, target, fits, trans, fd, sample):
    xyz, valid, _ = target
    rows, coverage, audit = [], [], []
    for contrast in stats.CONTRASTS[run.task]:
        projected = {}
        cache = {}
        for model, (products, signal) in fits.items():
            for c, fit in products.items():
                key = fit[f"cope{contrast}"]
                if key not in cache:
                    cache[key] = maps.load(fit, contrast, audit)
                projected[model, c] = maps.project(cache[key], trans[c], xyz, valid)
        estimates, qc = maps.extract(projected, atlas)
        coverage.append(dict(run=run.prefix, contrast=contrast, **qc))
        for ((model, c), smoothing), values in estimates.items():
            rows.extend(
                assets.record(
                    run.prefix,
                    model + "_" + smoothing,
                    c,
                    contrast,
                    fd,
                    sample,
                    fits[model][1],
                    values,
                )
            )
    return rows, coverage, audit


def report(out, tables, group, missed):
    lines = [
        f"# {group} exploratory retest estimates",
        "",
        "Run ICC averages the available adjusted ICCs from two separate fits. Both runs reproduces the script’s stacked model. Session means uses complete pairs only. A dash marks an undefined script ICC. See models.tsv for boundary estimates and contributing runs.",
        "",
        "Measurements use the archived MRIQC average FD adjustment. No new task fits. The 5 mm sensitivity smooths Z maps after fitting. It cannot reproduce pre-fit AFNI smoothing.",
        "",
        f"Unmatched or excluded runs: {len(missed)}. See coverage.tsv and omissions.tsv.",
        "",
        "|Contrast|Measure|Strategy|Runs|Pairs|Run ICC|Both runs|Session means|Person variance|Visit variance|Residual variance|Paired SD|",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in tables["summary"]:
        if not r["model"].startswith(
            ("motion_cosine_native_fit", "workflow_comparison_native_fit")
        ) or r["measure"] not in ("NAcc", "BRS"):
            continue
        vals = [stats.LABELS[r["contrast"]], r["measure"], r["strategy"], r["runs"], r["visits"]]
        vals.extend(
            "—" if r[k] is None else f"{r[k]:.5g}"
            for k in (
                "mean_run_icc",
                "both_runs",
                "session_means",
                "person_var",
                "visit_var",
                "residual_var",
                "adjusted_within_session_sd",
            )
        )
        lines.append("|" + "|".join(map(str, vals)) + "|")
    lines.extend(
        [
            "",
            "Paired SD is the standard deviation of adjusted run differences divided by √2. Residual variation includes genuine run effects. Four participants limit inference. See agreement.tsv for participant estimates, differences.tsv for all pairwise changes, and summary.tsv for sensitivity analyses.",
        ]
    )
    if group == "DG":
        lines.extend(
            [
                "",
                "D versus G is a separate full-workflow comparison. Both fits used motion, drift, nonsteady indicators, six aCompCor terms and FD. Images and nuisance values may differ.",
            ]
        )
    atomic(out / "report.md", "\n".join(lines) + "\n")


def batch(folder, ctx, atlas, targets, fd, base, workers, extra=None):
    group = "DG" if extra is not None else "ABCDEF"
    out = folder / group
    out.mkdir()
    runs = [
        r
        for r in ctx.selected.values()
        if r.task in stats.CONTRASTS and (group != "DG" or r.task == "sharedreward")
    ]
    rows, coverage, audit, missed = [], [], [], []

    def single(run):
        if run.prefix not in fd:
            return "Absent from archived MRIQC"
        try:
            if extra is None:
                fits, trans, _ = corrected(ctx, base, run)
                source = "verified A-F"
            else:
                fits, trans, source = legacy_fits(extra, run)
            result = measure(
                out,
                run,
                atlas,
                targets[run.sub],
                fits,
                trans,
                fd[run.prefix],
                "MRIQC",
            )
            for record in result[1]:
                record["source"] = source
            return result
        except Exception as exc:
            atomic(out / (run.prefix + ".log"), traceback.format_exc())
            return f"{type(exc).__name__} {exc}"

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i, (run, result) in enumerate(zip(runs, pool.map(single, runs)), 1):
            if isinstance(result, str):
                missed.append(dict(run=run.prefix, reason=result))
                if len(missed) <= 4:
                    print("Omitted", run.prefix, result, flush=True)
            else:
                rows.extend(result[0])
                coverage.extend(result[1])
                audit.extend(result[2])
            if i % 10 == 0 or i == len(runs):
                print(f"{group} inspected {i}/{len(runs)}, omitted {len(missed)}", flush=True)
    stats.write(out, "omissions", missed)
    stats.write(out, "coverage", coverage)
    stats.write(out, "auxiliary-z", audit)
    stats.write(out, "observations", rows)
    require(rows, "No complete sets of task maps. See omissions.tsv")
    missing = [r for r in missed if r["reason"] != "Absent from archived MRIQC"]
    if missing:
        print(
            f"{group} partial paired coverage. Inspect omissions.tsv before interpretation.",
            flush=True,
        )
    require({r["participant"] for r in rows} == {101, 103, 104, 105}, "Missing participant")
    require(
        {r["contrast"] for r in rows} == ({11, 14} if extra else {7, 11, 14}), "Missing contrast"
    )
    tables = stats.analyze(rows, out, group)
    report(out, tables, group, missed)
    save(
        out / "receipt.json",
        dict(
            eligible=len(runs),
            omissions=missed,
            paired=len(runs) - len(missed),
            complete_on_mriqc=not missing,
            tables={p.name: checksum(p) for p in sorted(out.glob("*.tsv"))},
        ),
    )
    print(f"Results {out}/report.md", flush=True)


def run(folder, workers):
    print("Reading verified native runs and anatomical receipts", flush=True)
    ctx = sources.context()
    base = sources.l1_base()
    fd, _ = assets.motion()
    atlas = maps.atlas()
    root = Path(os.getenv("FSLDIR", "/usr/local/fsl"))
    os.environ.update(FSLDIR=str(root), FSLOUTPUTTYPE="NIFTI_GZ")
    standard = root / "data/standard/MNI152_T1_2mm_brain.nii.gz"
    targets = {}
    for sub in sorted({r.sub for r in ctx.selected.values()}):
        targets[sub] = maps.to_anatomy(
            folder / sub, ctx.cohort[sub + ".anatomy"], standard, atlas[0]
        )
        print(sub, targets[sub][2], flush=True)
    save(
        folder / "sources.json",
        dict(
            l1=str(base),
            cohort=inputs.ORIGINAL,
            sbref=inputs.SBREF,
            code=sources.revision(assets.ROOT),
            assets=assets.HASHES,
            atlas={s: v[2] for s, v in targets.items()},
        ),
    )
    errors = []
    for group in ("ABCDEF", "DG"):
        try:
            extra = shared_source() if group == "DG" else None
            batch(folder, ctx, atlas, targets, fd, base, workers, extra)
        except Exception as exc:
            errors.append(f"{group} {exc}")
            atomic(folder / (group + "-failure.log"), traceback.format_exc())
            print(errors[-1], flush=True)
    require(not errors, " | ".join(errors))
