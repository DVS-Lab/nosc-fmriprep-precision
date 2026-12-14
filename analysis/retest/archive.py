"""Reproduce the archived Mattoni ICCs and check the portable estimator against R."""

import csv
import math
from pathlib import Path
import subprocess
from . import assets, stats
from noscflow.config import atomic, require


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    table = assets.asset(assets.TABLE)
    fd, motion = assets.motion()
    atomic(out / "mriqc_metrics.csv", motion)
    with (out / "original.log").open("w") as log:
        subprocess.run(
            [
                "Rscript",
                "--vanilla",
                Path(__file__).with_name("replicate.R"),
                assets.asset(assets.SCRIPT),
                table,
                out / "mriqc_metrics.csv",
                out,
            ],
            check=True,
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    data = []
    for r in rows(table):
        task = r["task"]
        z = int(r["zstat"])
        if r["space"] != "mni" or z not in stats.CONTRASTS[task]:
            continue
        require(
            r["label"] == {7: "anticipation_reward>neutral", 11: "rew>pun", 14: "S-C_rew>pun"}[z],
            "Unexpected archive contrast",
        )
        name = r["acq"] + "_" + r["confounds"]
        if name == "single_tedana":
            continue
        key = f"sub-{r['sub']}_ses-{int(r['ses']):02}_task-{task}_run-{r['run']}"
        data.extend(
            assets.record(
                key,
                name,
                "archive",
                z,
                fd[key],
                "OSF",
                key,
                dict(
                    NAcc=r["NAcc_zstat_mean"], BRS=r["BRS_corr"], Cortical=r["BRS_Cort_zstat_mean"]
                ),
            )
        )
    result = stats.analyze(data, out, ("archive",))
    checks = []
    for r in rows(out / "original.tsv"):
        fit = next(
            v
            for v in result["models"]
            if all(str(v[k]) == r[k] for k in ("model", "measure", "contrast", "level"))
        )
        expected = fit["script_icc"]
        actual = r["adjusted_icc"]
        delta = (
            abs(float(actual) - expected)
            if actual not in ("NA", "NaN") and expected is not None
            else None
        )
        require(
            (expected is None and actual in ("NA", "NaN")) or (delta is not None and delta < 2e-4),
            f"Original ICC mismatch {r} {expected}",
        )
        checks.append(dict(r, portable=expected, absolute_error=delta))
    stats.write(out, "icc-check", checks)
    nested = []
    for r in rows(out / "nested-R.tsv"):
        fit = next(
            v
            for v in result["summary"]
            if v["model"] == "multiecho_fmriprep"
            and str(v["contrast"]) == r["contrast"]
            and v["measure"] == r["measure"]
        )
        for k in ("person_var", "visit_var", "residual_var"):
            v = float(r[k])
            require(
                math.isclose(fit[k], v, abs_tol=1e-7, rel_tol=0.003),
                f"Nested discrepancy {r} {k} {fit[k]}",
            )
            nested.append(
                dict(
                    contrast=r["contrast"], measure=r["measure"], component=k, R=v, portable=fit[k]
                )
            )
    stats.write(out, "nested-check", nested)
    require(len(checks) == 24 and len(nested) == 18, "Archive checks incomplete")
    print(f"Checked {len(checks)} script estimates and {len(nested)} nested variance estimates")
    return result
