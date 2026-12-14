"""Run-level observations and equally weighted visit and participant summaries."""

from collections import defaultdict
from statistics import median
import csv
import math

import numpy as np
from analysis.transfer.report import RUN
from noscflow.config import require

FACTORS = ("analysis", "model", "measure", "region", "metric", "comparison")


def write(path, rows):
    if not rows:
        return
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def observe(
    rows,
    prefix,
    analysis,
    model,
    measure,
    region,
    metric,
    comparison,
    value,
    *,
    other="",
    lhs=None,
    rhs=None,
    voxels=None,
    reason="",
):
    sub, session, task, run = RUN.fullmatch(prefix).groups()
    for v in (value, lhs, rhs):
        require(v is None or math.isfinite(v), "Nonfinite value for " + metric)
    rows.append(
        dict(
            participant=sub,
            session=session,
            task=task,
            run=run,
            evaluation=prefix,
            training=other,
            analysis=analysis,
            model=model,
            measure=measure,
            region=region,
            metric=metric,
            comparison=comparison,
            value=value,
            left=lhs,
            right=rhs,
            voxels=voxels,
            reason="" if value is not None else (reason or "insufficient support"),
        )
    )


def stats(values, expected, n_obs):
    if not values:
        return dict(
            observations=0,
            expected=expected,
            median=None,
            minimum=None,
            maximum=None,
            q25=None,
            q75=None,
        )
    low, high = np.percentile(values, [25, 75])
    return dict(
        observations=n_obs,
        expected=expected,
        median=median(values),
        minimum=min(values),
        maximum=max(values),
        q25=low,
        q75=high,
    )


def aggregate(rows):
    groups = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for row in rows:
        factors = tuple(row[k] for k in FACTORS)
        groups[factors][row["participant"]][row["session"]].append(row)
    visits, summary = [], []
    for key, people in sorted(groups.items()):
        factors = dict(zip(FACTORS, key))
        person_rows = []
        for sub, sessions in sorted(people.items()):
            observed, n, total = [], 0, 0
            for visit, group in sorted(sessions.items()):
                require(
                    len(set(r["evaluation"] for r in group)) == len(group),
                    f"Duplicate observations for {key} {sub} {visit}",
                )
                values = [row["value"] for row in group if row["value"] is not None]
                n += len(values)
                total += len(group)
                visits.append(
                    dict(
                        **factors,
                        participant=sub,
                        session=visit,
                        **stats(values, len(group), len(values)),
                    )
                )
                if values:
                    observed.append(median(values))
            person_rows.append(
                dict(
                    **factors,
                    participant=sub,
                    people=int(bool(observed)),
                    visits=len(observed),
                    **stats(observed, total, n),
                )
            )
        summary.extend(person_rows)
        values = [r["median"] for r in person_rows if r["people"]]
        summary.append(
            dict(
                **factors,
                participant="pooled",
                people=len(values),
                visits=sum(r["visits"] for r in person_rows),
                **stats(
                    values,
                    sum(r["expected"] for r in person_rows),
                    sum(r["observations"] for r in person_rows),
                ),
            )
        )
    return visits, summary
