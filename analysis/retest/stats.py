"""Gaussian random intercept models. Profile the REML scale, retaining boundary fits."""

from __future__ import annotations
from collections import defaultdict
from itertools import combinations
from statistics import mean
import math
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

from noscflow.config import atomic, require
from noscflow.dataset import tsv

CONTRASTS = {"mid": (7,), "sharedreward": (14, 11)}
LABELS = {7: "MID anticipation", 14: "Shared Reward interaction", 11: "Shared Reward pooled"}
KEY = ("sample", "model", "contrast", "measure")
STRATEGIES = "ABCDEF"


def write(folder, name, rows):
    if rows:
        keys = list(dict.fromkeys(k for row in rows for k in row))
        atomic(folder / (name + ".tsv"), tsv(rows, keys))


def fit(y, fixed, person, visit=None):
    """REML via nonnegative variance ratios. Cross-checked against lme4, including zero fits."""
    y = np.asarray(y, float)
    x = np.asarray(fixed, float)
    n = len(y)
    require(
        np.isfinite(x).all() and np.isfinite(y).all() and np.ptp(y) > 0,
        "Missing or constant response or nonfinite fixed effects",
    )
    require(
        x.ndim == 2 and len(x) == n and len(person) == n and (x.std(0) > 0).all(),
        "Invalid fixed effects",
    )
    X = np.column_stack([np.ones(n), (x - x.mean(0)) / x.std(0)])
    df = n - X.shape[1]
    require(df > 1 and np.linalg.matrix_rank(X) == X.shape[1], "Rank-deficient fixed effects")
    who = np.equal.outer(person, person)
    terms = [who.astype(float)]
    if visit is not None:
        terms.append((who & np.equal.outer(visit, visit)).astype(float))
    eye = np.eye(n)
    y = y - y.mean()

    def components(log_ratios):
        ratios = np.expm1(log_ratios)
        fac = cho_factor(eye + sum(r * m for r, m in zip(ratios, terms)))
        W = cho_solve(fac, eye)
        WX = W @ X
        fx = cho_factor(X.T @ WX)
        proj = W - WX @ cho_solve(fx, WX.T)
        u = proj @ y
        scale = float(y @ u) / df
        require(scale > 0, "Degenerate residual variance")
        obj = df * np.log(scale) + 2 * sum(np.log(np.diag(z[0])).sum() for z in (fac, fx))
        grad = np.array([np.sum(proj * m) - (u @ m @ u) / scale for m in terms]) * (ratios + 1)
        return obj, grad, scale, ratios, cho_solve(fx, WX.T @ y)

    opt = minimize(
        lambda t: components(t)[:2],
        np.zeros(len(terms)),
        jac=True,
        method="L-BFGS-B",
        bounds=[(0, 18)] * len(terms),
        options=dict(ftol=1e-13, gtol=1e-8),
    )
    _, grad, err, ratio, beta = components(opt.x)
    require(
        max(opt.x) < 17.99
        and np.max(abs(np.where(opt.x < 1e-8, np.minimum(grad, 0), grad))) < 1e-4,
        f"REML optimum unreliable {opt.message}",
    )
    vp = float(ratio[0] * err)
    vs = float(ratio[1] * err) if visit is not None else 0.0
    vf = float(np.var(X @ beta, ddof=1))
    total = vp + vs + err
    boundary = ratio[0] < 1e-8
    row = dict(
        n=n,
        people=len(set(person)),
        person_var=vp,
        visit_var=vs if visit is not None else None,
        residual_var=err,
        fixed_var=vf,
        icc=vp / total,
        unadjusted=vp / (total + vf),
        person_boundary=bool(boundary),
        visit_boundary=bool(ratio[1] < 1e-8) if visit is not None else None,
    )
    if visit is not None:
        row.update(
            two_run_icc=vp / (vp + vs + err / 2),
            within_person_visit_fraction=vs / (vs + err),
            between_run_same_visit_corr=(vp + vs) / total,
            residual_sd=math.sqrt(err),
            run2_minus_run1_fixed=float(beta[2] / x.std(0)[1]),
        )
    return row, y - X @ beta


def agreement(first, second, a, b):
    """One pair per complete participant-visit. The corrected values remove fixed effects only."""
    d = second - first
    variance = np.var(first) + np.var(second)
    cov = np.mean((first - first.mean()) * (second - second.mean()))
    denom = variance + float(d.mean()) ** 2
    return dict(
        pairs=len(first),
        run1_mean=float(first.mean()),
        run2_mean=float(second.mean()),
        bias=float(d.mean()),
        mae=float(abs(d).mean()),
        rms_difference=float(np.sqrt(np.mean(d * d))),
        concordance=float(2 * cov / denom) if denom > 0 else None,
        pearson=(
            float(np.corrcoef(first, second)[0, 1])
            if min(np.ptp(first), np.ptp(second)) > 0
            else None
        ),
        difference_sd=float(d.std(ddof=1)) if len(d) > 1 else None,
        within_session_sd=float(d.std(ddof=1) / np.sqrt(2)) if len(d) > 1 else None,
        adjusted_within_session_sd=float((b - a).std(ddof=1) / np.sqrt(2)) if len(d) > 1 else None,
        session_mean_sd=float(((first + second) / 2).std(ddof=1)) if len(d) > 1 else None,
        adjusted_session_mean_sd=float(((a + b) / 2).std(ddof=1)) if len(d) > 1 else None,
    )


def estimates(rows):
    p, s, r, fd, y = np.array(
        [[a[k] for k in ("participant", "session", "run", "fd", "value")] for a in rows], float
    ).T
    ix = {(a, b, c): i for i, (a, b, c) in enumerate(zip(p, s, r))}
    require(
        len(ix) == len(rows) and set(r) == {1, 2} and len(set(p)) >= 3,
        "Invalid repeated observations",
    )
    pairs = [(i, ix[a, b, 2]) for (a, b, c), i in ix.items() if c == 1 and (a, b, 2) in ix]
    require(pairs, "No complete visits")
    one, two = np.array(pairs).T
    X = np.column_stack([s, r, fd])
    fits = {}
    for run in (1, 2):
        take = r == run
        fits[f"run{run}"] = fit(y[take], X[take][:, [0, 2]], p[take])[0]
    fits["both_runs"] = fit(y, X, p)[0]
    for result in fits.values():
        result["script_icc"] = None if result["person_boundary"] else result["icc"]
        result["script_unadjusted"] = None if result["person_boundary"] else result["unadjusted"]
    avg = {}
    for key in ("script_icc", "script_unadjusted", "icc", "unadjusted"):
        values = [v for v in [fits["run1"][key], fits["run2"][key]] if v is not None]
        avg[key] = mean(values) if values else None
        if key == "script_icc":
            avg["contributing_runs"] = len(values)
    fits["mean_run_icc"] = avg
    visit_fd = (fd[one] + fd[two]) / 2
    visit_y = (y[one] + y[two]) / 2
    fits["session_means"] = fit(visit_y, np.column_stack((s[one], visit_fd)), p[one])[0]
    fits["nested"], adjusted = fit(y, X, p, s)
    people = []
    for sub in [None, *sorted(set(p))]:
        take = p[one] == sub if sub is not None else np.ones(len(one), bool)
        if take.any():
            i, j = one[take], two[take]
            people.append(
                dict(
                    participant=int(sub) if sub else "pooled",
                    **agreement(y[i], y[j], adjusted[i], adjusted[j]),
                )
            )
    visits = [
        dict(
            participant=int(p[i]),
            session=int(s[i]),
            run1=y[i],
            run2=y[j],
            difference=y[j] - y[i],
            session_mean=v,
            mean_fd=motion,
            adjusted_difference=adjusted[j] - adjusted[i],
        )
        for (i, j), v, motion in zip(pairs, visit_y, visit_fd)
    ]
    return fits, people, visits


def summary(fits, people):
    pair = people[0]
    result = dict(
        runs=fits["nested"]["n"],
        visits=pair["pairs"],
        run1=fits["run1"]["script_icc"],
        run2=fits["run2"]["script_icc"],
        mean_run_icc=fits["mean_run_icc"]["script_icc"],
        contributing_runs=fits["mean_run_icc"]["contributing_runs"],
        both_runs=fits["both_runs"]["script_icc"],
        session_means=fits["session_means"]["icc"],
    )
    result.update(
        {k: v for k, v in fits["nested"].items() if k not in ("n", "people", "unadjusted")}
    )
    result.update(
        {
            k: v
            for k, v in pair.items()
            if k
            in ("mae", "bias", "concordance", "within_session_sd", "adjusted_within_session_sd")
        }
    )
    return result


def variance_contributions(a, b):
    """Average all orders of replacing A's components by B's. Arithmetic decomposition only."""
    from itertools import permutations

    def ratio(v):
        return v["person_var"] / sum(v.values())

    keys = ("person_var", "visit_var", "residual_var")
    result = {k: 0.0 for k in keys}
    for order in permutations(keys):
        state = {k: a[k] for k in keys}
        for k in order:
            before = ratio(state)
            state[k] = b[k]
            result[k] += (ratio(state) - before) / 6
    return {"icc_from_" + k: v for k, v in result.items()}


def analyze(rows, folder, strategies=STRATEGIES):
    groups = defaultdict(lambda: defaultdict(list))
    for row in rows:
        groups[tuple(row[k] for k in KEY)][row["strategy"]].append(row)
    require(groups, "No estimates")
    output = defaultdict(list)
    for factors, group in sorted(groups.items()):
        require(set(group) == set(strategies), "Incomplete strategy set")
        tags = dict(zip(KEY, factors))
        results = {}
        matched = None
        for cond in strategies:
            values = sorted(group[cond], key=lambda a: (a["participant"], a["session"], a["run"]))
            keys = [
                tuple(v[k] for k in ("participant", "session", "run", "fd", "signal"))
                for v in values
            ]
            require(
                matched is None or keys == matched,
                "Unmatched observations, functional data or nuisance covariates",
            )
            matched = keys
            fits, people, visits = estimates(values)
            label = dict(tags, strategy=cond)
            results[cond] = summary(fits, people)
            output["summary"].append(dict(label, **results[cond]))
            for level, row in fits.items():
                output["models"].append(dict(label, level=level, **row))
            output["agreement"].extend(dict(label, **r) for r in people)
            output["visits"].extend(dict(label, **r) for r in visits)
        for ref, alt in combinations(strategies, 2):
            a, b = results[ref], results[alt]
            effects = {
                k: b[k] - a[k] if a[k] is not None and b[k] is not None else None
                for k in a
                if k
                not in ("runs", "visits", "contributing_runs", "person_boundary", "visit_boundary")
            }
            output["differences"].append(
                dict(tags, comparison=alt + "-" + ref, **effects, **variance_contributions(a, b))
            )
    for table, values in output.items():
        write(folder, table, values)
    write(folder, "observations", rows)
    return output
