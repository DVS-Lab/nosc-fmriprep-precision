"""Reconcile the dated extract and summarize secondary outcomes without selecting by sign."""

import csv
from pathlib import Path
from . import tables


def reviewed_rows():
    """Translate the two aggregate tables to the validation summary schema."""
    root = Path(__file__).resolve().parents[2] / "publication"
    with (root / "anatomy.tsv").open() as f:
        yield from csv.DictReader(f, delimiter="\t")
    with (root / "reviewed.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            row["analysis"], row["metric"] = {
                "registration": ("repeatability", "r"),
                # Comparing model changes across registrations uses all eight maps.
                "nuisance": (
                    "nuisance",
                    "interaction_r" if "-" in row["comparison"] else "delta_r",
                ),
            }[row["analysis"]]
            row["region"] = "brain"
            row["observations"] = row.pop("pairs")
            row["expected"] = row.pop("planned")
            yield row


def reconcile(index, path, issues):
    """Check current denominator before comparing with a rounded historical number."""
    comparison = []
    for row in reviewed_rows():
        keys = (*[row[k] for k in tables.FACTORS], "pooled")
        live = index.get(keys)
        if not live or live["median"] is None:
            status = "unavailable"
        elif any(live[k] != int(row[k]) for k in ("observations", "expected", "people", "visits")):
            status = "coverage changed"
        elif all(
            abs(live[k] - float(row[k])) <= 0.0000051 for k in ("median", "minimum", "maximum")
        ):
            status = "agrees"
        else:
            status = "review discrepancy"
            issues.append(["aggregate comparison", *keys])
        comparison.append(
            dict(
                **row,
                current_observations=live["observations"] if live else 0,
                current_median=live["median"] if live else None,
                status=status,
            )
        )
    tables.write(path, comparison)


def extended(index, metadata, out):
    from .publish import TITLES, label

    lines = [
        "",
        "## Secondary analyses",
        "",
        "All estimates below are exploratory. The interval in brackets spans participant "
        "medians. Counts refer to available contributions within the indicated analysis.",
        "",
        "### Native first-level fits",
        "",
        "The added model contains six extra aCompCor terms. Values for magnitude, residual "
        "variance and standard error are paired changes on the intersection of both native masks. "
        "The design variance factor divides the unwhitened contrast variance with the extra "
        "components by that from the primary model. Values above one imply less efficient "
        "designs under equal independent noise.",
        "",
        "|Task map|Design variance factor|Change in absolute effect|Change in residual variance|Change in standard error|",
        "|---|---|---|---|---|",
    ]
    for measure in ("cope14", "cope11", "cope7", "cope8"):
        task = "mid" if measure in ("cope7", "cope8") else "sharedreward"

        def native(k, m):
            return label(index.get(("glm", "added", m, "brain", k, "fixed_A", "pooled")))

        ratio = index.get(
            ("design", "added", measure, "brain", "variance_factor", "native", "pooled")
        )
        lines.append(
            f"|{TITLES[measure]}|{label(ratio)}|{native('absolute_effect',measure)}|"
            f"{native('residual_variance',task)}|{native('contrast_se',measure)}|"
        )
    lines.extend(
        [
            "",
            "Lower absolute effects are compatible with attenuation or removal of noise. "
            "Lower residual variance can coexist with higher design variance. Inspect the contrast "
            "standard error and task–component overlap before interpreting the direction. These "
            "observations cannot identify removed neural signal. See design-summary.tsv and auxiliary-stats.tsv.",
            "",
            "### Regions",
            "",
            "Atlas masks are independent of the task results. Inspect the anatomical overlays in regions. "
            "Accumbens and frontal medial cortex are proxies for ventral striatum and ventromedial prefrontal cortex. "
            "Here D uses the corrected run average and A uses the separate scan.",
            "",
            "|Region|Atlas participants|Boundary rank D−A|Mean image r D−A|Shared Reward partner r D−A|Reward anticipation r D−A|",
            "|---|---|---|---|---|---|",
        ]
    )
    atlas = metadata.get("atlas", {}).get("participants", {})
    if atlas:
        for region in ("accumbens", "medial_frontal", "orbitofrontal", "ventral_temporal"):
            items = [
                label(
                    index.get(
                        (
                            "repeatability",
                            "mean" if m == "mean" else "primary",
                            m,
                            region,
                            "r",
                            "D-A",
                            "pooled",
                        )
                    )
                )
                for m in ("mean", "cope14", "cope7")
            ]
            items.insert(
                0,
                label(
                    index.get(
                        ("alignment", "mean", "mean", region, "boundary_rank", "D-A", "pooled")
                    )
                ),
            )
            lines.append(
                "|" + region.replace("_", " ") + "|" + str(len(atlas)) + "|" + "|".join(items) + "|"
            )
        lines.extend(
            [
                "",
                f"Anatomical-only affine fits were used for {sum(p['method']=='exploratory_affine' for p in atlas.values())} people.",
            ]
        )
    else:
        lines.extend(["", "Regional scores unavailable. Check issues.json."])
    lines.extend(
        [
            "",
            "### Motion and field variability",
            "",
            "Each slope uses three visit medians in one person. The table gives medians of these slopes "
            "for D−A. Columns may differ in units. Their signs are highly sensitive to any one visit. "
            "See associations.tsv for all prespecified contrasts, people and numbers of usable estimates.",
            "",
            "|Predictor|Boundary rank|Mean image r|Shared Reward partner r|MID anticipation r|",
            "|---|---|---|---|---|",
        ]
    )
    from .exposure import PREDICTORS

    file = out / "associations.tsv"
    if file.exists():
        with file.open() as f:
            slopes = {
                (r["predictor"], r["measure"], r["metric"]): r
                for r in csv.DictReader(f, delimiter="\t")
                if r["participant"] == "pooled" and r["comparison"] == "D-A"
            }
        for key in PREDICTORS:
            values = []
            for name, metric in [
                ("mean", "boundary_rank"),
                ("mean", "r"),
                ("cope14", "r"),
                ("cope7", "r"),
            ]:
                row = slopes.get((key, name, metric))
                if row and row["slope"]:
                    values.append(f'{float(row["slope"]):+.4g} ({row["people_slope"]} people)')
                else:
                    values.append("—")
            lines.append("|" + key + "|" + "|".join(values) + "|")
    lines.extend(["", "### Legacy workflow", ""])
    g = metadata.get("G", {})
    lines.append(
        f"Recovered G runs with audited registration and echo 2 available "
        f"{g.get('audited',0)}/201. Reference sources {g.get('references',{})}. "
        f"Recovered stages {g.get('stages',{})}."
    )
    lines.extend(
        [
            "",
            "Only comparisons with verified reference choices and matched motion and retained "
            "frame identities contribute. G uses its own static correction, field registration "
            "and reference construction. Its comparison with corrected A estimates the combined "
            "workflow difference. A causal estimate of changing only the time dependence of the "
            "field requires a separate controlled resampling experiment.",
            "",
        ]
    )
    workflow = index.get(("legacy", "workflow", "mean", "brain", "r", "G-A", "pooled"))
    if workflow:
        lines.append("G−A mean-image correlation change " + label(workflow) + ".")
    else:
        lines.append("G−A is unavailable in this snapshot.")
    return "\n".join(lines) + "\n"
