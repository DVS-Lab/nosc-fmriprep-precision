"""Audit recovered G before an explicitly whole-workflow echo-2 comparison."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import nibabel as nb
import numpy as np

from analysis.sbref.check import expected_sbref
from analysis.sharedreward import inputs as shared
from analysis.transfer import inputs, report
from noscflow.config import read, require
from noscflow.derivatives import entities, sidecar
from noscflow.engine import stamps
from noscflow.metrics import itk_matrices, keep_frames, pull_chain, resample
from . import maps, sources, tables


def classify(sources_list, r, hmc, view):
    require(
        isinstance(sources_list, list) and all(isinstance(k, str) for k in sources_list),
        "Missing reference Sources",
    )
    require(
        not any("_part-phase_" in k for k in sources_list), "Phase image in G reference sources"
    )
    images = [p for p in sources_list if p.endswith(("_boldref.nii.gz", "_sbref.nii.gz"))]
    require(len(images) == 1, "Expected exactly one reference image")
    name = Path(images[0]).name
    if (
        name == Path(hmc).name
        and name.startswith(r.prefix + "_")
        and name.endswith("_space-orig_desc-hmc_boldref.nii.gz")
    ):
        return "motion_reference"
    sb = expected_sbref(view, r)
    require(images[0] == "bids:raw:" + sb.relative_to(view).as_posix(), "Unknown G SBRef source")
    return "magnitude_sbref"


def audit(states, r, level):
    for stage in ("static-G", level + "-G"):
        rec = states[r.sub + "." + stage]
        require(rec["status"] == "completed", f'{stage} {rec["status"]}')
    static = states[r.sub + ".static-G"]["product"]
    require(r.prefix in static["available"], "G field missing")
    g = rec["product"]
    require(
        (
            g["condition"],
            g["reference"],
            g["level"],
            g["coreg"],
            g["registration"],
            g["template_membership"],
        )
        == ("G", "static-first", level, "run", "fsl-bbr", "run-level"),
        "Unexpected G workflow",
    )
    row = g["runs"][r.prefix]
    require(len(row["chain"]) == 1, "Unexpected G template transform")
    transform = Path(row["chain"][0])
    field = Path(row["static_field"])
    field_xfm = Path(row["static_xfm"])
    ref = sidecar(Path(row["ref"]))
    meta = transform.with_suffix(".json")
    for p in (
        transform,
        field,
        field_xfm,
        ref,
        meta,
        sidecar(field),
        sidecar(Path(row["hmc_ref"])),
    ):
        require(str(p) in rec["files"], "Unverified G product " + p.name)
    require(
        any(tool.get("Name") == "flirt" for tool in read(meta).get("GeneratedBy", [])),
        "Missing FLIRT provenance",
    )
    require(
        entities(transform).get("from") == "run"
        and entities(transform).get("to") == "T1w"
        and entities(field_xfm).get("from") == "run"
        and entities(field_xfm).get("to") == r.field_id(True)
        and entities(field).get("fmapid") == r.field_id(True),
        "Incorrect G transform identifiers",
    )
    for p in (field_xfm, transform):
        matrix = itk_matrices(p)
        require(
            len(matrix) == 1
            and np.isfinite(matrix).all()
            and np.linalg.matrix_rank(matrix[0]) == 4,
            "Invalid G transform",
        )
    require(
        nb.load(field).shape[3:] in ((), (1,)) and read(sidecar(field)).get("Units") == "Hz",
        "Expected a static Hz map",
    )
    hmc = read(sidecar(Path(row["hmc_ref"]))).get("Sources")
    expected = f"bids:raw:{r.folder}/{r.prefix}_echo-1_part-mag_bold.nii.gz"
    require(hmc in (expected, [expected]), "Unexpected G motion source")
    selected = classify(read(ref).get("Sources"), r, row["hmc_ref"], Path(static["view"]))
    return row, selected


def legacy_mean(row, data, anat, common):
    """Measure a distinct time series. Match frames explicitly before computing its mean."""
    n = data["n_frames"]
    keep = keep_frames(data["confounds"], n)
    require(
        row["n_frames"] == n and np.array_equal(keep, keep_frames(row["confounds"], n)),
        "Nonsteady-state frames differ",
    )
    require(
        np.allclose(itk_matrices(row["motion"]), itk_matrices(data["motion"]), rtol=0, atol=1e-5),
        "Motion histories differ",
    )
    path = Path(row["echo2"])
    require(
        np.isclose(read(sidecar(path))["EchoTime"], data["echo_time_s"], rtol=0, atol=1e-7),
        "G echo time changed",
    )
    img = nb.load(path)
    require(
        img.shape[3:] == (n,) and np.isclose(img.header.get_zooms()[3], data["tr_s"]),
        "Unexpected G series",
    )
    series = img.get_fdata(dtype=np.float32, caching="unchanged")[..., int((~keep).sum()) :]
    require(
        np.array_equal(keep, np.arange(n) >= int((~keep).sum())) and np.isfinite(series).all(),
        "Invalid G series or frame identities",
    )
    mean = series.mean(axis=3, dtype=float).astype("f4")
    valid = (mean > 0) & (np.ptp(series, axis=3) > 0)
    pull = pull_chain(row["chain"])
    mask = anat.brain & (resample(valid, img.affine, anat.grid, pull) >= 1 - 1e-6)
    require(mask.sum() > 2, "No valid G support")
    return maps.Image(resample(mean, img.affine, anat.grid, pull), mask, common.frame, "legacy")


def analyze(base, out, rows, issues, metadata):
    sig, states, _ = shared.snapshot(sources.COHORT)
    inventory = metadata["G"] = dict(
        signature=sig,
        stages=sources.counts({k: v["status"] for k, v in states.items() if k.endswith("-G")}),
    )
    if sig != shared.RECOVERY:
        issues.append(["G", "recovery not imported"])
        return
    context = sources.context()
    verified = {}
    audits = []
    for prefix, r in context.selected.items():
        record = dict(
            prefix=prefix,
            minimal="",
            full="",
            minimal_image="",
            full_image="",
            field_id="",
            registration="",
            status="unverified",
            reason="",
        )
        try:
            for level in ("minimal", "full"):
                row, record[level] = audit(states, r, level)
                record[level + "_image"] = next(
                    s
                    for s in read(sidecar(Path(row["ref"])))["Sources"]
                    if s.endswith(("_sbref.nii.gz", "_boldref.nii.gz"))
                )
                record["field_id"] = entities(Path(row["static_field"]))["fmapid"]
            require(record["minimal"] == record["full"], "Reference changed between G stages")
            a = inputs.registration(context, prefix, "A")
            require(a["audit"]["used"], "Corrected A lacks its magnitude SBRef")
            require("echo2" in row, "G echo 2 unavailable")
            record.update(
                registration="static Hz to run, direct FLIRT BBR to T1w", status="verified"
            )
            verified[prefix] = row, record["full"]
        except (*sources.CATCH, nb.filebasedimages.ImageFileError) as exc:
            record["reason"] = str(exc)
        audits.append(record)
    tables.write(out / "G-audit.tsv", audits)
    inventory.update(
        audited=len(verified),
        expected=len(context.selected),
        references=dict(Counter(label for _, label in verified.values())),
    )
    if len(verified) != len(context.selected):
        issues.append(
            ["G", f"{len(verified)}/{len(context.selected)} runs audited. See G-audit.tsv"]
        )
    groups = Counter()
    for prefix, other in report.planned_pairs():
        anat = maps.target(context.selected[prefix].sub)
        visits = []
        types = []
        for key in (prefix, other):
            pair = {}
            try:
                a = maps.load_run(base, key, "mean", anat, issues)["mean"]["A"]
                pair["A"] = a
                if key in verified:
                    row, kind = verified[key]
                    data = inputs.resolve(context, key)
                    observed = [row[k] for k in ("echo2", "confounds", "motion")]
                    before = stamps(observed)
                    receipt = states[context.selected[key].sub + ".full-G"]["files"]
                    require(all(receipt[k] == v for k, v in before.items()), "Changed G input")
                    g = legacy_mean(row, data, anat, a)
                    require(stamps(observed) == before, "G source changed during analysis")
                    pair["G"] = g
                    types.append(kind)
            except (*sources.CATCH, nb.filebasedimages.ImageFileError) as exc:
                issues.append([key, "legacy comparison", str(exc)])
            visits.append(pair)
        maps.repeatability(
            rows,
            prefix,
            other,
            "mean",
            "workflow",
            *visits,
            anat.regions,
            labels="AG",
            contrasts=("G-A",),
            analysis="legacy",
        )
        if len(types) == 2:
            group = types[0] if types[0] == types[1] else "mixed_references"
            groups[group] += 1
            maps.repeatability(
                rows,
                prefix,
                other,
                "mean",
                group,
                *visits,
                {"brain": anat.brain},
                labels="AG",
                contrasts=("G-A",),
                analysis="legacy",
            )
    inventory["pairs_by_reference"] = dict(groups)
