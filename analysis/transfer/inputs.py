"""Read immutable full-A run data and independently verified run-to-T1w transforms."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

from analysis.sbref import runner as sr
from noscflow.config import ROOT, VERSION, checksum, execution_token, read, require, runs
from noscflow.derivatives import entities, sidecar
from noscflow.engine import graph, statefile, verified_states

ORIGINAL = sr.SOURCE
SBREF = "edd7a04a9d15d4cc"
MANIFEST = ROOT / "manifests/cohort-runs.tsv"


@dataclass(frozen=True)
class _Sources:
    cohort: dict
    spatial: dict
    software: dict
    files: dict
    selected: dict
    inventory: dict
    methods: dict


def snapshot(cohort_root, sbref_root):
    """Read the original A receipts even after the separate G recovery takes over."""
    cohort_root, sbref_root = Path(cohort_root).resolve(), Path(sbref_root).resolve()
    require(cohort_root != sbref_root, "The cohort and SBRef sources must be separate")
    study = sr.Study(cohort_root)
    original, software = study.source_info()
    spatial = sbref_root / ".nosc" / SBREF
    require(
        study.sig == SBREF and (spatial / "software.json").is_file(),
        f"Expected the preflighted SBRef rerun at {spatial}",
    )
    new = read(spatial / "software.json")
    token = execution_token(ORIGINAL, software)
    require(
        software["fmriprep"] == VERSION
        and software["registration"] == "fsl-bbr"
        and new["analysis_signature"] == SBREF
        and execution_token(ORIGINAL, new) == token,
        "Mismatched cohort and SBRef analysis or software identities",
    )
    require(read(spatial / "config.json") == study.c, "Unexpected SBRef configuration")
    for root in (cohort_root, sbref_root):
        require(
            checksum(root / "manifests/cohort-runs.tsv") == checksum(MANIFEST),
            f"Frozen cohort inventory differs in {root}",
        )
    files = read(original / "files.json")
    require(read(spatial / "files.json") == files, "SBRef and cohort acquisition manifests differ")

    # Ignore the unneeded full runs, QC and static jobs. Pending registrations
    # must not delay fitting a native run or reporting other conditions.
    old_jobs = [
        j
        for j in graph(sr.config())
        if sr.imported(j) or (j.condition == "A" and j.kind in {"minimal", "full"})
    ]
    new_jobs = [j for j in study.jobs if j.kind != "spatial"]
    old = verified_states(original, old_jobs, token)
    corrected = verified_states(spatial, new_jobs, execution_token(SBREF, new))
    for job in new_jobs:
        state = corrected[job.name]
        if not sr.imported(job) or state["status"] != "completed":
            continue
        prior = old[job.name]
        origin = state.get("source_receipt", {})
        # The SBRef supervisor adds its audit to D/F but reuses exactly the
        # same anatomy, input acquisition and control products.
        product = dict(state["product"])
        product.pop("sbref_audit", None)
        require(
            prior["status"] == "completed"
            and state["generation"] == prior["generation"]
            and origin.get("signature") == ORIGINAL
            and origin.get("token") == token
            and origin.get("receipt_sha256") == checksum(statefile(original, job.name))
            and prior["product"] == product,
            f"SBRef import differs from original receipt for {job.name}",
        )
    selected = {r.prefix: r for p in study.c["participants"] for r in runs(p)}
    with MANIFEST.open() as stream:
        inventory = {
            row["run"]: row
            for row in csv.DictReader(stream, delimiter="\t")
            if row["role"] != "excluded"
        }
    require(selected.keys() == inventory.keys(), "SBRef runs differ from frozen inventory")
    methods = {c["id"]: c for c in study.c["conditions"]}
    return _Sources(old, corrected, software, files, selected, inventory, methods)


def _completed(states, job):
    state = states[job]
    require(state["status"] == "completed", f"{job} {state['status']}")
    return state


def _stamps(state, paths):
    # verified_states has already checked these stamps against disk. Use the
    # recorded ones so a subsequent change cannot sneak into a new input token.
    result = {}
    for path in paths:
        key = str(path)
        require(key in state["files"], f"Missing verified source file {key}")
        result[key] = state["files"][key]
    return result


def _functional(ctx, prefix, level, condition):
    require(prefix in ctx.selected, f"Run outside frozen cohort: {prefix}")
    require(condition in ctx.methods, f"Unknown dynamic registration {condition}")
    run = ctx.selected[prefix]
    method = ctx.methods[condition]
    job = f"{run.sub}.{level}-{condition}"
    receipt = _completed(ctx.cohort if level == "full" else ctx.spatial, job)
    product = receipt["product"]
    require(
        product["condition"] == condition
        and product["level"] == level
        and product["reference"] == method["reference"]
        and product["registration"] == "fsl-bbr"
        and product["coreg"] == method["coreg"],
        f"Unexpected derivative identity for {job}",
    )
    membership = "intensity-held-out" if method["coreg"] == "subject" else "run-level"
    require(product["template_membership"] == membership, f"{job} template membership mismatch")
    require(prefix in product["runs"], f"{prefix} omitted from {job}")
    row = product["runs"][prefix]
    n = int(ctx.inventory[prefix]["shape"].split("x")[-1])
    require(row["n_frames"] == n, f"Frame count mismatch for {prefix} in {job}")
    require(
        entities(Path(row["field"])).get("fmapid") == run.field_id(), f"Wrong field for {prefix}"
    )
    return run, receipt, row


def _echo2(row, run):
    require("echo2" in row, f"Verified full-A native echo 2 unavailable for {run.prefix}")
    path = Path(row["echo2"])
    e = entities(path)
    require(
        e.get("sub") == run.sub
        and e.get("ses") == run.ses
        and e.get("task") == run.task
        and int(e.get("run", 0)) == run.number
        and e.get("echo") == "2"
        and e.get("desc") == "preproc"
        and "space" not in e
        and e.get("part") in {None, "mag"}
        and path.name.endswith("_bold.nii.gz"),
        f"Unexpected native echo 2 for {run.prefix}",
    )
    return path


def resolve(ctx, prefix):
    """Common native data, held fixed while changing registration transforms."""
    run, full, row = _functional(ctx, prefix, "full", "A")
    echo2 = _echo2(row, run)
    inventory = ctx.inventory[prefix]
    inputs = {k: row[k] for k in ("echo2", "confounds", "mask", "motion", "hmc_ref", "field")}
    inputs["echo2_json"] = str(sidecar(echo2))
    verified = _stamps(full, inputs.values())
    anat = _completed(ctx.cohort, f"{run.sub}.anatomy")
    anatomy = anat["product"]["anatomy"]
    verified.update(_stamps(anat, anatomy.values()))
    data = _completed(ctx.cohort, f"{run.sub}.data")
    require(prefix in data["product"]["runs"], f"{prefix} missing from acquired runs")
    events = sha = None
    if run.task != "rest":
        relative = (run.folder / f"{prefix}_events.tsv").as_posix()
        events = str(Path(data["product"]["view"]) / relative)
        require(relative in ctx.files, f"Missing event manifest for {prefix}")
        sha = ctx.files[relative]["sha256"]
        verified.update(_stamps(data, [events]))
    return dict(
        **inputs,
        prefix=prefix,
        n_frames=row["n_frames"],
        anatomy=anatomy,
        tr_s=float(inventory["tr_s"]),
        echo_time_s=float(inventory["echo_times_s"].split(",")[1]),
        events=events,
        events_sha256=sha,
        generation=full["generation"],
        token=full["token"],
        deps=full["deps"],
        stamps=verified,
    )


def echoes(ctx, prefix):
    """Recover all four corrected echoes from the stamped full-A output directory."""
    run, full, row = _functional(ctx, prefix, "full", "A")
    echo2 = _echo2(row, run)
    # full-A stamps all output files but projects only echo 2 into its run
    # record. No inference from a neighbouring condition or scratch directory.
    folder = Path(full["product"]["out"]) / run.folder
    paths = [folder / echo2.name.replace("_echo-2_", f"_echo-{i}_") for i in range(1, 5)]
    metadata = [sidecar(path) for path in paths]
    verified = _stamps(full, paths + metadata)
    require(
        all(
            full["files"][str(a)] == verified[str(b)]
            for a, b in ((echo2, paths[1]), (sidecar(echo2), metadata[1]))
        ),
        f"Native echo 2 differs from its verified full-A output for {prefix}",
    )
    return dict(
        paths=list(map(str, paths)),
        json=list(map(str, metadata)),
        stamps=verified,
        echo_times_s=list(map(float, ctx.inventory[prefix]["echo_times_s"].split(","))),
    )


def registration(ctx, prefix, condition):
    """Use only the corrected minimal branch and its audited D/F controls."""
    run, receipt, row = _functional(ctx, prefix, "minimal", condition)
    product = receipt["product"]
    control = condition in sr.CONTROLS
    require(
        ("source_receipt" in receipt) == control,
        f"Unexpected registration import for {prefix} {condition}",
    )
    audit = product.get("sbref_audit", {}).get(prefix, {})
    source = audit.get("source", "")
    hmc = f"bids:raw:{run.folder}/{prefix}_echo-1_part-mag_bold.nii.gz"
    expected = {
        f"bids:raw:{run.folder}/{prefix}_echo-1_{part}sbref.nii.gz" for part in ("", "part-mag_")
    }
    require(
        audit.get("used") is (not control)
        and audit.get("motion_source") == hmc
        and audit.get("sidecar") == str(sidecar(Path(row["ref"])))
        and (Path(source).name == Path(row["hmc_ref"]).name if control else source in expected),
        f"Invalid SBRef source audit for {prefix} {condition}",
    )
    chain = row["chain"]
    steps = ["run", "subject", "T1w"] if condition in {"E", "F"} else ["run", "T1w"]
    require(len(chain) == len(steps) - 1, f"Wrong registration chain for {prefix} {condition}")
    for path, start, end in zip(chain, steps, steps[1:]):
        e = entities(Path(path))
        require(
            e.get("sub") == run.sub
            and e.get("from") == start
            and e.get("to") == end
            and e.get("desc") == "coreg"
            and (
                start == "subject"
                or (
                    e.get("task") == run.task
                    and e.get("ses") == run.ses
                    and int(e.get("run", 0)) == run.number
                )
            ),
            f"Mismatched transform for {prefix} {condition}",
        )
    inputs = {k: row[k] for k in ("ref", "field", "motion", "hmc_ref")}
    paths = [*inputs.values(), *chain, audit["sidecar"], *row["template"]]
    return dict(
        **inputs,
        prefix=prefix,
        condition=condition,
        chain=chain,
        n_frames=row["n_frames"],
        token=receipt["token"],
        generation=receipt["generation"],
        deps=receipt["deps"],
        audit=audit,
        template_membership=product["template_membership"],
        stamps=_stamps(receipt, paths),
    )
