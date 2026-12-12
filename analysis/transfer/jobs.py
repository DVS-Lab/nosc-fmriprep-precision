"""Input-bound stages. A new registration never invalidates a native fit."""

from __future__ import annotations

import time
import traceback
from dataclasses import dataclass
from pathlib import Path

from analysis.sharedreward.inputs import digest
from analysis.sharedreward.jobs import reusable
from noscflow.config import checksum, read, require, save, timestamp
from noscflow.engine import stamps

from . import images, inputs, l1, report


@dataclass(frozen=True)
class Task:
    prefix: str
    kind: str
    task: str
    paired: bool

    @property
    def name(self):
        return self.prefix + "." + self.kind


def plan(mid, sensitivity):
    eligible, pairs = report._frozen()
    # Interleave people and adjacent members of a pair so partial results
    # describe several participants before the final run has been fitted.
    ordered = sorted(pairs, key=lambda p: (p[0].split("_", 1)[1], p[0]))
    priority = list(dict.fromkeys(name for pair in ordered for name in pair))
    tasks = []
    for prefix in priority + sorted(set(eligible).difference(priority)):
        task = eligible[prefix][2]
        paired = prefix in priority
        tasks.append(Task(prefix, "mean", task, paired))
        if task == "sharedreward" or (mid and task == "mid"):
            tasks.append(Task(prefix, "primary", task, paired))
            if sensitivity:
                tasks.append(Task(prefix, "sensitivity", task, paired))
    return sorted(
        tasks, key=lambda j: (j.kind == "sensitivity", not j.paired, j.task != "sharedreward")
    )


def stage(base, name, sources, action, execute):
    """Use generation-specific outputs, retaining all attempts, including failures."""
    token = digest(sources)
    receipt = base / "jobs" / (name + ".json")
    if receipt.exists():
        state = read(receipt)
        if reusable(state, token):
            return state
    if not execute:
        return None
    folder = base / "attempts" / name / timestamp()
    folder.mkdir(parents=True)
    start = time.monotonic()
    state = dict(
        job=name,
        token=token,
        sources=sources,
        started=folder.name,
        attempt=str(folder),
        status="running",
    )
    save(receipt, state)
    try:
        for source in sources:
            if isinstance(source, dict) and source.get("stamps"):
                require(
                    stamps(source["stamps"]) == source["stamps"], "Source changed before " + name
                )
        product, outputs = action(folder)
        for source in sources:
            if isinstance(source, dict) and source.get("stamps"):
                require(
                    stamps(source["stamps"]) == source["stamps"], "Source changed during " + name
                )
        state.update(status="completed", product=product, outputs=outputs)
    except Exception as exc:
        state.update(status="failed", error=f"{type(exc).__name__}: {exc}")
        (folder / "error.log").write_text(traceback.format_exc())
        raise
    finally:
        state.update(ended=timestamp(), seconds=round(time.monotonic() - start, 2))
        save(folder / "receipt.json", state)
        save(receipt, state)
    return state


def artifacts(result):
    paths = [v for k, v in result.items() if k not in {"prefix", "condition", "frame_key"}]
    return result, stamps(paths)


def dependency(state):
    return dict(token=state["token"], product=state["product"], stamps=state["outputs"])


def native(base, task, data, echoes, feat, fd, execute, admitted):
    # The parent directory binds software and signal choice. Native stages
    # deliberately exclude the availability and content of registration chains.
    if task.kind == "mean":
        state = stage(
            base, task.name, [data], lambda d: artifacts(images.native_mean(d, data)), execute
        )
        return state, "mean"
    sources = [data, task.kind]
    bold = data["echo2"]
    if echoes is not None:
        combined = stage(
            base,
            task.prefix + ".optcom",
            [data, echoes],
            lambda d: artifacts(images.combine(d, data, echoes, fd)),
            execute and admitted in (None, "combine"),
        )
        if not combined:
            return None, "combine"
        bold = combined["product"]["bold"]
        sources.append(dependency(combined))

    def fit(folder):
        images.validate_native(data)
        require(
            checksum(data["events"]) == data["events_sha256"], "Events differ from frozen dataset"
        )
        return l1.fit(
            folder,
            bold,
            data["confounds"],
            data["events"],
            feat,
            fd,
            task=task.task,
            acompcor=task.kind == "sensitivity",
        )

    return stage(base, task.name, sources, fit, execute), "fit"


def evaluate(base, ctx, task, series, feat=None, fd=None, execute=False, admitted=None):
    """Read or run a single native job plus whichever registrations are ready."""
    records, missing, errors = [], [], []
    result = dict(
        job=task.name,
        kind=task.kind,
        native=False,
        records=records,
        missing=missing,
        errors=errors,
        ready=False,
        diagnostic=None,
        work=None,
    )
    try:
        data = inputs.resolve(ctx, task.prefix)
        echoes = (
            inputs.echoes(ctx, task.prefix) if task.kind != "mean" and series == "optcom" else None
        )
    except (ValueError, KeyError, OSError) as exc:
        missing.append(str(exc))
        return result
    try:
        # If a receipt changed since admission, requeue any newly required work
        # at its own cost before starting it.
        state, work = native(
            base, task, data, echoes, feat, fd, execute and admitted != "project", admitted
        )
        if not state:
            result["ready"] = True
            result["work"] = work
            return result
        result["native"] = True
        result["work"] = "project"
        if task.kind != "mean":
            result["diagnostic"] = read(Path(state["attempt"]) / "design-qc.json")
        source = dependency(state)
        frame_key = digest(source)
    except Exception as exc:
        errors.append(f"{type(exc).__name__}: {exc}")
        return result
    for cond in report.CONDITIONS:
        try:
            reg = inputs.registration(ctx, task.prefix, cond)
        except (ValueError, KeyError, OSError) as exc:
            missing.append(f"{cond}: {exc}")
            continue
        try:
            projected = stage(
                base,
                task.name + "." + cond,
                [source, reg, data],
                lambda d: artifacts(images.project(d, data, reg, state["product"], frame_key)),
                execute,
            )
            if projected:
                records.append(
                    dict(
                        projected["product"], signal_key=digest([data, *state["sources"][2:], reg])
                    )
                )
            else:
                result["ready"] = True
        except Exception as exc:
            errors.append(f"{cond}: {type(exc).__name__}: {exc}")
    return result
