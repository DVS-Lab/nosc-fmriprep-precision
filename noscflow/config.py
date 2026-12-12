from __future__ import annotations

import hashlib
import errno
import json
import os
import re
import shutil
import tempfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
VERSION = "26.0.0rc1"
REFERENCES = {"mean-field", "first-field", "early-field", "corrected-bold", "static-first"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def timestamp():
    return datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")


def read(path):
    return json.loads(Path(path).read_text())


def atomic(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=".writing-", delete=False) as f:
        f.write(data if isinstance(data, bytes) else data.encode())
        f.flush()
        os.fsync(f.fileno())
    os.replace(f.name, path)


def save(path, value):
    atomic(path, json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def checksum(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(4 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def link_input(source, target):
    """Project one file into a private view, including across filesystem mounts."""
    try:
        os.link(source, target)
    except OSError as exc:
        if exc.errno not in {errno.EXDEV, errno.EMLINK, errno.EOPNOTSUPP, errno.EPERM}:
            raise
        shutil.copy2(source, target)


def label(value):
    return isinstance(value, str) and re.fullmatch(r"[A-Za-z0-9]+", value) is not None


@dataclass(frozen=True, order=True)
class Run:
    sub: str
    ses: str
    task: str
    number: int

    @property
    def prefix(self):
        return f"sub-{self.sub}_ses-{self.ses}_task-{self.task}_run-{self.number}"

    @property
    def folder(self):
        return Path(f"sub-{self.sub}", f"ses-{self.ses}", "func")

    def field_id(self, static=False):
        return ("static" if static else "medic") + self.prefix.replace("_", "").replace("-", "")


def runs(person):
    return [
        Run(person["subject"], block["session"], block["task"], n)
        for block in person["functional"]
        for n in block["runs"]
    ]


def holdouts(person):
    if "holdout_sessions" in person:
        return frozenset(person["holdout_sessions"])
    return frozenset([person["holdout_session"]])


def public_root(c, sig):
    return ROOT / "results" / ("cohort-" + sig) if "cohort" in c else ROOT


def validate(c):
    require(
        set(c) - {"registration", "cohort"}
        == {
            "name",
            "dataset",
            "participants",
            "conditions",
            "full",
            "baseline",
            "sbref",
            "random_seed",
            "paths",
            "resources",
            "contrasts",
        },
        "Unknown or missing configuration keys",
    )
    require(
        c.get("registration", "freesurfer-bbr") in {"fsl-bbr", "freesurfer-bbr"},
        "Select fsl-bbr or freesurfer-bbr for registration",
    )
    require(re.fullmatch(r"[a-zA-Z0-9_-]+", c["name"]), "Invalid study name")
    d = c["dataset"]
    require(
        set(d) == {"tag", "accession", "commit"}
        and d["accession"] == "ds006707"
        and re.fullmatch(r"\d+\.\d+\.\d+", d["tag"])
        and re.fullmatch(r"[0-9a-f]{40}", d["commit"]),
        "Specify a Night Owls snapshot tag and its 40-character commit",
    )
    require(
        isinstance(c["sbref"], bool) and type(c["random_seed"]) is int and c["random_seed"] > 0,
        "Invalid SBRef policy or seed",
    )
    cohort = "cohort" in c
    if cohort:
        protocol = c["cohort"]
        require(
            set(protocol) == {"exclusions", "pilot_root", "clear_verified_scratch"}
            and type(protocol["clear_verified_scratch"]) is bool
            and Path(protocol["pilot_root"]).is_absolute()
            and all(isinstance(v, str) and v.strip() for v in protocol["exclusions"].values()),
            "Specify a pilot checkout and run-level exclusion reasons",
        )
    subjects = []
    for p in c["participants"]:
        require(
            set(p)
            == {
                "subject",
                "anatomical_sessions",
                "functional",
                "holdout_sessions" if cohort else "holdout_session",
            }
            and label(p["subject"]),
            "Invalid participant settings",
        )
        subjects.append(p["subject"])
        ss = p["anatomical_sessions"]
        require(
            isinstance(ss, list) and ss and all(map(label, ss)) and len(set(ss)) == len(ss),
            "Select distinct anatomical sessions",
        )
        for b in p["functional"]:
            require(
                set(b) == {"session", "task", "runs"}
                and label(b["session"])
                and label(b["task"])
                and isinstance(b["runs"], list)
                and b["runs"]
                and all(type(n) is int and n > 0 for n in b["runs"]),
                "Invalid functional selection",
            )
        items = runs(p)
        held = holdouts(p)
        require(
            held
            and held <= {v.ses for v in items}
            and sum(v.ses not in held for v in items) >= 2
            and (not cohort or len(held) == len(p["holdout_sessions"]) >= 2),
            "Select distinct held-out sessions and at least two training runs",
        )
        require(items and len(set(items)) == len(items), "Empty selection or duplicate run")
    require(subjects and len(set(subjects)) == len(subjects), "Empty or duplicate participant list")
    ids = []
    for cond in c["conditions"]:
        require(
            set(cond) == {"id", "reference", "coreg"}
            and label(cond["id"])
            and cond["reference"] in REFERENCES
            and cond["coreg"] in {"run", "subject"},
            f"Invalid condition {cond}",
        )
        ids.append(cond["id"])
    require(
        ids and len(set(ids)) == len(ids) and c["baseline"] in ids, "Invalid condition IDs or baseline"
    )
    require(
        isinstance(c["full"], list)
        and len(set(c["full"])) == len(c["full"])
        and set(c["full"]) <= set(ids),
        "Unknown or repeated full-processing condition",
    )
    require(
        all(
            len(pair.split("-")) == 2
            and all(k in ids for k in pair.split("-"))
            and len(set(pair.split("-"))) == 2
            for pair in c["contrasts"]
        ),
        "Invalid paired contrasts",
    )
    p = c["paths"]
    require(
        set(p)
        == {"container", "license", "templateflow", "scratch", "sources", "anatomical_candidates"},
        "Unknown or missing path settings",
    )
    require(isinstance(p["sources"], list), "sources must be a list of BIDS roots")
    for s in [
        *p["sources"],
        *p["anatomical_candidates"],
        *(p[k] for k in p if k not in {"sources", "anatomical_candidates"}),
    ]:
        require(
            isinstance(s, str) and Path(s).is_absolute() and ":" not in s and "," not in s,
            "Host paths must be absolute and bind-compatible",
        )
    r = c["resources"]
    extra = {"stages", "max_cpus", "max_memory_gib", "downloads"} if cohort else set()
    require(
        set(r) - extra
        == {
            "jobs",
            "cpus",
            "omp",
            "memory_gib",
            "reserve_cpus",
            "reserve_gib",
            "free_disk_gib",
            "poll_seconds",
        }
        and extra <= set(r)
        and all(type(n) is int and n > 0 for k, n in r.items() if k != "stages")
        and r["omp"] <= r["cpus"],
        "Invalid positive resource limits or OMP > CPUs",
    )
    if cohort:
        require(
            set(r["stages"])
            == {"t1", "data", "anatomy", "smoke", "minimal", "full", "static", "spatial", "temporal"}
            and all(
                set(stage) == {"cpus", "omp", "memory_gib"}
                and all(type(n) is int and n > 0 for n in stage.values())
                and stage["omp"] <= stage["cpus"] <= r["max_cpus"]
                and stage["memory_gib"] <= r["max_memory_gib"]
                for stage in r["stages"].values()
            )
            and 1 <= r["downloads"] <= 16
            and r["jobs"] <= 32,
            "Invalid cohort stage costs or concurrency limits",
        )
    return c


def signature(c):
    # Identity includes all scientific settings and implementation, independent of scheduling.
    scientific = {k: v for k, v in c.items() if k not in {"paths", "resources"}}
    if "cohort" in c:
        scientific["cohort"] = {"exclusions": c["cohort"]["exclusions"]}
        scientific["processing_threads"] = {
            key: v["omp"] for key, v in c["resources"]["stages"].items()
        }
        scientific["selection"] = checksum(ROOT / "manifests/cohort-runs.tsv")
    else:
        scientific["processing_threads"] = [c["resources"]["cpus"], c["resources"]["omp"]]
    h = hashlib.sha256(json.dumps(scientific, sort_keys=True).encode())
    for path in sorted((ROOT / "noscflow").glob("*.py")):
        h.update(path.name.encode() + path.read_bytes())
    return h.hexdigest()[:16]


def execution_token(study_signature, software):
    relevant = {k: v for k, v in software.items() if k not in {"workflow_commit", "analysis_signature"}}
    digest = hashlib.sha256(json.dumps(relevant, sort_keys=True).encode()).hexdigest()
    return study_signature + "-" + digest
