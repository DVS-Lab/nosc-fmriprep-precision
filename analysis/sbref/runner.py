"""Reuse the December cohort without changing its registration results or job state."""

from __future__ import annotations

from collections import Counter
import hashlib
import subprocess
from dataclasses import replace
from pathlib import Path

from noscflow.config import (
    ROOT,
    checksum,
    execution_token,
    public_root,
    read,
    require,
    runs,
    save,
    signature,
    validate,
)
from noscflow.derivatives import sidecar
from noscflow.engine import statefile, verified_states, stamps
from noscflow.platform import host_check
from noscflow.run import Experiment, prepare_catalog

from .check import SBREF_FILTER, expected_sbref, verify_sbref

SOURCE = "0fa5c2987aea3ce6"
RECOVERY = "4ce90bc2e465aa6f"
LEGACY_REVISIONS = {
    "1d7d5083b7e509fd9d24de5013184689e4dca0a9",
    "5b422a3b00d00ff5ff523358f159f426fd6f0a1f",
}
ORIGINAL = ROOT.parent / "nosc-fmriprep-precision-cohort"
CONTROLS = ("D", "F")


def config():
    return validate(read(ROOT / "config/cohort.json"))


def spatial_config():
    c = config()
    c["name"] = "night-owls-sbref-spatial"
    c["conditions"] = [v for v in c["conditions"] if v["id"] != "G"]
    c["full"] = []
    c["contrasts"] = ["B-A", "C-A", "D-A", "E-A", "F-D", "F-E"]
    c["resources"].update(jobs=4, max_cpus=40, max_memory_gib=60)
    return validate(c)


def identity(c):
    # Leave the legacy signature unchanged for the cohort and G recovery.
    h = hashlib.sha256(signature(c).encode())
    for f in sorted(Path(__file__).parent.glob("*.py")):
        h.update(f.name.encode() + f.read_bytes())
    return h.hexdigest()[:16]


def imported(job):
    return job.kind in ("t1", "anatomy", "data", "smoke") or (
        job.kind == "minimal" and job.condition in CONTROLS
    )


def verify_sources(view, person, product, cond):
    require(
        product["condition"] == cond["id"]
        and product["coreg"] == cond["coreg"]
        and product["level"] == "minimal"
        and product["reference"] == cond["reference"],
        f"Unexpected functional receipt for {person['subject']} {cond['id']}",
    )
    require(set(product["runs"]) == {r.prefix for r in runs(person)}, "Incomplete run set")
    audits = {}
    for r in runs(person):
        row = product["runs"][r.prefix]
        hmc = sidecar(Path(row["hmc_ref"]))
        sources = read(hmc).get("Sources")
        if isinstance(sources, str):
            sources = [sources]
        expected = f"bids:raw:{r.folder}/{r.prefix}_echo-1_part-mag_bold.nii.gz"
        require(
            sources == [expected], f"Unexpected motion reference source for {r.prefix}: {sources}"
        )
        audits[r.prefix] = verify_sbref(view, r, row["ref"], cond["reference"])
        audits[r.prefix]["motion_source"] = expected
    return audits


def previous_sources(base, jobs, token):
    """Report the original choice without making it an input to the rerun."""
    original = [
        j
        for j in jobs
        if j.kind in ("data", "t1", "anatomy", "smoke")
        or (j.kind == "minimal" and j.condition not in CONTROLS)
    ]
    states = verified_states(base, original, token)
    counts = {}
    for j in original:
        if j.kind != "minimal":
            continue
        by_type = counts.setdefault(j.condition, Counter())
        state = states[j.name]
        if state["status"] != "completed":
            by_type["unverified_jobs"] += 1
            continue
        for k, row in state["product"]["runs"].items():
            try:
                sources = read(sidecar(Path(row["ref"])))["Sources"]
                names = [
                    Path(s).name
                    for s in sources
                    if s.endswith(("_sbref.nii.gz", "_boldref.nii.gz"))
                ]
                if any("_part-phase_" in s for s in sources):
                    label = "phase"
                elif names in ([k + "_echo-1_sbref.nii.gz"], [k + "_echo-1_part-mag_sbref.nii.gz"]):
                    label = "sbref"
                elif (
                    len(names) == 1
                    and names[0].startswith(k + "_")
                    and names[0].endswith("_desc-hmc_boldref.nii.gz")
                ):
                    label = "motion_reference"
                else:
                    label = "unknown"
            except (KeyError, ValueError, TypeError, AttributeError, OSError):
                label = "unknown"
            by_type[label] += 1
    return {key: dict(v) for key, v in counts.items()}


class Study(Experiment):
    def __init__(self, source=ORIGINAL):
        super().__init__(spatial_config())
        self.source = Path(source).resolve()
        self.sig = identity(self.c)
        self.base = ROOT / ".nosc" / self.sig
        self.public = public_root(self.c, self.sig)
        self.src = self.source / "bids_source" / self.src.name
        self.cat = self.source / "bids_source" / self.cat.name
        jobs = []
        for j in self.jobs:
            if j.kind == "minimal" and j.condition in ("B", "C", "E"):
                keys = "BC" if j.condition == "E" else "A"
                j = replace(j, after=tuple(f"{j.sub}.minimal-{i}" for i in keys))
            jobs.append(j)
        self.jobs = sorted(
            jobs,
            key=lambda j: (
                0 if imported(j) else 1,
                "ABCEDF".find(j.condition),
                j.kind == "spatial",
            ),
        )

    def source_info(self):
        require(self.source != ROOT.resolve(), "Use a separate checkout for the SBRef analysis")
        base = self.source / ".nosc" / SOURCE
        require((base / "software.json").is_file(), f"Original cohort unavailable at {base}")
        soft = read(base / "software.json")
        require(
            soft["analysis_signature"] == SOURCE and soft["workflow_commit"] in LEGACY_REVISIONS,
            "Unrecognized original cohort revision",
        )
        require(read(base / "config.json") == config(), "Original cohort configuration changed")
        return base, soft

    def preflight(self):
        base, soft = self.source_info()
        self.base.mkdir(parents=True, exist_ok=True)
        self.records = prepare_catalog(self.c, self.cat, self.base, root=self.public)
        require(read(base / "files.json") == self.records, "Source manifest mismatch")
        self.software = host_check(self.c, self.base, 0)
        self.software.update(
            analysis_signature=self.sig,
            registration=self.registration,
            workflow_commit=subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
            ).strip(),
        )
        self.token = execution_token(self.sig, self.software)
        require(
            execution_token(self.sig, soft) == self.token,
            "Image, template or software versions changed",
        )
        require(
            "--bids-filter-file" in (self.base / "fmriprep-help.txt").read_text(),
            "fMRIPrep must support --bids-filter-file",
        )
        counts = previous_sources(base, self.jobs, execution_token(SOURCE, soft))
        save(self.base / "original-sources.json", counts)
        print("Original reference sources", counts, flush=True)
        self.import_verified(base, soft)
        save(self.base / "config.json", self.c)
        save(self.base / "software.json", self.software)
        save(self.public / "manifests/software.json", self.software)
        save(self.public / "manifests/sbref-filter.json", SBREF_FILTER)
        return self

    def import_verified(self, base, soft):
        token = execution_token(SOURCE, soft)
        selected = [j for j in self.jobs if imported(j)]
        states = verified_states(base, selected, token)
        pending = {}
        people = {p["subject"]: p for p in self.c["participants"]}
        conditions = {c["id"]: c for c in self.c["conditions"]}
        for j in selected:
            s = states[j.name]
            require(s["status"] == "completed", f"Cannot reuse {j.name}: {s['status']}")
            prod = s["product"]
            person = people[j.sub]
            if j.kind == "data":
                require(
                    not prod.get("omitted")
                    and not prod.get("unavailable_files")
                    and set(prod["runs"]) == {r.prefix for r in runs(person)},
                    f"Incomplete acquisition for {j.sub}",
                )
                view = Path(prod["view"])
                for r in runs(person):
                    expected_sbref(view, r)
                print(
                    f"{j.sub}: verified {len(runs(person))} runs with four magnitude SBRef echoes each",
                    flush=True,
                )
            if j.kind == "minimal":
                view = Path(states[j.sub + ".data"]["product"]["view"])
                audits = verify_sources(view, person, prod, conditions[j.condition])
                s = dict(
                    s,
                    files={**s["files"], **stamps(a["sidecar"] for a in audits.values())},
                    product=dict(prod, sbref_audit=audits),
                )
            origin = dict(
                signature=SOURCE,
                token=token,
                receipt_sha256=checksum(statefile(base, j.name)),
                workflow_commit=soft["workflow_commit"],
            )
            pending[j.name] = dict(s, token=self.token, source_receipt=origin)
        for name, s in pending.items():
            path = statefile(self.base, name)
            require(not path.exists() or read(path) == s, f"Changed imported receipt: {name}")
        for name, s in pending.items():
            path = statefile(self.base, name)
            if not path.exists():
                save(path, s)
        require(
            all(
                v["status"] == "completed"
                for v in verified_states(self.base, selected, self.token).values()
            ),
            "A reused file changed during verification",
        )
        save(self.base / "reuse.json", {name: s["source_receipt"] for name, s in pending.items()})
        print(
            "Reverified anatomy, acquisition, original smoke test and corrected-bold controls. "
            "Fresh SBRef registrations for A, B, C and E. Results",
            self.public,
            flush=True,
        )

    def execute_job(self, job, stamp, log):
        require(not imported(job), "Source receipt no longer valid. Check original " + job.name)
        return super().execute_job(job, stamp, log)

    def process(self, job, p, cond, runlist, out, local, log, call, get, allow_cache=True):
        require(
            job.kind == "minimal" and job.condition in ("A", "B", "C", "E"), "Unexpected SBRef job"
        )
        filt = local / "sbref-filter.json"
        save(filt, SBREF_FILTER)

        def filtered(mode, binds, argv, *args, **kwargs):
            require(mode == "run", "Unexpected command during SBRef registration")
            return call(
                mode, binds, [*argv, "--bids-filter-file", "/check/" + filt.name], *args, **kwargs
            )

        # A minimal job projects motion, HMC reference and MEDIC fields only.
        product, paths = super().process(
            job, p, cond, runlist, out, local, log, filtered, get, allow_cache
        )
        audits = verify_sources(Path(get("data")["view"]), p, product, cond)
        product["sbref_audit"] = audits
        print(
            f"{job.name}: verified {len(audits)}/{len(runlist)} magnitude SBRef sources", flush=True
        )
        return product, [*paths, filt, *(row["sidecar"] for row in audits.values())]
