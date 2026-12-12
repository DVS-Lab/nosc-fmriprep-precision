"""Read an immutable OpenNeuro Git tree; content downloads are separately verified."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import time
import urllib.parse
import urllib.request
import uuid
from collections import defaultdict
from pathlib import Path

from .config import Run, atomic, checksum, link_input, require, runs, save

REPO = "https://github.com/OpenNeuroDatasets/ds006707.git"
BUCKET = "https://s3.amazonaws.com/openneuro.org/"
BOLD = re.compile(
    r"sub-(\w+?)_ses-(\w+?)_task-([A-Za-z0-9]+)_run-(\d+)_echo-(\d+)_part-(mag|phase)_bold\.nii\.gz$"
)
ANNEX = re.compile(r"SHA256E-s(\d+)--([0-9a-f]{64})(?:\..+)?$")


def git(cat, *args):
    return subprocess.check_output(["git", "--git-dir", str(cat), *args])


def catalog(parent, dataset):
    dest = parent / ("catalog-" + dataset["commit"] + ".git")
    if not dest.is_dir():
        parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_name(dest.name + "." + uuid.uuid4().hex)
        subprocess.run(
            ["git", "clone", "--bare", "--depth", "1", "--branch", dataset["tag"], REPO, str(tmp)],
            check=True,
        )
        git(tmp, "fetch", "--depth", "1", "origin", "git-annex:refs/heads/git-annex")
        if not dest.exists():
            os.rename(tmp, dest)
    require(
        git(dest, "rev-parse", dataset["tag"] + "^{commit}").decode().strip() == dataset["commit"],
        "OpenNeuro tag/commit mismatch",
    )
    return dest


def tree(cat, revision):
    result = {}
    for line in git(cat, "ls-tree", "-r", revision).decode().splitlines():
        meta, path = line.split("\t", 1)
        mode, _, sha = meta.split()
        result[path] = (mode, sha)
    return result


def git_blobs(cat, shas):
    shas = sorted(set(shas))
    data = subprocess.check_output(
        ["git", "--git-dir", str(cat), "cat-file", "--batch"], input=("\n".join(shas) + "\n").encode()
    )
    stream = io.BytesIO(data)
    result = {}
    for sha in shas:
        found, kind, n = stream.readline().decode().split()
        require(found == sha and kind == "blob", f"Missing Git blob {sha}")
        result[sha] = stream.read(int(n))
        require(stream.read(1) == b"\n", "Malformed Git response")
    return result


def inventory(entries):
    found = defaultdict(set)
    for rel in entries:
        match = BOLD.fullmatch(Path(rel).name)
        if match:
            sub, ses, task, number, echo, part = match.groups()
            found[Run(sub, ses, task, int(number))].add((int(echo), part))
    return found


def selected_paths(entries, groups, p, sbref):
    selected = {"dataset_description.json"}
    if "README" in entries:
        selected.add("README")
    for ses in p["anatomical_sessions"]:
        folder = f'sub-{p["subject"]}/ses-{ses}/anat/'
        t1s = [k for k in entries if k.startswith(folder) and k.endswith("_T1w.nii.gz")]
        require(t1s, f"No T1w in {folder}")
        selected.update(t1s)
        selected.update(k[:-7] + ".json" for k in t1s)
    for r in runs(p):
        require(
            groups.get(r) == {(i, t) for i in range(1, 5) for t in ("phase", "mag")},
            f"Incomplete four-echo acquisition: {r.prefix}",
        )
        stem = str(r.folder / r.prefix)
        for i in range(1, 5):
            for part in ("mag", "phase"):
                base = f"{stem}_echo-{i}_part-{part}_bold"
                selected.update([base + ".nii.gz", base + ".json"])
        if sbref:
            refs = [
                k
                for k in entries
                if k.startswith(stem + "_") and k.endswith("_sbref.nii.gz") and "_part-phase_" not in k
            ]
            selected.update(refs)
            selected.update(k[:-7] + ".json" for k in refs)
        events = stem + "_events.tsv"
        if r.task != "rest" or events in entries:
            selected.add(events)
        selected.add(f"task-{r.task}_bold.json")
    for ses in {r.ses for r in runs(p)} | set(p["anatomical_sessions"]):
        scans = f'sub-{p["subject"]}/ses-{ses}/sub-{p["subject"]}_ses-{ses}_scans.tsv'
        if scans in entries:
            selected.add(scans)
    if "scans.json" in entries:
        selected.add("scans.json")
    require(not (selected - entries.keys()), f"Missing files: {sorted(selected - entries.keys())}")
    return sorted(selected)


def file_records(cat, entries, paths):
    blobs = git_blobs(cat, [entries[k][1] for k in paths])
    locations = {
        Path(k).name.removesuffix(".log.rmet"): v[1]
        for k, v in tree(cat, "git-annex").items()
        if k.endswith(".log.rmet")
    }
    records = {}
    loc_keys = {}
    for rel in paths:
        mode, oid = entries[rel]
        blob = blobs[oid]
        if mode != "120000":
            require(not rel.endswith(".nii.gz"), f"Unexpected non-annex NIfTI {rel}")
            records[rel] = {"blob": oid, "sha256": hashlib.sha256(blob).hexdigest(), "bytes": len(blob)}
            continue
        key = Path(blob.decode()).name
        m = ANNEX.fullmatch(key)
        require(m is not None and key in locations, f"Missing SHA256E key or public location for {rel}")
        records[rel] = {"bytes": int(m[1]), "sha256": m[2]}
        loc_keys[rel] = locations[key]
    loc_blobs = git_blobs(cat, loc_keys.values())
    for rel, oid in loc_keys.items():
        versions = re.findall(r":V \+([^\s#]+)#(\S+)", loc_blobs[oid].decode())
        key = "ds006707/" + rel
        matches = [v for v, k in versions if k == key]
        require(matches, f"No versioned public S3 object for {rel}")
        records[rel]["url"] = (
            BUCKET + urllib.parse.quote(key) + "?" + urllib.parse.urlencode({"versionId": matches[-1]})
        )
    return records


def tsv(rows, columns):
    out = io.StringIO()
    writer = csv.DictWriter(out, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue()


def valid_payload(path, info):
    return path.is_file() and path.stat().st_size == info["bytes"] and checksum(path) == info["sha256"]


def fetch_one(dest, info, sources, rel, cat, progress=None):
    target = dest / rel
    if not target.is_symlink() and valid_payload(target, info):
        return target
    target.parent.mkdir(parents=True, exist_ok=True)
    if "blob" in info:
        content = git(cat, "cat-file", "blob", info["blob"])
        require(hashlib.sha256(content).hexdigest() == info["sha256"], f"Corrupt metadata for {rel}")
        atomic(target, content)
        target.chmod(0o440)
        return target
    # Never modify or trust a mutable production file. Copy, then verify the actual copy.
    for source in sources:
        source_file = Path(source) / rel
        if source_file.is_file() and source_file.stat().st_size == info["bytes"]:
            if progress:
                progress(f"Copying local candidate {rel}")
            tmp = target.with_name(target.name + "." + uuid.uuid4().hex + ".partial")
            shutil.copyfile(source_file, tmp)
            if valid_payload(tmp, info):
                tmp.chmod(0o440)
                os.replace(tmp, target)
                return target
            tmp.unlink()
    for attempt in range(3):
        tmp = target.with_name(target.name + "." + uuid.uuid4().hex + ".partial")
        try:
            if progress:
                progress(
                    f"Downloading {rel} ({info['bytes'] / 2**20:.1f} MiB, attempt {attempt + 1}/3)"
                )
            with urllib.request.urlopen(info["url"], timeout=120) as response, tmp.open("xb") as out:
                shutil.copyfileobj(response, out, length=2 << 20)
            require(valid_payload(tmp, info), f"Payload checksum/size mismatch: {rel}")
            tmp.chmod(0o440)
            os.replace(tmp, target)
            return target
        except (OSError, ValueError, EOFError) as exc:
            tmp.unlink(missing_ok=True)
            if attempt == 2:
                raise RuntimeError(f"Could not acquire {rel} after three attempts: {exc}") from exc
            time.sleep(2**attempt)
    raise AssertionError("unreachable")


def b0_metadata(md, r, part):
    md = md.copy()
    expected = r.field_id()
    if md.get("IntendedFor"):
        targets = md["IntendedFor"] if isinstance(md["IntendedFor"], list) else [md["IntendedFor"]]
        valid_names = {f"{r.prefix}_echo-{i}_part-mag_bold.nii.gz" for i in range(1, 5)}
        require(
            all(Path(t).name in valid_names for t in targets), f"Conflicting IntendedFor for {r.prefix}"
        )
    for name in ("B0FieldIdentifier", "B0FieldSource"):
        wanted = expected if part == "mag" or name == "B0FieldIdentifier" else None
        if name in md:
            require(
                md[name] == wanted and wanted is not None, f"Conflicting {name} for {r.prefix} {part}"
            )
        if wanted:
            md[name] = wanted
    return md


def validate_sidecars(r, metadata):
    common = None
    tes = []
    for echo in range(1, 5):
        mag, phase = [metadata[echo, part] for part in ("mag", "phase")]
        te = mag.get("EchoTime", 0)
        require(
            isinstance(te, (float, int)) and te > 0 and te == phase.get("EchoTime"),
            f"Invalid echo pairing {r.prefix} echo {echo}",
        )
        tes.append(te)
        require(
            phase.get("Units") in {"arbitrary", "rad"}, f"Unknown phase units at {r.prefix} echo {echo}"
        )
        for md in [mag, phase]:
            acq = (
                md.get("PhaseEncodingDirection"),
                md.get("TotalReadoutTime", 0),
                md.get("RepetitionTime", 0),
            )
            require(
                acq[0] in {"i", "i-", "j", "j-", "k", "k-"} and acq[1] > 0 and acq[2] > 0,
                f"Missing acquisition parameters for {r.prefix}",
            )
            require(
                common is None or acq == common, f"Inconsistent acquisition parameters for {r.prefix}"
            )
            common = acq
    require(all(a < b for a, b in zip(tes, tes[1:])), f"Echo times out of order for {r.prefix}")
    return {"tes": tes, "ped": common[0], "readout": common[1], "tr": common[2]}


def stage_view(src, dest, records, p, selected_runs, holdout):
    held = {holdout} if isinstance(holdout, str) else set(holdout)
    selected_runs = list(selected_runs)
    by_stem = {r.prefix: r for r in selected_runs}
    allowed_tasks = {r.task for r in selected_runs}
    for rel in records:
        path = Path(rel)
        is_anat = path.parent.name == "anat"
        if path.parent.name == "func":
            r = next((item for stem, item in by_stem.items() if path.name.startswith(stem + "_")), None)
            if not r:
                continue
        elif (
            not is_anat
            and path.name != "dataset_description.json"
            and path.name not in {"scans.json", "README"}
        ):
            if rel not in {f"task-{t}_bold.json" for t in allowed_tasks}:
                continue
        source, target = src / rel, dest / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        if path.name.endswith("_bold.json") and path.parent.name == "func":
            part = "phase" if "_part-phase_" in path.name else "mag"
            save(target, b0_metadata(json.loads(source.read_text()), r, part))
        elif path.name == "scans.json":
            md = json.loads(source.read_text())
            md["boldref_template"] = {
                "Description": "Prespecified BOLD template training membership",
                "Levels": {"include": "training", "n/a": "excluded from the template"},
            }
            save(target, md)
        elif path.suffix in {".json", ".tsv"} or path.name == "README":
            shutil.copyfile(source, target)
        else:
            # Both points are private to this project; regular files work inside every bind.
            link_input(source, target)
    atomic(dest / "participants.tsv", "participant_id\nsub-" + p["subject"] + "\n")
    for session in sorted(dest.glob(f'sub-{p["subject"]}/ses-*')):
        name = f'sub-{p["subject"]}_{session.name}_scans.tsv'
        source = src / session.relative_to(dest) / name
        images = {str(f.relative_to(session)) for f in session.glob("*/*.nii.gz")}
        old = {}
        if source.is_file():
            with source.open() as fd:
                old = {row["filename"]: row for row in csv.DictReader(fd, delimiter="\t")}
        rows = []
        for rel in sorted(images):
            row = dict(old.get(rel, {"filename": rel}))
            row["boldref_template"] = (
                "include" if session.name[4:] not in held and "_part-mag_bold." in rel else "n/a"
            )
            rows.append(row)
        fields = ["filename", *sorted({k for row in rows for k in row} - {"filename"})]
        atomic(session / name, tsv(rows, fields))
    return dest


def metadata_for(view, r):
    md = {}
    inherited = json.loads((view / f"task-{r.task}_bold.json").read_text())
    for echo in range(1, 5):
        for part in ("mag", "phase"):
            path = view / r.folder / f"{r.prefix}_echo-{echo}_part-{part}_bold.json"
            md[echo, part] = {**inherited, **json.loads(path.read_text())}
    return md
