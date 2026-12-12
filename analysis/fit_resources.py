"""Scheduling settings shared by the two run-level FSL analyses."""

from analysis.sharedreward.inputs import digest
from noscflow.config import read, save

FEAT_RAM_GIB = 2

# The original model keys hash the entire runners, including scheduling.
# These exact revisions only change admission and its bookkeeping. Use the
# corresponding 4c58a10 hashes in result keys so prior verified fits resume.
# Any later change to one of these files gets its own key by default.
SCHEDULING_REVISIONS = {
    "analysis/sharedreward/runner.py": (
        "496c189812d80c71dd4f8780211f50066149a9c8fe665a9dc32c94e5c10b39eb",
        "eca4cb6429174289b929ed214ae9c618c488bc8a99fdc3f1dadfd59bf04a1e97",
    ),
    "analysis/transfer/jobs.py": (
        "9a5e8d42f97581194b60a5fbf371ae1e2bab95853997946377c78161a1bf6ed3",
        "bd71d264d0f0c6053c2815d93d3c626f60b00cc4f8c15da9010bdcb64a86dc5a",
    ),
    "analysis/transfer/runner.py": (
        "c80c25b8a611ceea4fbab4fa0c8309b2113e5210de88343f3876f5642321db31",
        "133ed95fbe13568f5e2a8c57a3b951b07e89e8f98dc82e146fc93830f608d7b6",
    ),
}


def result_id(software):
    files = software["files"].copy()
    for name, (current, original) in SCHEDULING_REVISIONS.items():
        if files.get(name) == current:
            files[name] = original
    return digest({**software, "files": files})


def record_software(base, software):
    path = base / "software.json"
    if path.is_file():
        previous = read(path)
        if previous == software:
            return
        save(base / "software" / (digest(previous) + ".json"), previous)
    save(path, software)
