"""Pin the published Night Owls material, keeping downloaded files private."""

from __future__ import annotations
import csv
import io
import os
from pathlib import Path
import subprocess
from zipfile import ZipFile
from noscflow.config import ROOT, atomic, checksum, require
from analysis.transfer.report import RUN
from .stats import CONTRASTS

HOME = ROOT / ".nosc/retest"
PIN = "ec5197ed1dbf74717497ce69452974f096246dc7"
SCRIPT = "code/Mattoni2025/RetestReliability.R"
NACC = "masks/NAcc.nii.gz"
BRS = "masks/space-MNI152NLin6Asym_desc-BrainRewardSignature_map.nii.gz"
VS = "masks/space-MNI152NLin6Asym_desc-VS-Imanova_mask.nii.gz"
CORT = "masks/BRS_Cortical_3pt1.nii.gz"
MOTION = "mriqc.zip"
TABLE = "extractions_L1stats-revised_smoothed.tsv"
HASHES = {
    SCRIPT: "dae7710eee0e12b3d72736b0d2890cae57b7ebfb90961803649a18cb8ffdf4db",
    NACC: "7521ad7f0036f2d5a8a50a6dcb0fcd406f69e82134a996de380e357c3319c4dd",
    BRS: "777efd4f57b2ed2045b1c23bd416c4b5815b89828f1d2240cc56f3f6e5f07887",
    VS: "1c1df9d575060d3319ba92653d15b3812dbccecb90f349d422ba55ba33774716",
    CORT: "332dc44b9c73d1f1e9eb14586daed89a49b805147963f9e0dbfffc7375e3a44b",
    MOTION: "b30432d23a9a3f398007e2665f0ec07f7e66ae6bb1d95a5b6e07ac8dad8ab7d8",
    TABLE: "0c067eee6728bf328df11f8924e0348d68c133496db48b5d149238f356cb81ba",
}
OSF = {MOTION: "mj37p", TABLE: "dk7hp"}


def asset(name):
    output = HOME / "assets" / Path(name).name
    local = os.environ.get("NOSC_OSF" if name in OSF else "NOSC_NIGHT_OWLS")
    if local and (Path(local) / name).is_file():
        output = Path(local).resolve() / name
    if not output.is_file():
        url = (
            f"https://osf.io/download/{OSF[name]}/"
            if name in OSF
            else f"https://raw.githubusercontent.com/DVS-Lab/night-owls/{PIN}/{name}"
        )
        import hashlib

        data = subprocess.check_output(["curl", "-fsSL", "--retry", "2", "--max-time", "60", url])
        require(hashlib.sha256(data).hexdigest() == HASHES[name], f"Source differs from pin {name}")
        atomic(output, data)
    require(checksum(output) == HASHES[name], f"Source differs from pin {name}")
    return output


def motion():
    with ZipFile(asset(MOTION)) as z:
        data = z.read("mriqc/mriqc_metrics.csv")
    rows = {}
    for r in csv.DictReader(io.StringIO(data.decode())):
        if r["echo"] == "avg":
            key = r["image"]
            require(key not in rows and RUN.fullmatch(key), f"Invalid motion row {key}")
            rows[key] = float(r["mean_fd"])
    return rows, data


def record(prefix, model, strategy, contrast, fd, sample, signal, values):
    sub, ses, task, run = RUN.fullmatch(prefix).groups()
    require(contrast in CONTRASTS[task], "Wrong contrast for task")
    return [
        dict(
            sample=sample,
            model=model,
            strategy=strategy,
            participant=int(sub),
            session=int(ses),
            task=task,
            run=int(run),
            contrast=contrast,
            measure=k,
            fd=fd,
            signal=signal,
            value=float(v),
        )
        for k, v in values.items()
    ]
