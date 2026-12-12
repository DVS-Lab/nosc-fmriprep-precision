"""Inspect selected NIfTI headers with bounded range requests, before any bulk download."""

from __future__ import annotations

import concurrent.futures
import time
import urllib.request
import zlib
from pathlib import Path

import nibabel as nib
import numpy as np

from .config import require, runs
from .dataset import BOLD, valid_payload


def describe(header):
    a = header.get_best_affine()
    require(np.isfinite(a).all() and abs(np.linalg.det(a[:3, :3])) > 1e-6, "Invalid NIfTI affine")
    return {
        "shape": list(map(int, header.get_data_shape())),
        "zooms": list(map(float, header.get_zooms()[:3])),
        "affine": a.tolist(),
        "qform_code": int(header["qform_code"]),
        "sform_code": int(header["sform_code"]),
        "orientation": "".join(nib.aff2axcodes(a)),
        "dtype": str(header.get_data_dtype()),
    }


def probe(info, rel, sources):
    for source in sources:
        f = Path(source) / rel
        if valid_payload(f, info):
            return describe(nib.load(f).header)
    for i in range(3):
        try:
            req = urllib.request.Request(info["url"], headers={"Range": "bytes=0-8191"})
            with urllib.request.urlopen(req, timeout=35) as response:
                block = response.read(8192)
            raw = zlib.decompressobj(31).decompress(block, 352)
            require(len(raw) >= 348, f"Short compressed NIfTI header for {rel}")
            return describe(nib.Nifti1Header(raw[:348], check=True))
        except OSError:
            if i == 2:
                raise
            time.sleep(i + 1)


def probe_all(records, sources):
    selected = [(k, v) for k, v in records.items() if k.endswith(".nii.gz")]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        return dict(
            zip((k for k, _ in selected), pool.map(lambda kv: probe(kv[1], kv[0], sources), selected))
        )


def check_headers(headers, p):
    common = None
    result = {}
    for r in runs(p):
        hs = [
            v
            for k, v in headers.items()
            if Path(k).name.startswith(r.prefix + "_") and BOLD.fullmatch(Path(k).name)
        ]
        require(
            len(hs) == 8 and len(hs[0]["shape"]) == 4 and hs[0]["shape"][3] > 30,
            f"Incomplete 4D run {r.prefix}",
        )
        h = hs[0]
        for other in hs:
            require(
                other["shape"] == h["shape"]
                and np.allclose(h["affine"], other["affine"], atol=1e-4, rtol=0)
                and h["orientation"] == other["orientation"],
                f"Mismatched magnitude/phase grid in {r.prefix}",
            )
        if common:
            require(
                np.allclose(common["zooms"], h["zooms"], atol=1e-3, rtol=0)
                and common["shape"][:3] == h["shape"][:3]
                and common["orientation"] == h["orientation"],
                f"Incompatible cross-run geometry for subject template: {r.prefix}",
            )
        common = h
        result[r.prefix] = h
    return result
