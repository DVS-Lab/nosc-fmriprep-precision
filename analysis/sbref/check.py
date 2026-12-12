"""Check Night Owls SBRef selection against fMRIPrep's run-reference provenance."""

from pathlib import Path

from noscflow.config import REFERENCES, read, require
from noscflow.derivatives import one, sidecar


# fMRIPrep converts JSON null to PyBIDS Query.NONE (no part entity).
# Override only the SBRef lookup. Never select part-phase as a reference.
SBREF_FILTER = {"sbref": {"part": ["mag", None]}}


def expected_sbref(view, r):
    """Verify the four paired magnitude echoes and return the shortest one."""
    folder = Path(view) / r.folder
    images = []
    previous = 0
    for echo in range(1, 5):
        stem = f"{r.prefix}_echo-{echo}_"
        options = [folder / (stem + suffix) for suffix in ("sbref.nii.gz", "part-mag_sbref.nii.gz")]
        image = one([f for f in options if f.is_file()], f"{r.prefix} echo {echo} magnitude SBRef")
        info = read(sidecar(image))
        tags = set(info.get("ImageType", [])) | set(info.get("ImageTypeText", []))
        require("M" in tags and "P" not in tags, f"Not a verified magnitude SBRef: {image}")
        te = info.get("EchoTime")
        bold_te = read(folder / (stem + "part-mag_bold.json")).get("EchoTime")
        require(
            isinstance(te, (float, int)) and te == bold_te and te > previous,
            f"Unmatched or out-of-order SBRef EchoTime for {image}",
        )
        previous = te
        images.append(image)
    return images[0]


def verify_sbref(view, r, ref, reference):
    """Reject a silent fallback, a different echo/run, or an SBRef in corrected-bold."""
    require(reference in REFERENCES, f"Unknown reference method {reference}")
    expected = expected_sbref(view, r)
    metadata = sidecar(Path(ref))
    require(metadata.is_file(), f"Missing run reference sidecar {metadata}")
    sources = read(metadata).get("Sources")
    require(
        isinstance(sources, list) and all(isinstance(s, str) for s in sources),
        f"Missing or malformed Sources in {metadata}",
    )
    # The field and transforms are also listed. The image must be unique.
    images = [s for s in sources if s.endswith(("_sbref.nii.gz", "_boldref.nii.gz"))]
    require(len(images) == 1, f"Expected one reference image in Sources for {metadata}: {images}")
    source = images[0]
    used = reference != "corrected-bold"
    if used:
        uri = "bids:raw:" + expected.relative_to(view).as_posix()
        require(source == uri, f"{r.prefix} {reference} expected SBRef {uri}, found {source}")
    else:
        # rc1 records the run's motion reference for corrected-bold, including on cache hits.
        name = Path(source).name
        require(
            name.startswith(r.prefix + "_")
            and name.endswith("_space-orig_desc-hmc_boldref.nii.gz"),
            f"{r.prefix} corrected-bold expected motion reference, found {source}",
        )
    return {"used": used, "source": source, "sidecar": str(metadata)}
