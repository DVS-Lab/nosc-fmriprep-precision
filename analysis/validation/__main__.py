"""Private derivative-only validation, launched from a fresh sibling checkout."""

import argparse
import json
import os
import sys

import nibabel as nb
import numpy as np
import scipy

from analysis.transfer import inputs
from noscflow.config import ROOT, checksum, require, timestamp
from . import maps, publish, sources


def run(extended, atlas_affine):
    try:
        os.nice(8)
    except (PermissionError, AttributeError):
        pass
    base = sources.l1_base()
    out = ROOT / "review" / ("validation-" + timestamp())
    out.mkdir(mode=0o700, parents=True)
    print("Private analysis directory", out)
    print("Revalidating inputs and native estimates", base.name)
    metadata = dict(
        at=timestamp(),
        libraries=dict(
            python=sys.version.split()[0],
            numpy=np.__version__,
            scipy=scipy.__version__,
            nibabel=nb.__version__,
        ),
        revision=sources.revision(ROOT),
        cohort=inputs.ORIGINAL,
        corrected=inputs.SBREF,
        l1stats=base.name,
        inventory_sha256=checksum(inputs.MANIFEST),
        software_sha256=checksum(base / "software.json"),
    )
    rows, issues = [], []
    metadata["extended"] = extended
    os.environ["MPLCONFIGDIR"] = str(out / ".mpl")
    if extended:
        from . import regions

        print("Checking independent atlas masks")
        try:
            regions.prepare(out, metadata, issues, atlas_affine)
        except (*sources.CATCH, nb.filebasedimages.ImageFileError) as exc:
            issues.append(["atlas", str(exc)])
    maps.run_pairs(base, rows, issues)
    if extended:
        from . import diagnostics, exposure, legacy, tables

        # Keep the primary tables available even during slow 4-D reads.
        checkpoint = out / "primary-results"
        checkpoint.mkdir()
        visits, estimates = tables.aggregate(rows)
        tables.write(checkpoint / "summary.tsv", estimates)
        tables.write(checkpoint / "visits.tsv", visits)
        (checkpoint / "readout.txt").write_text(publish.compact(estimates))
        print("Common-image and task results", checkpoint)
        for label, fn, args in (
            ("G sources and static registration", legacy.analyze, (metadata,)),
            ("native FEAT designs and uncertainties", diagnostics.diagnostics, ()),
            ("field variation and run position", exposure.analyze, ()),
        ):
            print("Checking", label)
            try:
                fn(base, out, rows, issues, *args)
            except (
                *sources.CATCH,
                nb.filebasedimages.ImageFileError,
                np.linalg.LinAlgError,
            ) as exc:
                issues.append([label, str(exc)])
                print("Incomplete analysis", label, str(exc))
    summary = publish.render(rows, out, issues, metadata)
    print("Results", out)
    main = [
        r
        for r in summary
        if r["analysis"] == "alignment"
        and r["region"] == "brain"
        and r["metric"] == "boundary_rank"
        and r["comparison"] == "D-A"
        and r["participant"] == "pooled"
    ]
    require(
        main and main[0]["observations"] == 56,
        "Incomplete common-image comparison. Check issues.json.",
    )
    if issues:
        print("Partial results. Check issues.json for", len(issues), "exceptions.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    status = sub.add_parser("status", help="read-only inventory of sibling study checkouts")
    status.add_argument("--json", action="store_true", help="include every outstanding job name")
    score = sub.add_parser(
        "run", help="score the frozen matched runs, using verified products only"
    )
    score.add_argument(
        "--extended",
        action="store_true",
        help="also analyze regions, fields, motion, native FEAT and G",
    )
    score.add_argument(
        "--atlas-affine",
        action="store_true",
        help="allow an anatomy-only FLIRT fit if a matching atlas warp is unavailable",
    )
    args = parser.parse_args()
    if args.command == "status":
        snapshot = sources.inventory()
        if args.json:
            print(json.dumps(snapshot, indent=2))
        else:
            sources.display(snapshot)
    else:
        require(not args.atlas_affine or args.extended, "--atlas-affine requires --extended")
        run(args.extended, args.atlas_affine)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError, RuntimeError) as exc:
        sys.exit(f"Night Owls validation stopped. {exc}")
