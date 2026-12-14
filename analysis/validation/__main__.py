"""Private derivative-only validation, launched from a fresh sibling checkout."""

import argparse
import json
import os
import sys

from analysis.transfer import inputs
from noscflow.config import ROOT, checksum, require, timestamp
from . import maps, publish, sources


def run():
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
        revision=sources.revision(ROOT),
        cohort=inputs.ORIGINAL,
        corrected=inputs.SBREF,
        l1stats=base.name,
        inventory_sha256=checksum(inputs.MANIFEST),
        software_sha256=checksum(base / "software.json"),
    )
    rows, issues = [], []
    maps.run_pairs(base, rows, issues)
    summary = publish.render(rows, out, issues, metadata)
    print("Results", out)
    main = [
        r
        for r in summary
        if r["analysis"] == "alignment"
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
    sub.add_parser("run", help="score the frozen matched runs, using verified products only")
    args = parser.parse_args()
    if args.command == "status":
        snapshot = sources.inventory()
        if args.json:
            print(json.dumps(snapshot, indent=2))
        else:
            sources.display(snapshot)
    else:
        run()


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError, RuntimeError) as exc:
        sys.exit(f"Night Owls validation stopped. {exc}")
