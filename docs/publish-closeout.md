# Publish a verified Night Owls result from Linux2

The [closeout](../publication/closeout/README.md) already contains the December results. No rerun is needed. The publisher works alongside a running study or after it finishes. It never launches or modifies the analysis.

## Start one publisher for an existing launch

Use an updated reporting checkout alongside the frozen study directories. Keep the original analysis checkouts at their existing revisions. The publisher uses the interpreter recorded by the cohort. A one-time setup in the projects directory is enough.

```bash
git clone --depth 1 https://github.com/DVS-Lab/nosc-fmriprep-precision.git nosc-publication
```

After starting a future study, run the corresponding line from that same projects directory. The publisher waits for the runner to release its lock, verifies the current launch and exits after publication. It also works when the runner has already finished. Each command survives logout.

```bash
nohup ./nosc-publication/publish-closeout split-reference --push >nosc-publication/publish-split.log 2>&1 </dev/null &
nohup ./nosc-publication/publish-closeout retest --push >nosc-publication/publish-retest.log 2>&1 </dev/null &
```

For a local export only, omit `--push`. Set `NOSC_PROJECTS` to the directory containing the study checkouts if the reporting checkout is elsewhere. Set `NOSC_PYTHON` to override the recorded Python interpreter. The logs stay local. No background service is installed.

## What goes to GitHub

- **Split reference** requires the final verified state and receipt, all 56 matched runs, 672 transforms, both directions at all six sizes, matching source and product records and reconstructed scores. The only exports are `split-final.tsv` and `split-audit.tsv`. They include medians, ranges of participant medians, units, denominators, revision, minimum frame gap and minimum shared boundary coverage.
- **Retest** requires both A–F and D/G receipts, matching task observations, archived motion and exact exclusions, table and auxiliary Z hashes, report agreement with the full estimates, and paired changes checked against the source estimates. It exports `reported-af.tsv`, `reported-dg.tsv`, `retest-deltas.tsv` and `retest-audit.tsv`. Individual direction counts are for the primary models only. The per-person estimates stay private.

The [publisher](../publication/closeout/publish.py) first writes the checked tables under ignored `review/closeout/`. The [schema checks](../publication/closeout/reconcile.py) reject additional paths or columns, free text, incomplete coverage and inconsistent results. No raw images, study IDs, source paths, figures, receipts or logs are staged.

With `--push`, a temporary clean clone of the fixed GitHub repository receives only those tables. An exact match to the reviewed results or a previous snapshot produces no commit. New results go under `publication/closeout/runs/<study>-<content hash>/` on `main`. The publisher checks the complete commit diff and its contents before a normal fast-forward push, then checks the remote revision. The reviewed interpretation stays intact.

## If publication stops

A missing receipt, failed verification or changed launch stops publication. Use the study's existing status command for diagnostics. The publisher never substitutes an older run. A Git commit requires a configured Git identity and a push requires existing noninteractive write access to GitHub. If the remote branch moves during publication, the publisher retries once from the new tip. If the push still fails or authentication is unavailable, the verified local export remains available. Rerun just the publisher for the same launch. It starts from the latest main branch and never forces a push.
