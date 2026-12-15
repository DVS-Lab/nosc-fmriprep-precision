# Night Owls storage after closeout

Keep the private study checkouts under `/ZPOOL/data/projects` intact. The disposable files are intermediates of successful preprocessing jobs under `/ZPOOL/data/scratch/nosc-fmriprep-precision`. Much of the cohort scratch was already removed automatically after downstream QC. A small eligible total is possible.

## What to retain

| Goal | Keep |
|---|---|
| Check the published numbers | The Git history, manifests, configuration and `publication/` tables, including the [final closeout](../publication/closeout/README.md). Run `python3 publication/closeout/reconcile.py` from a checkout to check the public summaries. |
| Verify the private evidence | Keep `nosc-split-reference/.nosc/split-reference/` including `work/`, input identities, frame selections, masks, all 672 transforms, scores and reports. Keep `nosc-retest/.nosc/retest/` including the original script, motion archive, signature and ROI assets, extraction records, auxiliary Z maps, estimates and sensitivity tables. Keep the validation and final review folders, launches, software records, logs and receipts. |
| Recreate task estimates or evaluate registrations again | Keep `nosc-l1stats/.nosc/l1stats/` and `nosc-sharedreward/.nosc/sharedreward/` with native and projected maps, FEAT products, masks, events, designs, nuisance models and verification records. Keep the anatomy, corrected echoes, motion and distortion products, registrations and QC from the pilot, original cohort, G recovery and corrected SBRef runs. Reused records point back to the original outputs. |
| Rebuild from raw data | Keep the frozen OpenNeuro ds006707 v1.1.3 inputs and source catalog, BIDS views, original checkouts and revisions, preprocessing configurations, software hashes, fMRIPrep 26.0.0rc1 image, TemplateFlow resources and the recorded Python, FSL and other software environments. A fresh run may give small numerical differences. |

Back up the private project trees, including hidden `.nosc/`, `work/`, `bids_source/`, `bids/`, `derivatives/`, `results/`, QC, `review/` and `scratch-history/` where present. Preserve absolute paths on restore, link relationships and nanosecond modification times. Job receipts check paths, sizes and timestamps. Keep private material out of Git. The raw source and the private receipts are separate from the public summaries.

**Keep the failed G attempts.** The original [G diagnostic](../code/recover_g.py) reads the old uncompressed fieldmaps from scratch to verify why the frame-zero check failed. The recovered G results use their own successful outputs. The original failure check is separate from verifying the published results.

## Clean from a fresh Linux2 checkout

Use the original study account. This first block previews the candidates. It leaves the study checkouts at their frozen commits.

```bash
cd /ZPOOL/data/projects &&
d=$(mktemp -d "$PWD/nosc-cleanup-XXXXXX") &&
git clone -q --depth 1 --branch main https://github.com/DVS-Lab/nosc-fmriprep-precision.git "$d" &&
cd "$d" &&
./clean-scratch --pilot-images
```

From that same fresh checkout, apply the cleanup with

```bash
./clean-scratch --pilot-images --apply
```

The [cleanup command](../publication/closeout/cleanup.py) holds the existing runner locks and stops if a study is active. When there are eligible files, it compares all six final tables byte for byte with fresh in-memory exports from the private receipts before and after removal. It never launches processing or publishes anything.

- For the original cohort, recovered G and corrected SBRef, the [existing cleanup rules](cohort.md#automatic-scratch-cleanup) require a matching ownership marker, checked outputs and downstream success. Diagnostic archives and cleanup records go to the original private scratch history.
- The earlier eight-run pilot predates those markers. The optional `--pilot-images` flag covers only the pinned volumetric pilot. It selects regular, single-link NIfTI files from the subject's fMRIPrep work tree, written during a verified successful attempt. It checks the original job log path, derivative identity, dependencies and downstream receipts. Reports, logs, transform matrices, linked files, other generations and directories remain. Omit the flag to leave the pilot alone.
- The command leaves failed, interrupted and unrecognized attempts in place. Cleared intermediates would need to be regenerated for node-level debugging. Never delete the parent scratch directory or any project's `work/` directory as a shortcut.

The private inventory is stored in the fresh checkout under `review/cleanup/`. A final `PASS` confirms that both exports still match. A `started` record alone means cleanup may be partial. Inspect the last console output before retrying. A second run rechecks what remains. If there are no eligible files the command exits with `No changes.` Pool free-space changes can differ from the eligible allocation because of compression, snapshots and concurrent activity.
