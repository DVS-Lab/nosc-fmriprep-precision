# Shared Reward task-map reproducibility

This add-on tests whether the preprocessing options change the reproducibility of task effects across visits. It uses the [original Night Owls model](../analysis/sharedreward/upstream/README.md) at `ec5197e`. It reads the cohort checkout and writes only to a separate analysis checkout. The cohort and pilot runners do not need updates. In particular, changing HEAD in the cohort checkout while the G recovery waits could prevent that handoff.

## Linux2

Start from the parent directory on the first launch. Leave the existing pilot and cohort checkouts in place.

```bash
cd /ZPOOL/data/projects &&
git clone --depth 1 https://github.com/DVS-Lab/nosc-fmriprep-precision.git nosc-sharedreward &&
cd nosc-sharedreward &&
./sharedreward launch
```

The command checks the host FSL installation, cohort signatures, input inventory and available full jobs. It detaches with its own lock and log. It can start while fMRIPrep is running and picks up additional full jobs as their receipts validate. The first fit runs alone. Then up to two run models run concurrently by default. For an idle add-on, `./sharedreward launch --jobs 4` allows up to four. The process asks for low scheduling priority, limits OpenMP and BLAS threads to one, and checks reported load, available RAM and disk before each batch. It leaves 16 CPUs, 24 GiB RAM and 800 GiB disk for other work. Each single-core FSL model gets an admission estimate of 2 GiB RAM and 8 GiB disk. At the next idle launch, the runner checks existing fits in the same results directory.

The sibling checkout supplies the Python environment selected during cohort setup. For a nonstandard location, set `NOSC_COHORT_ROOT` to the cohort checkout and, if needed, `NOSC_PYTHON` to its Python executable. Use the full host FSL distribution, including FEAT, FILM, BET and fsl_sub. The launcher searches FSLDIR, /usr/local/fsl, /opt/fsl, ~/fsl and PATH. A local shell configuration keeps FEAT synchronous. Confirm setup with `./sharedreward check`. The offline command `./sharedreward plan` needs only the project Python dependencies.

```bash
cd /ZPOOL/data/projects/nosc-sharedreward
./sharedreward status
tail -n 12 "$(./sharedreward log)"
qc=$(./sharedreward results)
cat "$qc/report.md"
```

The process stops after all available work once neither the cohort nor its recovery holds a lock. Three consecutive fit errors stop admission. If more stages become available later, or after addressing a failure, repeat `./sharedreward launch` in the existing analysis checkout. A repeat launch verifies required products and input identities before skipping completed fits. Each attempt has a fresh directory. The G handoff preserves the identity of imported A–F products. A different model or software identity gets a distinct output directory. Keep both checkouts in place.

Full FEAT directories, event and nuisance designs, validation records, logs and summaries stay under the analysis checkout's ignored `.nosc/sharedreward/` directory. FEAT can consume considerable storage including 4D intermediates. No preprocessing or task files are deleted by this add-on. Review incremental `qc/report.md`, `qc/summary.tsv`, `qc/pairs.tsv` and `qc/contrasts.tsv` locally. The adjacent private `jobs.tsv` shows pending and failed fits and timing flags. Avoid publishing raw FEAT reports, event files, images or private receipts.

## Model and interpretation

- The planned sample has 90 Shared Reward runs across 45 visits in four participants, up to 630 run fits for A–G. The 48 runs needed for held-out comparisons get priority within the available jobs. Acquisition timing comes from the canonical per-run events TSV verified against the frozen source. All 90 files match the original Night Owls repository. Model inputs are the verified, optimally combined, T1w-space BOLD series and accompanying fMRIPrep confounds. E and F require confirmed exclusion of held-out intensities from the subject template.
- The original unsmoothed first-level activation model has ten event positions, double-gamma convolution, no temporal derivatives, prewhitening and 15 contrasts. Each observed event has unit height and its original duration. Absent missed-response regressors use FEAT empty EVs. Cosines, nonsteady-state indicators, six motion estimates, the first six aCompCor components and FD follow the original fMRIPrep-only model. The workflow retains the volumes and models the initial transients. There is no additional DVARS censoring, spatial smoothing, normalization to MNI, tedana regression or FEAT registration. Nuisance values such as aCompCor can vary across pipelines.
- At 1.615 s per frame, 89 runs have 265 frames. Sub-104 session 04 run 1 has 255. With acquisition time zero unchanged, three recorded onsets fall beyond its observed duration. The design excludes them and flags this exploratory fit. The missing frame locations are uncertain. This run is outside all planned test–training pairs. Five sub-103 runs have a final event extending slightly beyond acquisition. They retain its original duration. Each `timing.json` records the applicable cases.
- The primary outcome uses COPE14, the stranger reward-minus-punishment contrast minus the corresponding computer contrast. COPE11 is a secondary check summing reward minus punishment across partners. These are unthresholded effect maps. The original Mattoni retest code uses smoothed MNI-space extractions. This adaptation measures within-person spatial pattern similarity in T1w space. Its results do not estimate the published ROI ICC or establish accuracy.
- Pair sessions 02 with 01, 07 with 06 and 11 with 10 within the same participant and run number. These are the nearest training sessions with earlier visits breaking ties. The analysis reports missing pairs without substituting visits. At most 24 pairs per comparison contribute. For each condition, compute Pearson r inside the intersection of both FEAT masks and the common anatomical mask. For differences such as D−A, recompute both correlations over exactly the same four-map intersection. Consequently the paired differences can differ from subtraction of standalone scores. Registration grids must agree. The anatomical mask uses nearest-neighbor resampling. No further COPE interpolation is applied.
- Across conditions require the same event identity, frame count, nonsteady-state indices, motion estimates and motion reference geometry for both visits. Report support size and coverage alongside spatial r. Aggregate paired differences first within held-out visit, then within participant, then across participants using medians. The four people are independent descriptive units. A session held out of template fitting can still share anatomy with training visits. Do not infer functional improvement from these scores alone.

## Local validation

Use `python -m unittest discover -s tests -p 'test_sharedreward*.py' -v`. The FEAT design test runs when feat_model is available. Tests cover empty events, timing boundaries, stale inputs, handoff identity, unmatched frames, masks, grids, pairing, participant weighting and missing data. Local synthetic checks do not measure the participants' task responses.
