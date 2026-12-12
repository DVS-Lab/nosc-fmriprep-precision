# Comparing registrations on the same functional data

This analysis asks whether a registration makes the same person's functional measurements more repeatable across visits. Every registration receives exactly the same mean image or fitted task effect for a given run. Changes in the appearance of the registration reference itself cannot directly drive this score.

## Linux2 launch

Keep all running checkouts at their current revisions. This detached process reads the original cohort and the corrected SBRef checkout. It has its own lock, logs, attempts and results. The earlier Shared Reward analysis can continue independently. Start in a **new sibling checkout**.

```bash
cd /ZPOOL/data/projects &&
git clone --depth 1 https://github.com/DVS-Lab/nosc-fmriprep-precision.git nosc-l1stats &&
cd nosc-l1stats &&
./l1stats launch --mid --sensitivity
```

The default includes all 201 mean images, 90 Shared Reward fits and A–F projections. The command above also requests 89 monetary incentive delay (MID) fits and the paired aCompCor check for both tasks. This gives 179 primary fits and 179 sensitivity fits. Each run needs only one optimal combination. The 48 Shared Reward runs in the prespecified comparisons come first among model fits. Matched MID runs follow, then the additional runs. The simpler model takes priority over the sensitivity model. Lightweight jobs continue alongside fits as memory permits.

- `./l1stats plan --mid --sensitivity` lists the workload offline. `./l1stats check --mid --sensitivity` checks Linux2 inputs, software and availability. Launch runs these checks as well. Some registrations can still be pending.
- The launcher reads the Python environment selected in the cohort checkout and uses local FEAT and the same Apptainer image as the cohort. For other locations set `NOSC_COHORT_ROOT`, `NOSC_SBREF_ROOT`, `NOSC_PYTHON` or `FSLDIR`.
- `--jobs 2` is the default fit limit after the first successful primary fit. The runner allows one to four single-core fits plus up to two workers for mean images and projections. It leaves 16 CPUs, 24 GiB RAM and 800 GiB disk for other work. It budgets 2 GiB RAM for each FSL fit with a verified combined image or an echo-2 input. A run that still needs four-echo combination gets 12 GiB for that worker. Each new fit has a separate 12 GiB disk allowance. A mean image or projection uses 2 GiB each of RAM and disk.
- The worker count is set at launch. A running supervisor keeps its current settings. At the next idle launch, `./l1stats launch --jobs 4 --mid --sensitivity` resumes the same models with up to four fits. The scheduling update preserves the result directory and revalidates the existing combination, fit and projection receipts.
- `--series echo2` is an explicit alternative task experiment using the second echo alone, with a separate results identity. Failed combination never triggers a silent switch of signal.
- To resume, repeat the same launch in the existing idle checkout. Missing sources, changed dependencies and failed attempts are visible in `jobs.tsv`. Three consecutive errors pause further work of that type. A primary pause also pauses new sensitivity fits. Preprocessing files, prior fits and failed attempts are retained.

```bash
cd /ZPOOL/data/projects/nosc-l1stats
./l1stats status
tail -n 12 "$(./l1stats log)"
q=$(./l1stats results)
cat "$q/report.md"
cat "$q/nuisance.md"   # with --sensitivity
```

Results update incrementally. The supervisor revisits pending registrations while the SBRef runner holds its lock. It exits incomplete if verified inputs remain unavailable after upstream processing stops. Restart after resolving the cause. Private files under `.nosc/l1stats/` include images, FEAT directories, receipts, design matrices, timing and model diagnostics. Review only aggregate summaries for possible sharing.

## What changes across registrations

The full-A outputs of the original cohort (`0fa5c2987aea3ce6`) supply the run-space echoes. In [the tagged fMRIPrep workflow](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/workflows/bold/fit.py#L987-L1079), these individual echoes have already received motion and dynamic field correction. Each is on the run grid before registration to anatomy. Our analysis never unwarps the series again or uses an old T1w-space image as a native input.

The [corrected SBRef analysis](sbref.md) (`edd7a04a9d15d4cc`) supplies the spatial transforms for all six methods. We require verified magnitude SBRefs for A, B, C and E, the audited corrected-BOLD controls for D and F, and verified template exclusions for E and F. We check the acquisition, motion, head-motion reference, dynamic field, run grid and frame count. A changed registration can regenerate the corresponding projection without refitting the native model. Static G changes the time-series correction and cannot use this comparison.

| Difference | What changes |
|---|---|
| E minus A | Participant BOLD template versus direct registration with the mean-field SBRef |
| F minus D | Same template comparison with averages of individually corrected BOLD volumes |
| B minus A | First field after initial transients versus mean field for SBRef correction |
| C minus A | Early low-motion average versus mean field for SBRef correction |
| D minus A, F minus E | Corrected BOLD average versus mean-field SBRef at each registration level |

The mean-image analysis averages echo 2 after excluding initial nonsteady frames, restricting support to positive means and nonzero temporal range. It uses no SBRef voxel intensities. It shares acquisitions and corrections with registration, including the BOLD volumes used in the D/F references. Only the designated evaluation visits are withheld from the BOLD template intensities. The common anatomical template uses all eligible T1w acquisitions.

For the task analysis we run [the optimal combination step](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/workflows/bold/t2s.py) once per run. The earlier job saved individual native echoes and a T1w-space combined series. We use the four saved native echoes, acquisition-specific echo times, fixed full-A mask dilated by two voxels, initial-frame exclusions for T2* estimation and the same image's `t2smap` curve fit with interpolation of failures. No ICA denoising is performed. The original full-A mask stays fixed for this comparison. This design isolates registration effects. Fitting in run space and transforming effect maps may give different results from fitting separately resampled time series, particularly with voxelwise prewhitening and different masks.

## First-level models

Each unsmoothed native fit uses FSL FEAT and FILM prewhitening, the recorded event onsets and durations, unit amplitudes, a double-gamma response, no temporal derivatives, no FEAT registration and no extra temporal filtering. The frozen [Night Owls Shared Reward model](../analysis/sharedreward/upstream/README.md) retains its ten event positions and 15 contrasts. The [MID template](https://github.com/DVS-Lab/night-owls/blob/ec5197ed1dbf74717497ce69452974f096246dc7/templates/L1_task-mid_model-1_type-act.fsf) and [license](../analysis/transfer/upstream/LICENSE) come from the same revision. MID uses six anticipation and feedback regressors and ten contrasts.

- **Primary model** includes three translations, three rotations and the run's fMRIPrep discrete cosine basis. Individual indicators absorb nonsteady initial volumes, preserving the acquisition time origin. There are no motion expansions, framewise-displacement regressor, high-motion censoring or aCompCor terms.
- **Sensitivity model** adds only the first six full-A aCompCor regressors. Holding the task signals, time points, motion, drift and registrations fixed allows a direct test of their effect. The earlier Shared Reward workflow also used framewise displacement and a different spatial workflow, so comparing its results with this primary model would confound those changes.
- **Diagnostics** verify regressor values in the actual design, rank accounting for empty missed-response columns, and estimability and weights for every contrast. The COPE columns in the private `jobs.tsv` show unwhitened contrast variance ratios relative to a task-only design. Ratios reflect design overlap and do not account for any reduction in residual noise. Check timing warnings and the full `timing.json`. Shortened sub-104 session 04 run 1 acquisitions fall outside the matched pairs. We keep the recorded time origin, flag and exclude onsets beyond the acquisition, and retain full durations of partially observed events.

The primary Shared Reward map is the stranger versus computer difference in reward minus punishment (COPE14). COPE11 sums reward minus punishment across partners. MID COPE7 measures reward minus neutral anticipation. MID COPE8 sums positive minus negative feedback across both incentive types.

## Interpretation and outputs

We compose the physical transforms into one T1w-to-run sampling transform per condition and interpolate each native 3D image once onto a common 3 mm anatomical grid. Only voxels with full interpolation support within the anatomical mask contribute. The reference comparisons use 56 matched run pairs, with 24 pairs for each task effect, across 12 evaluation visits and four people. Matching uses the nearest training visit with the same task and run number, breaking ties toward the earlier visit. Missing runs stay missing.

For each paired difference we recompute both spatial Pearson correlations over the same four-image intersection. We take medians within evaluation visit, then participant, then across participants. Inspect each participant and the voxel coverage. Repeatability can change with interpolation, smoothing and noise and cannot demonstrate absolute anatomical accuracy or a gain in neural specificity.

- `report.md`, `summary.tsv`, `contrasts.tsv` and `pairs.tsv` cover the primary registration comparisons. The sensitivity model has corresponding outputs in `acompcor/`.
- `nuisance.md`, `nuisance-summary.tsv` and `nuisance-pairs.tsv` compare the two fits for each fixed registration. Positive change means higher spatial repeatability with added components. Keep the simpler model primary regardless of the observed direction.
- `../jobs.tsv` relative to the report directory lists missing stages, errors and design diagnostics. A completed native fit can have fewer than six projections while registrations are pending.

For local tests use `python -m unittest discover -s tests -p 'test_transfer*.py' -v`. Setting `NOSC_NATIVE_INTEGRATION=1` also exercises host t2smap 26.1.0 and FSL on synthetic images, replacing container paths only. The Linux2 launch checks the actual dataset and container.
