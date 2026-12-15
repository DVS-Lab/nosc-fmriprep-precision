# Night Owls fMRIPrep precision experiment

**[Final results and interpretation](publication/closeout/README.md)** · Across all four participants, the corrected BOLD average scored higher than the separate reference on different time points. Registration and scoring still use the same anatomical boundary. Reward measurements showed no consistent reduction in run-to-run variability.

The [Mattoni retest replication](publication/retest/README.md) separates between-person variance, visit effects and paired-run variability in the archived reward data. The [matched registration analysis](docs/retest.md) reads the existing A–F task maps and evaluates the separate D versus G workflow for Shared Reward.

The [split-run follow-up](docs/split-reference.md) tests whether the effect of averaging 1 to 100 corrected BOLD volumes persists when registration and evaluation use different parts of each run. It reuses saved echoes and anatomy in a separate checkout.

The [reviewed results and OHBM text](publication/README.md), [MEDIC reference figure](publication/boldref.png) and [illustrated report](publication/Night-Owls-validation.pdf) cover all 56 common-image comparisons and all 24 pairs per task. [Final validation and Linux2 commands](docs/validation.md) cover read-only execution checks, matched anatomical alignment, functional repeatability, and the aCompCor comparison using existing derivatives.

This experiment compares four ways to build a distortion-corrected BOLD registration reference and two registration targets in fMRIPrep 26.0.0rc1. A seventh condition reproduces the lab's static first-field workflow. Both presets use volumetric FSL BBR with `--fs-no-reconall`. [Protocol and QC definitions](docs/methods.md) · [Cohort design, resources and recovery](docs/cohort.md)

The [full cohort](config/cohort.json) acquires all 203 four-echo functional runs and 44 T1w images from [ds006707 v1.1.3](https://openneuro.org/datasets/ds006707/versions/1.1.3). The matched A–G analysis retains 201 runs across all four participants and all 45 functional visits. The [frozen run table](manifests/cohort-runs.tsv) records the two exceptions and the 56 held-out runs. No comparative outcomes informed the selection.

## Rerun the spatial comparison with verified magnitude references

Use a new sibling checkout for this analysis. Leave the original cohort, queued G recovery and Shared Reward jobs at their existing revisions. The original cohort commands retain the original lookup for reproducibility. The dedicated rerun applies the [SBRef selection and source checks](docs/sbref.md) across all 201 eligible runs.

```bash
cd /ZPOOL/data/projects &&
git clone --depth 1 https://github.com/DVS-Lab/nosc-fmriprep-precision.git nosc-sbref &&
cd nosc-sbref &&
./code/setup-linux2 &&
./nosc sbref launch
```

The supervisor detaches. Run `./nosc sbref status`, `tail -n 20 "$(./nosc sbref log)"` and `./nosc sbref results` in the new directory. To restart an interrupted rerun use `./nosc sbref resume`.

## Corrected registration comparisons and L1stats

[Run the common-image analysis and L1stats](docs/l1stats.md) in a separate sibling checkout. It reads the original full-A native echoes and the corrected SBRef registrations, fits Shared Reward and optionally MID once per run and nuisance model, and applies A–F to the same images. It does not launch fMRIPrep.

```bash
cd /ZPOOL/data/projects &&
git clone --depth 1 https://github.com/DVS-Lab/nosc-fmriprep-precision.git nosc-l1stats &&
cd nosc-l1stats &&
./l1stats launch --mid --sensitivity
```

Use `./l1stats status` and `./l1stats results` in the new checkout. The sensitivity model adds six aCompCor components after the primary motion and cosine model.

## Original Shared Reward task maps

[Run the Shared Reward analysis](docs/sharedreward.md) from a separate checkout. It uses the original Night Owls first-level FEAT model and checks within-person task-map reproducibility across visits as verified full outputs arrive. Keep a cohort waiting for G recovery at its current revision.

## Recover the December 12 cohort's static condition

If cohort `0fa5c2987aea3ce6` reported `G frame-zero extraction mismatch` for all 201 runs, use this block once in its Linux2 checkout. The detached recovery waits for the existing supervisor to finish. Leave the pilot and running jobs alone.

```bash
cd /ZPOOL/data/projects/nosc-fmriprep-precision-cohort &&
git pull --ff-only origin main &&
./nosc cohort recover-g --queue
```

Use `./nosc cohort recover-g --check` for a read-only test of the saved fieldmaps. The queue command includes that test. After queuing, use `./nosc cohort status` and `tail -n 20 "$(./nosc cohort log)"`. The queue keeps monitoring the original jobs until it has reverified and imported their completed receipts. [How the recovery protects existing results](docs/cohort.md#static-fieldmap-recovery)

## Launch the cohort alongside the pilot

Leave the original pilot checkout and its supervisor alone. On Linux2, create a sibling checkout **once**. This block stops if the new directory already exists. The detached supervisor checks the image and frozen catalog, then starts acquisition and processing. Extra capacity is shared with the active pilot.

```bash
(
  set -eu
  cd /ZPOOL/data/projects
  project=nosc-fmriprep-precision-cohort
  test ! -e "$project"
  git clone --branch main https://github.com/DVS-Lab/nosc-fmriprep-precision.git "$project"
  cd "$project"
  ./code/setup-linux2
  ./nosc cohort dry-run > .nosc/cohort-plan.txt
  ./nosc cohort launch
  tail -n 20 "$(./nosc cohort log)"
)
```

Use the new directory for every cohort command. The monitor reports actual host CPU, cohort cores, available memory, active stages, reasons for waiting, and allocated storage. Admission is capped at 10 jobs, 104 CPUs and 140 GiB with separate host reserves. The scheduler samples every 15 seconds or on completion. A single registration may use four threads.

```bash
cd /ZPOOL/data/projects/nosc-fmriprep-precision-cohort
./nosc cohort status | grep -v ' pending '
./nosc cohort utilization
./nosc cohort scratch
tail -n 40 -F "$(./nosc cohort log)"
```

`Ctrl-C` stops the log viewer. For live samples use `watch -n 15 ./nosc cohort utilization`. For a stage log use `tail -n 40 "$(./nosc cohort log --job 103.smoke)"`. To reduce concurrency for competing workloads, run `./nosc cohort tune --jobs 8 --max-cpus 96 --max-memory-gib 128`. Restore the initial limits with `./nosc cohort tune --jobs 10 --max-cpus 104 --max-memory-gib 140`. Changes affect subsequent admissions and persist across restarts. Once idle, `./nosc cohort resume` checks receipts and restarts outstanding work. `./nosc cohort resume --only 104.spatial-E` targets a stage and its prerequisites.

`./nosc cohort status` prints the results directory under `results/cohort-<signature>/`. Review `qc/report.md`, `qc/summary.tsv`, `qc/omissions.tsv` and `qc/jobs.tsv` there as results arrive. `./nosc cohort summarize` rebuilds the report when needed. `./nosc cohort review` lists the proposed compact snapshot. After inspecting it, `./nosc cohort stage-results` checks its digests and stages only the listed files. Private overlays stay outside Git.

**The cohort automatically clears verified scratch.** A successful minimal job waits for spatial QC, and a successful full job waits for temporal QC. The runner checks its own generation and downstream receipts and archives diagnostic logs before clearing intermediates. It leaves the pilot, active or failed attempts, project `work/`, sources, BIDS views, derivatives and QC intact. `./nosc cohort scratch` is a read-only inspection. See the [cleanup rules and space estimates](docs/cohort.md#automatic-scratch-cleanup).

### Fetch images while waiting for memory

If the cohort reports zero active jobs and a memory wait after preflight, run `./nosc cohort prefetch` in the **cohort** checkout. This optional detached helper streams up to four missing NIfTI files at once, starting with T1w images. It leaves existing and pilot files for the normal workflow. It checks the pinned annex identifiers and publishes verified files without replacing existing paths. At the first observation of a running cohort job it yields to the supervisor. A skipped launch is normal if the cohort has already started. Use `tail -n 15 "$(./nosc cohort prefetch --log)"` to inspect the separate log after launch.

Prefetch pauses new batches below 40 GiB available memory, below 704 GiB free disk or under CPU pressure with the default settings. It runs at reduced CPU priority. It creates no job completion receipts and leaves fMRIPrep admission limits unchanged. The supervisor checks all payloads again during acquisition.

## Eight-run regression pilot

The checked-in selection contains participant 103, two T1w scans and eight four-echo task runs, split evenly between MID and Shared Reward. Session 01 contributes to the shared BOLD template. Session 02 supplies the intensity-held-out runs. The selected inputs total 8.03 GiB. The pinned inventory has four participants, 47 acquired sessions, 45 sessions with BOLD and 203 runs. [Selection](manifests/selection.tsv) · [Session inventory](manifests/sessions.tsv) · [Snapshot](manifests/snapshot.json) · [OpenNeuro v1.1.3](https://openneuro.org/datasets/ds006707/versions/1.1.3)

### Start a fresh pilot on Linux2

Use the following block only for a fresh or idle pilot checkout. Updating code changes the analysis signature. Keep an active pilot at its current revision during cohort launch. The setup checks the checkout's origin and branch, reuses the shared Python if its QC libraries are available, and starts the supervisor in a detached session.

```bash
(
  set -eu
  project=/ZPOOL/data/projects/nosc-fmriprep-precision
  url=https://github.com/DVS-Lab/nosc-fmriprep-precision.git
  if [ ! -e "$project/.git" ]; then
    git clone --branch main "$url" "$project"
  fi
  cd "$project"
  case "$(git remote get-url origin)" in
    "$url"|"${url%.git}"|git@github.com:DVS-Lab/nosc-fmriprep-precision.git) ;;
    *) echo "Unexpected Git origin" >&2; exit 1 ;;
  esac
  [ "$(git branch --show-current)" = main ] || { echo "Expected branch main" >&2; exit 1; }
  git pull --ff-only origin main
  ./code/setup-linux2
  ./nosc dry-run
  ./nosc preflight
  ./nosc launch
  ./nosc status
)
```

`dry-run` prints the graph and representative release arguments offline. `preflight` checks the pinned Git tree, input identities and NIfTI headers, actual image SHA-256 and versions, CLI, license, TemplateFlow assets and bind paths. It shows the observed resource headroom and a disk estimate. The runner repeats preflight using its cached header and image receipts. It checks the full payload digests as it acquires inputs.

| Linux2 prerequisite | Default |
|---|---|
| Container | `/ZPOOL/data/tools/fmriprep-26.0.0rc1.simg` |
| Readable FreeSurfer license | `/ZPOOL/data/tools/licenses/fs_license.txt` |
| Readable TemplateFlow cache | `/ZPOOL/data/tools/templateflow` |
| Private scratch | `/ZPOOL/data/scratch/nosc-fmriprep-precision` |
| Host programs | Git, Apptainer, GNU cp and Python 3.9+ with NumPy, SciPy, nibabel and Matplotlib |
| Network for uncached inputs | Public GitHub metadata and versioned OpenNeuro S3 objects |
| Heavy-job budget | Up to four concurrent jobs, 24 CPUs and 32 GiB per job, four OpenMP threads per node |
| Headroom | Eight CPUs, 24 GiB available RAM, 30 GiB free disk per filesystem |

The setup script can install the four host QC libraries into a project virtual environment. Set `NOSC_PYTHON` before setup to choose a particular interpreter. fMRIPrep, FreeSurfer, Warpkit and SDCflows run inside the specified image. The read-only TemplateFlow bind must resolve its cached files within the container. Preflight names any missing required asset. The private run and scratch trees grow beyond the raw subset size, particularly with multiple full conditions and retained work directories.

The preset in [config/pilot.json](config/pilot.json) lists the candidate lab data and anatomy roots. To change paths, resource budgets or an explicit future selection, copy the preset to `config/local-linux2.json`, edit that copy, and append `--config config/local-linux2.json` to **each** `./nosc` command. An alternate selection produces its own state and receipts. Rerun `preflight` and `summarize` for the intended configuration before reviewing public outputs.

### Monitor and recover the pilot

For the OHBM pilot, the shared volumetric anatomy and all A–G configurations use `--fs-no-reconall`. Functional registration uses `mri_coreg` initialization and FSL FLIRT BBR. `mri_robust_template` can still appear while the two T1w scans are aligned. Each functional stage checks that the anatomical transform records FLIRT. The preset can schedule up to 96 CPUs across independent jobs, subject to load, memory and cgroup limits. Shared anatomy, the one-run smoke test and baseline A precede the parallel reference comparisons.

To switch a running checkout from the earlier reconstruction preset, run the following block. It terminates the verified older supervisor for this project and configuration, retains the inputs and previous attempts, and starts a new generation. The new anatomy stage uses both T1w scans. The data stage verifies the existing source payloads.

```bash
cd /ZPOOL/data/projects/nosc-fmriprep-precision
git pull --ff-only origin main && ./nosc switch-pilot && ./nosc status
```

To see the current stages and recent supervisor output, use the following commands.

```bash
cd /ZPOOL/data/projects/nosc-fmriprep-precision
./nosc status
tail -n 40 "$(./nosc log)"
```

Follow the supervisor with `tail -f "$(./nosc log)"`. Once the smoke test starts, `tail -f "$(./nosc log --job 103.smoke)"` follows its container log. `Ctrl-C` exits the log viewer. The status table lists job names, failures and their log paths. When load is high, the supervisor waits for its configured CPU and memory reserves.

After preflight, `Starting 103.t1` marks the first acquisition stage. The supervisor logs local copies, direct OpenNeuro S3 downloads, retries and per-image checksum verification. The downloader uses the versioned locations and SHA-256 keys from the pinned dataset's git-annex records. DataLad installation is optional.

After an interruption or a corrected prerequisite, use the following command from the repository root. It checks completed outputs and resumes the remaining graph in a detached session.

```bash
./nosc resume
```

To retry only F and its required prerequisites, use `./nosc resume --only F` when the runner is idle. To target one stage, use its full name, for example `./nosc resume --only 103.spatial-E`. A runner lock protects concurrent launches. A failed attempt retains its log, original output and scratch tree. A new attempt uses a fresh directory. `./nosc run` runs the same graph in the foreground when interactive diagnosis is useful.

### Review pilot results

The supervisor refreshes the tables and figures after completed stages. A manual refresh evaluates the current generation. The report shows validated counts, available paired estimates, pending results and per-condition coverage.

```bash
cd /ZPOOL/data/projects/nosc-fmriprep-precision
./nosc summarize
./nosc review
less qc/report.md
```

Inspect the TSVs, manifests and available Figure 2 files printed by `review`. The exact public candidates are `manifests/{inventory,sessions,selection,inputs}.tsv`, `manifests/{snapshot,software}.json`, `qc/{metrics,motion,pairs,contrasts,jobs}.tsv`, `qc/report.md` and `figures/figure2.{png,pdf}`. Figure 1 contains anatomical overlays from individual runs and stays private under the study's `.nosc/` directory. The raw BIDS views, local overrides, container commands, individual images and logs also stay local.

After reviewing the candidates, publish the selected snapshot explicitly. If files changed during review, run `review` again and inspect the updated versions.

```bash
(
  set -eu
  ./nosc stage-results
  git diff --cached --stat
  git diff --cached --check
  git commit -m "Add reviewed Night Owls pilot QC"
  git push origin main
)
```

## Verification

Run the portable suite with `python -m unittest discover -s tests -v` in an environment with the host QC libraries. It exercises the scheduler and recovery, safe BIDS staging, paired metrics, physical transform direction, anonymized review products and figure generation. Release-matched optional tests exercise the real parser, distortion-correction discovery, NiTransforms and MEDIC estimation. The Linux2 smoke stage is the first complete fMRIPrep test on acquired human data. [Local validation and Linux2 acceptance checks](docs/methods.md#verification)
