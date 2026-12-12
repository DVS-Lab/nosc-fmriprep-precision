# Night Owls fMRIPrep precision pilot

This experiment compares four ways to build a distortion-corrected BOLD registration reference and two registration targets in fMRIPrep 26.0.0rc1. A seventh condition reproduces the lab's static first-field workflow. A single Linux2 launch acquires the frozen subset, builds the common anatomy, runs a one-run dynamic smoke test and produces spatial and temporal QC as comparisons finish. [Protocol and QC definitions](docs/methods.md)

The checked-in selection contains participant 103, two T1w scans and eight four-echo task runs, split evenly between MID and Shared Reward. Session 01 contributes to the shared BOLD template. Session 02 supplies the intensity-held-out runs. The selected inputs total 8.03 GiB. The pinned inventory has four participants, 47 acquired sessions, 45 sessions with BOLD and 203 runs. [Selection](manifests/selection.tsv) · [Session inventory](manifests/sessions.tsv) · [Snapshot](manifests/snapshot.json) · [OpenNeuro v1.1.3](https://openneuro.org/datasets/ds006707/versions/1.1.3)

## Start on Linux2

Paste the block in a Bash-compatible shell. It checks the existing checkout's origin and branch before a fast-forward update, reuses the shared Python if its QC libraries are available, and starts the supervisor in a detached session. The terminal can close after the launch prints its PID and log path.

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

## Check progress and recover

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

## Review results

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
