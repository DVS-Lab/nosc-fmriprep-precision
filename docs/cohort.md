# Cohort protocol and Linux2 operations

Use the [cohort launch block](../README.md#launch-the-cohort-alongside-the-pilot) in a fresh sibling checkout. Keep the original pilot at its running revision. The [A–G definitions and endpoints](methods.md#conditions-and-order) apply to both selections.

## Frozen inputs

The dataset is [OpenNeuro ds006707 1.1.3](https://github.com/OpenNeuroDatasets/ds006707/tree/1.1.3) at `074006f84c14043d9065d03bca6a665e701e483b`. We found 47 acquired visits. Sessions 04 and 05 of 101 have no BOLD. Session 05 of 104 contributes its functional runs using the shared 11-acquisition anatomy. The [run manifest](../manifests/cohort-runs.tsv) gives echo times, repetition time, geometry, readout, encoding direction and frame counts. The [configuration](../config/cohort.json) freezes the selection independently of the results.

| Participant | Functional visits | T1w | Acquired runs | Template training | Evaluation | Matched total |
|---|---:|---:|---:|---:|---:|---:|
| 101 | 9 | 9 | 41 | 25 | 14 | 39 |
| 103 | 12 | 12 | 54 | 40 | 14 | 54 |
| 104 | 12 | 11 | 54 | 40 | 14 | 54 |
| 105 | 12 | 12 | 54 | 40 | 14 | 54 |
| Total | 45 | 44 | 203 | 145 | 56 | 201 |

All 203 acquisitions enter source verification. The common analysis includes 89 MID, 90 Shared Reward and 22 resting-state runs. Two acquisitions fail different criteria.

- **101, session 03, MID run 2** has 3.375 mm slice spacing. The other runs have 2.970 mm. The [rc1 template check](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/utils/bids.py#L85-L137) requires matching voxel sizes to 0.001 mm across the entire subject group, including evaluation runs. [Workflow construction](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/workflows/base.py#L875-L902) enforces this for E and F. We keep the same acquisitions for A–G to avoid changing the sample or introducing a custom interpolation step.
- **101, session 09, rest run 1** has 357 magnitude and 338 phase frames at each echo. The identity of the missing frames is unverified. Trimming either end would assume a correspondence.

Within a run, all eight BOLD parts must agree in space and frame count. Four positive increasing echo times must match between magnitude and phase. Phase units and scaled signal, PE direction, readout, TR and SBRef alignment are checked. Across runs rc1 permits varying array orientation, dimensions, PE direction and timing when all runs receive SDC and the voxel sizes match. Thirteen eligible runs use PSR storage orientation. Each run keeps its own acquisition parameters. The 44 T1w images have 1 mm isotropic voxels in two axis orders. The anatomy receipt requires a raw-to-unbiased transform for every selected T1w.

The Mac audit used the pinned Git tree, annex metadata and bounded reads of 2,480 NIfTI headers. To reproduce that check independently use `./nosc cohort audit`. It reads up to 8 KiB per image into an isolated audit directory and needs network access. It is optional for launch. Linux2 checks actual sizes and SHA-256 for the 5,190 requested objects (222.64 GiB rounded), including the two exceptions. It checks verified local sources first, then downloads missing payloads from versioned OpenNeuro S3 locations in the annex catalog. No DataLad installation is required.

## Evaluation and reporting

We prespecified visits 02, 07 and 11 for every participant to span early, middle and late visits with both tasks and two rest runs per participant. Each training magnitude is labeled `include` and each evaluation magnitude `n/a` in the staged scans table. All retained runs enter processing. E and F each build one subject template per participant from the training intensities. All sessions contribute to the T1w reference when an anatomical image exists. Both `TemplateSpace` and `TemplateData` in the generated BOLD template sidecar must match the training identifiers. A confirmed all-runs template is reported separately as descriptive. Inconsistent membership fails verification. Training and evaluation share acquisition geometry and anatomy.

For each evaluation run, compare the same participant, task and run number at the nearest available training visit by session number, breaking ties toward the earlier visit. This yields at most 56 cross-session pairs per condition. Within-session repeat pairs are secondary. Motion identities, run or pair identities and temporal retained-frame masks must match for a contrast. Each contrast uses its own available matched set. For primary estimates, take the median difference within each evaluation session, the median of those session values per participant, then the median and range across contributing participants. No significance tests use repeated measurements as independent people.

The supervisor refreshes the private overlays and public candidate tables and plots in the background as data, spatial and temporal results arrive. `./nosc cohort status` locates `results/cohort-<signature>/`. Inside that directory, `qc/report.md` contains the current methods, descriptive results, sample sizes and condition coverage. `qc/summary.tsv` includes per-person and pooled estimates. `qc/omissions.tsv` separates prespecified exclusions and stage-specific failures. `qc/contrasts.tsv` preserves individual paired differences. Figure 2 shows participant medians with a run-level motion panel. Private Figure 1 selects low- and high-motion held-out references separately per person.

## Pilot handoff and identity

Changing the configuration creates a new analysis signature. The old configuration and source files at [a1ca35d](https://github.com/DVS-Lab/nosc-fmriprep-precision/commit/a1ca35d5caca34fe703016acb630fc21734fe9bd) reproduce `4c8dd5cdf5e8ebb9`. A job requires its execution token, exact upstream generation IDs and verified file sizes and modification times. The token combines the analysis signature with software versions, registration, image hash and TemplateFlow identities. Directly accepting pilot job states under the cohort token fails.

- The sibling reads the original pilot at `/ZPOOL/data/projects/nosc-fmriprep-precision`. It can link individually checksum-verified immutable inputs from the pinned raw tree even while the pilot is running. Writable external sources are privately copied and verified. Staged views link images, write independent sidecars and use separate indices. The cohort and pilot have distinct manifests, output roots, locks, receipts and scratch generations.
- At smoke and minimal processing the importer checks completed donor generations, the audited pilot revision, matching software and processing options, per-run input hashes, private verification receipts, motion counts, field units, identifiers, grid, length and temporal variation. Only the HMC reference, motion transforms, 4-D dynamic field and its magnitude reference with sidecars may cross from the pilot. A running or stale attempt supplies no derivatives. Missing products are recomputed locally. Inspect the job log, private `reuse.json` and `qc/jobs.tsv` for confirmed reuse.
- The cohort builds four fresh unbiased anatomical references, subject BOLD templates and dependent registrations. It always uses `--fs-no-reconall` and FSL BBR. A full dynamic job may project its own verified cohort minimal registration. Other conditions can reuse only invariant products. Failed cache consumption causes one independent retry. A source omission changes the processed run set and therefore its template. A subsequent resume retries unavailable downloads and rechecks dependencies.

## Static fieldmap recovery

The original G verifier compared the fslroi float32 Hz map with a higher-precision decode of a scaled uint16 fieldmap. A float32 multiplication rounded before adding a negative intercept can cause a small absolute error near zero. The revised check verifies the three spatial dimensions, affine, finite values and first volume. For a scaled uint16 source and float32 fieldmap, each voxel must exactly equal the float32 result of either separate rounding at multiplication and addition or a single final rounding. The magnitude extraction must exactly match its first volume. Extraction, frame selection, MEDIC estimation and registration are unchanged.

For the original Linux2 cohort, `./nosc cohort recover-g --check` validates each failed fieldmap against the original first volume. The `--queue` option repeats the same check before starting a detached process. If any field fails, stop and inspect the reported run. The old failed attempts never supply inputs to a G job. A new G attempt repeats estimation and both extractions, including the previously unreached magnitude step.

The queue accepts only the original cohort signature `0fa5c2987aea3ce6` at `1d7d508` or `5b422a3` and the reviewed recovery signature `4ce90bc2e465aa6f`. It waits for the checkout's exclusive runner lock, checks the configuration again, runs preflight, compares the input inventory and software identities, and requires matching upstream generations and file receipts. Keep the checkout at the recovery revision until it finishes. Live resource limits carry over. The original records, failed scratch and scientific products stay where they are. Keep the original cohort directories because the new receipts reference those files directly.

Only verified non-G jobs are imported. Each new receipt records the source signature, token, workflow revision and digest of its original receipt. The private `reuse.json` lists imports. The scheduler selects G with verified prerequisites and writes combined reports under `results/cohort-4ce90bc2e465aa6f/`. If all A–F jobs completed, this transfers 112 receipts and schedules 20 G stages. Incomplete unrelated jobs stay outstanding. The pilot remains separate.

While waiting, `./nosc cohort status` and `./nosc cohort utilization` show the original cohort. `./nosc cohort log` points to the recovery log. A second queue is rejected. If the handoff stops before importing, inspect the recovery log and address the reported check before queuing again. After import, an idle supervisor can retry G with `./nosc cohort resume --only G`.

## Throughput and storage

The pilot snapshot showed 128 allowed CPUs, about 167 GiB available RAM, 13 TiB free on the shared pool and one ANTs registration using about four cores. An individual serial or four-thread phase can leave most CPUs idle. The cohort follows the [lab's shared host model](https://github.com/DVS-Lab/rf1-sra-linux2/blob/f09eac0a3124683396849dae6e88064cbd579f78/code/pipeline_common.sh) with separate costs per stage. The following are admission budgets. Actual utilization is measured on Linux2.

| Stage | CPUs | GiB | Parallelism |
|---|---:|---:|---|
| T1w acquisition | 1 | 1 | All participants may start together |
| Anatomy | 8 | 12 | Start per participant as T1w inputs validate |
| Functional acquisition | 2 | 4 | Up to eight concurrent transfers across the cohort |
| One-run full smoke | 8 | 16 | Per participant |
| Minimal | 20 | 28 | Independent native MEDIC nodes in each fMRIPrep graph, four threads per node |
| Static preparation | 12 | 22 | Three independent four-thread runs with separate work trees |
| Spatial QC | 1 | 2 | Per validated minimal stage |
| Full | 24 | 36 | Four threads per node |
| Temporal QC | 2 | 4 | Per validated full stage |

The scheduler visits participants at each priority, checks every ready job for fit, prioritizes A, D, E and F, then G, B and C, and prefers minimal and spatial work over time series. Static preparation can occupy spare capacity while anatomy or dynamic work proceeds. Full stages wait for the participant's four primary spatial stages to settle. A failure on a priority branch need not succeed for a scientifically independent branch to start. Failure of a shared fMRIPrep invocation still affects that participant and condition. Source, static estimation and QC errors can be isolated to an individual run. Failed attempts are retained.

Default ceilings are 104 CPUs, 140 GiB and 10 jobs. The governor keeps 16 CPUs and 24 GiB of RAM available for other work, checks cgroup and affinity limits, and allows for the running pilot. It samples CPU counters and the supervisor process tree. It credits resident anonymous proportional memory against active reservations, so RAM already deducted from available memory is charged only once. Reported mean child cores use GNU time CPU seconds divided by wall time. Peak child RSS describes an individual process, while the process-tree sample estimates concurrent use. Values on the first sample are provisional. Use `./nosc cohort utilization` and `./nosc cohort tune` as described in the README. Limits are read at admission and never kill running jobs. Changing the selection, processing code, OpenMP settings or scientific options can change identity.

When the corrected SBRef rerun is the priority, the existing cohort checkout supports `./nosc cohort tune --max-memory-gib 96`. Two 36 GiB full jobs then fit alongside short cohort QC. A third full job already running finishes normally. As its reservation clears, the separate SBRef supervisor can admit a 28 GiB minimal registration if the host has headroom. This trades some original-cohort throughput for earlier corrected comparisons. Restore the original ceiling with `./nosc cohort tune --max-memory-gib 140`. These commands take effect on the next scheduler poll and require no checkout update.

Initial planning assumptions give about 5,508 GiB of project files and 11,582 GiB of cumulative scratch across all jobs. The job-count bound alone allows an estimated 3,240 GiB of active scratch. CPU and memory limits further constrain simultaneous work. Through spatial QC the initial estimate including the 700 GiB reserve is about 5.0 TiB if every intermediate remains. All full conditions with retained scratch and reserve could require about 17.4 TiB. With prompt cleanup the project plus active scratch and reserve scenario is about 9.2 TiB. Allow extra space for attempts awaiting QC, failed jobs, private records and other workloads. These are forecasts. The mid-anatomy pilot snapshot is incomplete and cannot determine the cost of a completed full run.

The supervisor measures finished pilot and cohort attempts and updates per-run storage estimates with margins. The private `.nosc/<signature>/storage-plan.json` separates project files, cumulative scratch and concurrent scratch. `utilization.json` and `utilization.jsonl` record active jobs, CPU, memory, resource waits, free space and the measured footprint. Hard links count once across measured cohort trees. The shared pool is charged once for concurrent project and scratch needs. Full jobs leave headroom for unstarted spatial processing. If only disk prevents admission, the scheduler waits for pending cleanups and checks again before stopping. After capacity becomes available, use `./nosc cohort resume`.

## Automatic scratch cleanup

The cohort enables `clear_verified_scratch`. During processing, the locked supervisor clears the exact owned directory `/ZPOOL/data/scratch/nosc-fmriprep-precision/<signature>/<job>/<generation>`. It runs cleanup in a single background worker after these checks succeed, including on a verified resume. After closeout, the [offline cleanup command](scratch-closeout.md) can take the same locks, check the final results and apply the same cohort rules to any remaining eligible attempts.

| Scratch owner | Verified downstream check |
|---|---|
| T1w acquisition | Common anatomy |
| Anatomy and functional acquisition | Full one-run smoke |
| Smoke | Spatial A |
| Minimal A–G | Corresponding spatial QC |
| Static estimation | Spatial G |
| Full A–G | Corresponding temporal QC |

The job and consumer must have current output receipts and verified dependency generations without omissions or missing echoes. The ownership marker must match the checkout, token, job, successful attempt, device and inode. A successful cache retry owns only its `-recompute` tree. Failed attempts, incomplete jobs, stale receipts, other generations, unmarked directories, nested mounts, scratch-dependent outputs and linked product trees are ineligible. A crash artifact or failed archive also prevents cleanup. The runner archives text logs, configurations and node reports privately, checks the receipts again, and records the archive digest and free-space readings in `.nosc/<signature>/scratch-history/`.

Use `./nosc cohort scratch` for a read-only summary and `./nosc cohort utilization` for current free space and cumulative allocations removed. Compression, shared blocks, snapshots and concurrent writes can change the observed free-space delta. The pilot and project `work/` are outside this policy. The reusable outputs are validated derivatives, QC, configuration, manifests, logs and receipts. Cleared Nipype intermediates would need to be regenerated for detailed node debugging. Setting `clear_verified_scratch` to `false` in a cohort configuration before launch disables removal without changing the scientific signature.

## Verification boundaries

On the Mac, synthetic images with release metadata gave 201 MEDIC associations and 201 MAPPED associations in the tagged discovery code. Each view returned the prespecified 14 held-out runs per person. The BIDS validator reported zero errors, with event timing warnings for 103 and 104 and inconsistent parameters for 104. The large static-view test simulated estimation and extraction. A separate small synthetic test exercised real SDCflows and Warpkit estimation. Scheduler tests simulated the complete 132-job graph, failures, live tuning, partial retries and reuse. Linux2 must still verify the full source bytes, actual Apptainer executions, fieldmap and motion reuse, reported template membership, throughput and final disk use. Only measured Linux2 QC should inform the abstract.
