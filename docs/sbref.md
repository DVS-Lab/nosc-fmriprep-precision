# Night Owls magnitude reference rerun

The Night Owls data include a separate single-band reference (SBRef) at each of four echo times. In the eligible sample, 13 runs explicitly label the magnitude SBRef with `part-mag` and 188 omit the part label. All 201 magnitude BOLD series carry `part-mag`. The [original lab script](https://github.com/DVS-Lab/night-owls/blob/f1088dfb2a81e81ac326e8065893f33533d7ce64/code/gen_fmriprep_ses.sh#L38-L39) allowed both conventions. [fMRIPrep 26.0.0rc1](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/workflows/bold/fit.py#L84-L89) retains the BOLD part label when looking up each run's SBRefs unless overridden. A missed lookup can lead to use of the motion reference.

The [rerun command](../README.md#rerun-the-spatial-comparison-with-verified-magnitude-references) supplies this JSON through `--bids-filter-file` for the reference lookup only.

```json
{"sbref": {"part": ["mag", null]}}
```

Phase SBRefs stay out of the staged view. MEDIC still receives all four phase BOLD echoes. The rerun checks all SBRef echo times against the corresponding BOLD echoes and requires magnitude image metadata even for untagged files. It verifies the raw shortest-echo magnitude BOLD source for each motion reference. Each corrected registration reference in A, B, C and E must name the correct shortest-echo magnitude SBRef in its own `Sources`. A lookup message alone cannot pass that check. D and F must instead cite the corresponding motion reference because these methods average individually corrected volumes.

## Scope and provenance

The independent supervisor reads the original cohort at `../nosc-fmriprep-precision-cohort`, signature `0fa5c2987aea3ce6`. Preflight checks the pinned catalog, configuration, software, container, templates, input records and completed generations. It prints the original reference choices from the saved sidecars for A, B, C and E. Unknown, stale or ambiguous records stay unverified. This audit never supplies old SBRef-dependent registrations to new jobs.

The same approved study inputs, common anatomy, original smoke receipt and unaffected minimal D/F controls are reused. The minimal jobs can reuse motion estimates, motion references and dynamic fields. They rebuild run-level references and registrations for A, B and C, followed by the subject-level template and registrations for E. This keeps the original three held-out visits per participant. Spatial QC is regenerated for all six methods. Only the new checkout's verified scratch generations are eligible for cleanup.

B minus A compares the first post-dummy field with the run mean. C minus A compares the early low-motion average with that mean. The first retained field can be later than acquired frame zero. A through F keep the dynamic correction design. This rerun does not start time-series resampling, static G recovery or task fitting. Original G, full and Shared Reward results remain separate from these corrected spatial estimates.

A [separate L1stats analysis](l1stats.md) applies these corrected registrations to common run-space measurements and native task maps as soon as the corresponding stages verify.

## Inspecting progress

```bash
cd /ZPOOL/data/projects/nosc-sbref
./nosc sbref status | grep -v ' pending '
./nosc sbref utilization
tail -n 25 "$(./nosc sbref log)"
qc=$(./nosc sbref results)
awk -F '\t' 'NR==1 || ($2=="reference" && $3=="pearson_cross-session" && $4=="pooled")' "$qc/summary.tsv"
```

The initial limit is two concurrent minimal registrations with up to four simultaneous jobs including lightweight QC. The scheduler also checks the current host load, free memory, other cohort reservations and disk space before starting work. The runner uses its own signature, lock, logs, scratch, derivatives and result directory. Resume verifies existing receipts and skips completed jobs.

The incremental `reference-sources.tsv` identifies the source of each verified reference. At completion, 804 rows across A, B, C and E should show SBRef use, and 402 D/F rows should show the motion reference. Each cross-visit contrast requires 56 matched pairs across 12 evaluation visits and four participants. The summary gives each participant equal weight. Image similarity alone cannot establish correction accuracy or task reproducibility.
