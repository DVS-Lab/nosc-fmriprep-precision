# Night Owls | What changed when we changed the registration reference?

**Closeout for OHBM #1548 · December 2026** · [Figure 1 and validation](../README.md) · [Split runs](#does-averaging-help) · [Reward scores](#did-reward-scores-become-more-stable) · [Evidence and checks](#evidence-and-checks)

## Verdict

**The estimated alignment changed. Which reference scored better depended on the image we evaluated.** We could reproduce the abstract's numbers from the reviewed tables. Neither anatomical superiority nor equivalence follows from them.

1. **What to tell Chris.** We compared a separate single-band reference scan (SBRef) with an average of motion- and distortion-corrected functional volumes. At identical voxels, the average scored **0.882 percentile points lower** when we evaluated each method's own reference and **0.864 points higher** when we evaluated a common functional image. Registration and scoring both use the gray–white boundary. The average also shares acquisition times with that common image. Either dependency could help its score. We cannot put a percentage on that advantage.
2. **Does averaging help?** In an interim extract of 45 of 56 runs, the early and late registrations agreed more closely at 100 volumes than at one in all four participant summaries. The median paired change was **−0.025 mm**. Most of the visible drop occurred by five volumes. We could not verify the final curve or whether averaging improved scores on *other* time points. There is no defensible optimal volume count.
3. **Did reward measurements get more stable?** The returned matched report shows mixed changes in within-visit variability. The ability to distinguish people increased for some outcomes even when successive runs differed just as much or more. The pattern is descriptive. The individual and sensitivity tables and original receipts remain inaccessible, so a reproducible within-person benefit is **unresolved**.
4. **What did Night Owls add?** Figure 1 compares four ways to make a run reference in 56 four-echo runs from 12 visits in four people. Correcting the SBRef with the mean, first or early field made little difference on these measures. The most informative finding for a poster is the reversal under a fixed voxel mask. A second useful example shows why a higher reliability coefficient need not mean less measurement error.

### A short answer for Chris

> We saw slightly sharper functional image edges at the gray–white boundary with the corrected BOLD average. Boundary-based registration already uses contrast across this boundary to position the image, so the score is only a partial check. The ranking even reversed when we changed which image we scored. Across visits we also measured spatial correlation, meaning how closely the pattern of brighter and darker voxels matched in the same person. It was already about 0.985 with the separate reference and changed by less than 0.001. We can report a difference in alignment, but we can't tell which image was anatomically closer to the truth.

## What Figure 1 measured

[OpenNeuro ds006707, version 1.1.3](https://openneuro.org/datasets/ds006707/versions/1.1.3) has 203 candidate runs. The [frozen design](../../docs/cohort.md) excluded one Monetary Incentive Delay (MID) run with different slice spacing and one rest run with unmatched magnitude and phase lengths. Of 201 eligible runs at 45 functional visits, 145 contributed to functional template construction and 56 were reserved for evaluation. The anatomical target used all eligible T1w images. Evaluation comprised three visits and 14 runs per person, with 24 MID, 24 Shared Reward and eight rest runs overall.

| Strategy | Reference | Route to anatomy |
|---|---|---|
| A | Shortest-echo magnitude SBRef corrected with the mean motion-aligned field after initial unstable frames | Direct |
| B | Same SBRef with the first retained field | Direct |
| C | Same SBRef with fields from the first 30 retained frames within 0.5 mm RMS displacement of the first retained frame | Direct |
| D | Mean of individually motion- and distortion-corrected first-echo volumes after initial unstable frames | Direct |
| E and F | A and D respectively | Via the participant's functional template |

The [cohort settings](../../config/cohort.json), [command builder](../../noscflow/platform.py) and [derivative checks](../../analysis/transfer/inputs.py) specify fMRIPrep **26.0.0rc1**, MCFLIRT motion estimation, forced volumetric FSL boundary-based registration (BBR), no surface reconstruction and no fieldmap Jacobian modulation. A–F share framewise MEDIC correction. The field choice in A–C changes how we correct the separate reference. [The release code](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/workflows/bold/fit.py#L454-L485) skips initial unstable frames before [selecting fields](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/interfaces/resampling.py#L234-L256). “First” here can differ from acquired frame zero.

Figure 1 is the **direct A–D** comparison. It cannot isolate the effect of dynamic versus static correction, the subject template, 3dvolreg, the release versus 25.2.8, or the full preprocessing pipeline. The abstract's broader description of fMRIPrep capabilities covers other configurations.

### A. Why the sign changed

The score asks whether brightness changes are unusually sharp where anatomy puts the gray–white interface. On the [3 mm anatomical grid](../../noscflow/metrics.py), we select gray voxels with a white-matter face neighbor inside the eroded brain. We smooth each image with a Gaussian (σ 0.65 voxels), dividing by the smoothed support mask to limit artificial edges. We take the unsigned magnitude of the three spatial derivatives. Each eligible boundary voxel receives the fraction of eligible brain voxels in **that same image** with an equal or smaller gradient. Both regions require valid face neighbors. Average those ranks over the boundary and multiply paired differences by 100 for percentile points. See the [scoring code](../../analysis/validation/maps.py) and [anatomical estimates](../anatomy.tsv).

| D minus A | Image being scored | Which voxels count | Points |
|---|---|---|---:|
| Earlier diagnostic after SBRef repair | Each reference | Separate coverage, uncovered edges scored as zero and different smoothing at mask edges | −4.828 |
| Controlled comparison | Each reference | Intersection of six references and six projected means | **−0.882** |
| Controlled comparison | One echo-2 mean under each transform | Same twelve-image intersection | **+0.864** |
| Figure 1A | One echo-2 mean under each transform | Intersection of six projected means | **+0.789** |

Only the middle two rows fix both the scoring rule and the voxels while changing the image. The reversal is compatible with contrast, blur or other image properties. It does not identify the cause. In the last row, [four participant summaries](../boundary-by-person.tsv) each contain the minimum, median and maximum of three visit medians. All twelve are positive, and the median of the four participant medians is +0.78948 points (reported as +0.79). Individual runs can differ in direction. There are four independent people. B−A was +0.004 and C−A was −0.001 points. With a participant template, F−E was +0.643.

[FSL BBR](https://fsl.fmrib.ox.ac.uk/fsl/docs/registration/flirt/bbr.html) optimizes signed intensity differences sampled on opposite sides of a white-matter boundary. Our unsigned percentile uses a different calculation at the same anatomical interface. Sharing anatomy is sensible for registration, but agreement with this score is weak evidence of accuracy. Echo 2 fixes the image contrast across methods. It shares acquisition times, head pose and upstream processing with D's echo 1. The separate scan has its own acquisition, although its correction also uses fields from the run. The score is neither independent validation nor a mathematical guarantee that D will win.

A and D sampled positions **0.943 mm apart** (participant range 0.667–1.386), the root mean square (RMS) of physical distances between the two sampling locations at the same brain coordinates. That is disagreement. The percentile gain has no conversion to millimeters of error reduction.

### B. Cross-visit spatial correlation

Each held-out run was paired with the nearest eligible training visit in the same person, task and run number, with ties going to the earlier visit. The [matching code](../../analysis/transfer/report.py) yields 56 pairs and 55 distinct training runs. Pearson *r* compares corresponding voxel values in the two unthresholded maps. Each method uses the overlap of its two maps. Paired changes use the four-map intersection, with both correlations computed again before subtraction. For both panels, take medians of paired changes over runs within visit, then visits within person, then people. Subtracting separately reported group medians gives a different statistic.

[Reviewed estimates](../reviewed.tsv) · [Model definitions](../../docs/l1stats.md). Changes below are in correlation units. Each task row has 24 pairs in both models.

| Map | Baseline A | Primary D−A | With six aCompCor terms D−A | Paired change in D−A |
|---|---:|---:|---:|---:|
| Mean echo 2, 56 pairs | 0.98451 | +0.00062 | — | — |
| MID anticipation, 7 | 0.06016 | +0.00515 | +0.00057 | −0.00466 |
| MID feedback, 8 | 0.02245 | +0.00064 | −0.00019 | −0.00036 |
| Shared Reward across partners, 11 | −0.01870 | +0.00319 | +0.00161 | −0.00313 |
| Shared Reward partner difference, 14 | −0.02320 | +0.00545 | +0.00219 | −0.00024 |

For mean images B−A and C−A were +0.00002 and +0.00004. The high baseline limits headroom and whole-brain similarity can miss local shifts. Task maps were much less repeatable. A small improvement near zero leaves little evidence of a reproducible spatial pattern. The last column uses the common **eight-map** intersection and within-pair differences. Only anticipation shifted toward A in all four people when adding aCompCor. The change in *r* for anticipation within A and D went from negative at 23 pairs to +0.00560 and +0.00233 at 24. Retire the early inference that these regressors generally hurt. These are spatial map comparisons. Scalar reward reliability requires different measurements.

## Does averaging help?

**Interim only.** The last available status recorded 45/56 matched runs, no failures then and ongoing work. This implies 540 transforms in completed sets under the [runner's checks](../../analysis/split/runner.py). It is not a file count. The plan is 56 × 2 blocks × 6 sizes = 672 registrations. The [interim extract](split-interim.tsv) contains only RMS results, with 11 or 12 of each participant's 14 runs represented across three visits. Partial tables are for quality control.

| Volumes per reference | Median early–late RMS, mm | Range of participant medians, mm |
|---:|---:|---:|
| 1 | 0.202 | 0.142–0.380 |
| 5 | 0.150 | 0.126–0.290 |
| 10 | 0.155 | 0.137–0.238 |
| 20 | 0.162 | 0.136–0.243 |
| 50 | 0.161 | 0.147–0.249 |
| 100 | 0.165 | 0.136–0.252 |
| Paired 100 minus 1 | **−0.025** | **−0.057 to −0.019** |

Compute the last row within runs first. The curve suggests an initial gain and no clear monotonic improvement after five volumes. It is premature to recommend five. Agreement is conditional on the common motion reference, upstream corrections and anatomy. Two equally misplaced registrations can agree perfectly. These millimeters compare early with late, a different comparison from A versus D.

**How the time-overlap test works.** The [frozen procedure](../../analysis/split/experiment.py) takes the first and last 100 retained frames, separated by at least 20 unused frames. A fixed run-specific offset sets nested echo-1 samples spread across each block. Each average gets its own [six-parameter registration](../../analysis/split/register.py). For a fixed 100-frame echo-2 test mean, score its own block's transform, the other block's transform, A and original D. **A gets the identical target block** in each direction. All 14 transforms share the intersection of usable voxels across both test blocks. Reverse directions, average the two within-run contrasts, then take the visit, person and group medians. Scores here are already in percentile points.

Reconstruction uses saved full-A native echoes, potentially including slice-time interpolation. [Original D](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/workflows/bold/fit.py#L723-L761) averages individually corrected retained volumes earlier in processing across the run. D overlaps both blocks. Splitting processed time points removes direct frame reuse for the opposite-block estimate, while shared corrections and the BBR criterion remain.

**Still unanswered.** We could not inspect the final receipt, source and product identities, selected frame indices, mask coverage, two directions per size or final score tables. We lack the 100-volume same-block and opposite-block advantages over A, their paired difference, and the 100-minus-1 opposite-block change. The [saved summary](../../analysis/split/report.py) omits same-block minus A as a direct contrast. The [read-only checker](check_linux2.py) calculates it from direction rows before aggregation. Adding group medians would be incorrect.

A smaller advantage across blocks would fit time overlap, drift in head position or field, or changing state. A persistent advantage would weaken a pure overlap explanation, while leaving shared anatomy, preprocessing and reference properties plausible. Neither pattern isolates signal-to-noise or a fraction attributable to bias.

## Did reward scores become more stable?

### Matched registrations | reported, pending source verification

The [returned A–F report](reported-af.tsv) has 36 primary rows. The printed values match a second local export of that report. These are two copies of the same evidence. The [analysis](../../analysis/retest/stats.py) requires identical participant, visit, run, motion and native fit keys within each outcome and model. Here we use only within-report method comparisons. We could check the arithmetic and expected denominators. Without the private tables we cannot independently confirm every key, fit or exclusion. **A consistent gain in within-person precision remains unverified.**

- **MID 7** compares reward with neutral anticipation. **Shared Reward 11** sums reward minus punishment across partners. **Shared Reward 14** subtracts the computer effect from the stranger effect.
- **BRS** is the signed spatial correlation of each unthresholded Z map with an independent Brain Reward Signature. **NAcc** is the bilateral nucleus accumbens mean nonzero Z. These yield one number per run. **Visit ICC** is the adjusted intraclass correlation fitted to actual two-run averages. **Paired SD** is the sample SD of adjusted run 2 minus run 1 differences divided by √2, in correlation units for BRS and Z units for NAcc. Smaller values indicate less fluctuation within visits.
- All six strategies report **87 MID runs, 43 complete pairs** and **88 Shared Reward runs, 44 pairs**. The nested model can use the single unpaired MID run. Actual visit averages and agreement use only complete pairs. These estimates include functional template training visits, unlike the 12 evaluation visits in Figure 1.

| Outcome | Visit ICC A | D | D−A | Paired SD A | D | D−A | SD change |
|---|---:|---:|---:|---:|---:|---:|---:|
| MID 7 BRS | .31890 | .32941 | +.01051 | .034157 | .034746 | +.000589 | +1.72% |
| MID 7 NAcc | .054405 | .049221 | −.005184 | .42711 | .42834 | +.00123 | +0.29% |
| Shared 11 BRS | .074672 | .099523 | +.024851 | .029161 | .029136 | −.000025 | −0.09% |
| Shared 11 NAcc | .34671 | .37069 | +.02398 | .47556 | .47766 | +.00210 | +0.44% |
| Shared 14 BRS | .17218 | .19927 | +.02709 | .034658 | .034419 | −.000239 | −0.69% |
| Shared 14 NAcc | .10490 | .091284 | −.013616 | .52461 | .51262 | −.01199 | −2.29% |

D had higher visit ICCs for four outcomes and lower paired SDs for three. The same directions appeared for F versus E. The six outcomes are correlated measurements in four people. Small differences cannot establish equivalence. [Changes](paired-changes.tsv) use five-significant-digit report inputs. Extra digits from subtraction do not add precision.

<details>
<summary>Visit-average ICC for all six registrations</summary>

| Outcome | A | B | C | D | E | F |
|---|---:|---:|---:|---:|---:|---:|
| MID 7 BRS | .31890 | .32115 | .31963 | .32941 | .32343 | .33498 |
| MID 7 NAcc | .054405 | .054612 | .055237 | .049221 | .063833 | .054158 |
| Shared 11 BRS | .074672 | .073867 | .075966 | .099523 | .078666 | .10208 |
| Shared 11 NAcc | .34671 | .34648 | .34418 | .37069 | .33797 | .35857 |
| Shared 14 BRS | .17218 | .16980 | .17201 | .19927 | .17088 | .19543 |
| Shared 14 NAcc | .10490 | .10399 | .10408 | .091284 | .10591 | .10139 |

</details>

**Where did variability change?** A separate nested model estimates between-participant variance P, variance shared at a visit within a person V and remaining run variance R, in squared score units. Each cell below shows A → D. The last two columns compare corrected BOLD with the separate reference through the participant template.

| Outcome | P | V | R | F−E visit ICC | F−E paired SD |
|---|---:|---:|---:|---:|---:|
| MID 7 BRS | .00019105 → .00021110 | 0 → 0 | .0010585 → .0010934 | +.01155 | +.000613 |
| MID 7 NAcc | .0055254 → .0055003 | 0 → .0011497 | .17993 → .18373 | −.009675 | +.00158 |
| Shared 11 BRS | .000052775 → .000074113 | .00028218 → .00027951 | .00085357 → .00085228 | +.023414 | −.000038 |
| Shared 11 NAcc | .052569 → .058135 | 0 → 0 | .21424 → .21519 | +.02060 | +.00115 |
| Shared 14 BRS | .00019307 → .00021873 | .00039521 → .00041273 | .0012066 → .0011902 | +.02455 | −.000165 |
| Shared 14 NAcc | .0096339 → .0088867 | 0 → 0 | .22849 → .22262 | −.00452 | −.00631 |

For Shared 11 BRS, participant variance increased 40.4% from a small base while V and R fell about 0.95% and 0.15%. That pattern is consistent with greater separation between people. The paired SD barely changed. For Shared 14 NAcc the ICC fell even as paired SD fell. The nested components describe individual runs and do not algebraically decompose the separately fitted visit ICC. A zero variance estimate is a fit at the lower limit. It cannot rule out visit effects.

V can reflect genuine changes in state or scanner conditions. R contains unshared biological and measurement fluctuations. Mood induction between runs could produce genuine differences even after adjusting for average run order. We cannot identify measurement error alone. [All A–F estimates](reported-af.tsv) retain the run and stacked ICCs and all three components. Relative to A, changing just the SBRef field (B or C) moved visit ICCs by at most .00253.

### What was held fixed and what changed

The [matched extraction](../../analysis/retest/comparison.py) reuses one optimally combined native FEAT fit per run and nuisance model across A–F. The unsmoothed primary fit includes six motion parameters, cosine drift terms and nonsteady-frame indicators. Only the sensitivity fit adds six anatomical CompCor terms. Neither task model includes framewise displacement (FD). Both use the archived MRIQC mean FD at the reliability stage. The [original nuisance script](https://github.com/DVS-Lab/night-owls/blob/ec5197ed1dbf74717497ce69452974f096246dc7/code/MakeConfounds.py#L43-L48) included both six components and FD.

The [sampling code](../../analysis/retest/maps.py) uses a common interpolation mask per run across registrations and nuisance models. Support can change across runs, and removing exact zero Z values for ROI means can change the contributing subset. BRS includes zero signature weights. The 25% Harvard–Oxford NAcc source was linearly resampled and thresholded at 0.6 to reconstruct the missing study-grid mask (56 voxels). The code uses a verified anatomical warp to MNI152NLin6Asym if available, otherwise an exploratory 12-parameter FLIRT affine. We lack the actual choices, coverage fractions and alignment review. A whole-brain Dice screen of 0.80 alone cannot verify NAcc placement.

The archived models targeted 5 mm smoothness on the time series before fitting. The new sensitivity adds a 5 mm Gaussian kernel to fitted Z maps. That is a different operation. We could not verify participant-specific directions, adjusted variation across visit means, singular fits, omission reasons for A–F or the scalar sensitivities to smoothing and aCompCor. Map correlations cannot fill those gaps.

**Separate D/G workflow.** A later [report extract](reported-dg.tsv) supplied the previously unavailable Shared Reward rows (88 runs, 44 pairs per workflow, two omissions attributed to missing MRIQC). G uses a static first-time-point field. The earlier T1w fits include FD and six components. Signals, nuisance values, registrations and masks can differ from one another and from the matched A–F fits. Do not pool the D rows. The interaction NAcc run-average ICC was undefined for both, the stacked G ICC was undefined and both visit ICCs were estimated at zero. G's recovery and underlying fit receipts remain unchecked here. No MID inference or isolated MEDIC effect follows.

### Mattoni archive | independently checked, separate from A–F

The [original script](https://github.com/DVS-Lab/night-owls/blob/ec5197ed1dbf74717497ce69452974f096246dc7/code/Mattoni2025/RetestReliability.R) selects `S-C_rew>pun`. [The extraction labels](https://github.com/DVS-Lab/night-owls/blob/ec5197ed1dbf74717497ce69452974f096246dc7/code/extractData.sh#L43-L52) identify that interaction as 14 and `rew>pun` as 11. [Mattoni et al., §2.6 and Figure 4](https://onlinelibrary.wiley.com/doi/10.1002/hbm.70512) describe pooling across partners in the main analyses and including run effects for session reliability. We can identify the discrepancy. We cannot assign a cause or infer the exact production history of the paper's figure. Contrast 11 is an extension of the script. Its acquisition labels A–C are unrelated to the new registrations. The plotting sign flip for BRS does not change the ICC.

For four people, 44 visits and 88 runs per task, the [R and portable results](../retest/icc-check.tsv) agree on 19 defined adjusted ICCs (maximum absolute discrepancy 4.22 × 10⁻⁸ or less) and five undefined values across archived signal and nuisance variants for 7 and 14. The original log contains singular-fit messages and reports 24 warnings without individual details. The paper flags convergence problems for Shared Reward NAcc. Preserve undefined estimates separately from zeros. The [six nested comparisons](../retest/nested-check.tsv) agree with R within 0.000002 variance units.

| Archived multiecho fMRIPrep BRS only | Mean of run ICCs | Stacked ICC | ICC of visit means | Participant range of paired SD |
|---|---:|---:|---:|---:|
| MID 7 | .167 | .152 | .301 | .0311–.0426 |
| Shared 11 | .220 | .214 | .308 | .0203–.0485 |
| Shared 14 | .323 | .367 | .552 | .0200–.0405 |

[Archive summary](../retest/summary.tsv) · [Participant ranges for both measures](archive-ranges.tsv). The archived partner difference had **2.36 times** the between-person variance and **1.28 times** the residual variance of the pooled effect. Greater separation and greater fluctuation can coexist. Do not transfer these ICCs to registration strategies or subtract them from the A–F estimates.

**Three different units.** Each adjusted participant ICC is the participant variance divided by participant plus residual variance in that model. Separate run fits adjust for numeric session and mean FD, then average available ICCs. The script's “session” model stacks runs and adds numeric run as a fixed effect, leaving individual runs as observations. The visit-mean model first averages the two scores and their FD within complete visits, then fits one observation per visit. Averaging can reduce unshared fluctuations and excludes incomplete pairs. The additional nested model fits P, V and R to individual runs. Paired SD removes its fixed effects before differencing. See [retest methods](../../docs/retest.md).

## Which claims should we retire?

| Earlier reading | What changed and where to check |
|---|---|
| The separate references were absent, or a phase image explained the poor alignment. | Magnitude SBRefs existed. Only 13 of 201 were explicitly tagged as magnitude. The original lookup missed 188 untagged runs and fell back to the motion reference. The [repair](../../docs/sbref.md) checked four magnitude echoes per run, allowed both labels and audited source metadata. The current evidence does not establish phase selection. |
| Corrected BOLD was worse. | The mixed-reference export compared different images and the wrong baseline on most runs. Even after repair the original score penalized missing coverage. D's reference covered 4.939 percentage points less brain, versus a 0.013-point deficit on the projected means. The [matched-mask reversal](../anatomy.tsv) survives holding support and calculation fixed. |
| Corrected BOLD is more accurate, or higher SBRef contrast explains the reversal. | Neither claim follows. Contrast was never varied independently. Figure 1 reports a score and cross-visit similarity. For accuracy we would need blinded corresponding landmarks or independently annotated anatomical and functional boundaries withheld from optimization and method selection, scored in physical units. |
| Five volumes suffice, or the split resolved the circularity. | The 45-run extract measures transform agreement. Opposite-block scores would test timing dependence, with common anatomy and corrections still shared. A repeated offset can produce perfect agreement. |
| Higher ICC means less measurement error. | Paired SD and variance components tell different stories for different outcomes. More sessions improve estimates within each person, but four people still determine between-person variation. A reproducible reduction in matched within-person variability across people, robust to support, smoothing and nuisance choices, would strengthen the precision claim. |
| Static G failed permanently, or its results isolate dynamic correction. | The original frame-zero check rejected small scaled-data conversion differences. [Recovery](https://github.com/DVS-Lab/nosc-fmriprep-precision/commit/27bfe7b) was separate. The first retest snapshot reported completion without G numbers. A later D/G report supplied values, but the two full workflows also differ in inputs to the model. |

## Evidence and checks

**Freeze.** The initial working tree was clean on `main` at [41d8927edbabd9c634e3f6e396610eff10c98829](https://github.com/DVS-Lab/nosc-fmriprep-precision/tree/41d8927edbabd9c634e3f6e396610eff10c98829). The remote listed only the same `main`. One local worktree. Separate local handoff copies were pilot `6c7788b`, cohort `294117a` and `1d7d508`, SBRef `2865313` and L1stats `4c58a10`. These are development copies. The tagged fMRIPrep source was `db68cd6ec`, Night Owls `ec5197ed` and the Linux2 resource reference `f09eac0a`.

| Evidence | Lineage and status |
|---|---|
| Study inputs | [Frozen manifest](../../manifests/cohort-runs.tsv) at `294117a`. The inventoried 89 MID and 90 Shared Reward runs intersected with the pinned archived MRIQC averages leave two missing runs per task from one additional visit, matching reported counts. The slice-spacing exclusion removes one more MID run relative to the archive. This cross-check does not identify the realized A–F omissions. |
| Core validation | Corrected registrations from `2865313`, [common native analyses](../../docs/l1stats.md) from `4c58a10`, [core validator](https://github.com/DVS-Lab/nosc-fmriprep-precision/tree/f90402c/analysis/validation) at `f90402c`. The earlier completion record showed provenance and an empty issue list. [Reviewed tables](../README.md#verification-and-outstanding-work) at `784e5df`, `26343f7` and `64e4ba9` supply 23 anatomical and 75 functional rows. Figure revision `34b7430`. We checked the tables and participant quantiles, without remeasuring images. No completion inference about supplemental validation. |
| Archive | [Code](../../analysis/retest/archive.py) at `a1e1cd07`, [published archive](../retest/README.md) at `db0ecc87`. The local script, masks, OSF table and motion archive matched all seven [pinned hashes](../../analysis/retest/assets.py). Cached R and portable outputs matched the public tables after normalizing missing values. The participant ranges were regenerated from private agreement rows. |
| Matched retest | [Extractor](../../analysis/retest/comparison.py) at `a1e1cd07`. A returned status from 15 December UTC showed an idle runner and both comparisons finished. The A–F report matched the saved 36-row extract. The D/G report was supplied separately. Exact executing HEAD, receipts, individual rows, masks, auxiliary Z hashes and model diagnostics could not be rechecked. The tables here preserve the printed precision and undefined values. |
| Split reference | [Design](../../docs/split-reference.md) and runner at `9980ecb`. The later `41d8927` plot read existing numbers. The last observed launch was active at 45/56 on 15 December UTC. The extracted medians and ranges match the saved interim numbers. Current state, any older verified attempt and final counts are unknown. |

The review used the supplied handoff, available thread excerpts, local notes, saved extracts and repository history. Separate private conversations and omitted messages were not independently reviewed. No transcripts are reproduced. Linux2 was not mounted and unattended SSH could not authenticate. No new run, reprocessing, task fitting, data transfer from Linux2 or abstract edit was made. A missing local receipt does not imply an experiment was never launched.

### Reproduce the checks

From the repository root, `python3 publication/closeout/reconcile.py` checks the published denominators, visit signs, archive fits and rounded contrasts. Add `--write` to rebuild [paired changes](paired-changes.tsv). Optional inputs are `--archive` pointing to the existing archive result folder, `--reports` pointing to a retest attempt containing both report folders, and `--interim` pointing only to the historical 45-run summary. These check the corresponding extracts or regenerate them with `--write`. Do not replace an interim snapshot with final results. The original tables and evidence limitations remain authoritative.

On Linux2, run `python -B -m publication.closeout.check_linux2 PROJECTS` with the cohort interpreter in a fresh copy of this revision. The [checker](check_linux2.py) reads the two named studies, their copies and registered worktrees. It inspects locks, wrapper status, results, log indicators and older reports, checks receipt hashes and prints compact summaries. For the split it verifies planned frame membership, source and product stamps, score hashes and reconstructed tables. For retest it compares observation keys and auxiliary Z hashes, reports normalization and boundary flags, and summarizes participant directions and model sensitivities. An unverified attempt remains open.

No relaunch belongs in this check. Each retest launch creates a new directory, and the available log already records completion. A split launch reuses valid attempts only under the same input and code identity. First-run failure stops it, later failures prevent the final receipt. Checking from another clone leaves the original working directories intact.
