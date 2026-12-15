# Night Owls | What changed when we changed the registration reference?

**OHBM #1548 · [Verification complete](#final-linux2-verification) · December 2026** · [Figure 1 and validation](../README.md) · [Split runs](#does-averaging-help) · [Reward scores](#did-reward-scores-become-more-stable) · [Evidence and checks](#evidence-and-checks)

## Verdict

**Yes. Corrected BOLD still scored higher when we tested it on different time points.** In [56 verified runs](split-audit.tsv), we built a reference from 100 early volumes and tested it on 100 late volumes, then reversed the blocks. Against a separate single-band reference scan (SBRef), the corrected average gained **+0.773 percentile points** on the other block and **+0.779** on its own block. The directly paired advantage of using the same block was **+0.005 points**. All four participants favored corrected BOLD on the opposite block. Sharing time points alone is unlikely to explain the original result.

1. **What remains circular?** Registration and scoring both use the anatomical gray–white boundary. A higher score cannot establish which alignment is closer to the true anatomy. On identical voxels the original run average scored **0.882 points lower** when each method supplied its own evaluation image and **0.864 points higher** with a common functional image. Which image we score still matters.
2. **Does averaging help?** A single corrected volume already gained **+0.752 points** over the SBRef on other time points. Going from one to 100 reduced early–late registration disagreement in all four people, with a median reduction of **0.024 mm**. The paired change in opposite-block score was just **+0.001 points** and varied in sign. We found no clear optimum.
3. **Did reward scores become more stable?** [Matched retest estimates](retest-deltas.tsv) show higher visit-average reliability for all three Brain Reward Signature outcomes. Within-visit variability fell for only three of six primary outcomes across both measures. For both Shared Reward signature outcomes, adding six aCompCor regressors reversed the small decreases in within-visit variability. Four people and repeated visits give us no consistent evidence that registration reduced measurement error.
4. **What did Night Owls add?** Figure 1 of the submitted abstract compares four references in 56 four-echo runs from 12 visits in four participants. Changing the field used to correct the SBRef made little difference on these measures. The split experiment and reward analyses are follow-ups. The most useful finding for a poster is that the score advantage survives a change of time points but reverses with a change of evaluation image.

### A short answer for Chris

> The corrected BOLD average still scored about 0.77 percentile points higher than the separate reference when we built it on one part of a run and tested it on another. All four participants showed this. Even one corrected volume gave a similar score. Boundary-based registration already uses contrast across the gray–white boundary, so a sharper edge there is only a partial check on alignment. Across visits, spatial correlation measures how closely the pattern of brighter and darker voxels matches in the same person. It was already about 0.985 with the separate reference and changed by less than 0.001. We can report a difference in alignment, but we can't tell which alignment is more accurate.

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

**Averaging improved agreement between early and late registrations. The advantage over the separate reference was already present at one volume.** The [final scores](split-final.tsv) and [verification counts](split-audit.tsv) cover 56/56 matched runs, four people and 12 visits. The checker verified 672 new registrations and 672 direction-by-size rows. At least 62 unused time points separated the two blocks in every run. The common mask retained at least 97.27% of the anatomical boundary.

Each cell gives the median and the range of the four participant summaries. The first three columns of estimates are changes in **percentile points**. Higher scores mean sharper relative gradients at the anatomical boundary. The last column gives **millimeters** of root mean square (RMS) disagreement between early and late transforms. Lower is closer agreement.

| Volumes | Other block − SBRef | Same block − SBRef | Same − other block | Early–late RMS, mm |
|---:|---:|---:|---:|---:|
| 1 | +0.75175 [0.40277, 0.87294] | +0.75893 [0.41935, 0.89047] | +0.00491 [0.00259, 0.00626] | 0.20173 [0.14222, 0.20933] |
| 5 | +0.77612 [0.42150, 0.89009] | +0.78242 [0.42674, 0.91070] | +0.00477 [0.00387, 0.00570] | 0.15145 [0.12934, 0.22615] |
| 10 | +0.77530 [0.41639, 0.88891] | +0.78112 [0.42128, 0.90826] | +0.00432 [0.00378, 0.00511] | 0.15529 [0.13987, 0.24407] |
| 20 | +0.77714 [0.41687, 0.89673] | +0.78327 [0.42190, 0.91685] | +0.00498 [0.00399, 0.00551] | 0.16222 [0.13643, 0.24713] |
| 50 | +0.77314 [0.41759, 0.89420] | +0.77918 [0.42254, 0.91341] | +0.00500 [0.00395, 0.00555] | 0.16101 [0.14720, 0.25030] |
| 100 | **+0.77293 [0.41665, 0.89219]** | +0.77931 [0.42150, 0.91194] | **+0.00495 [0.00373, 0.00577]** | 0.16045 [0.13952, 0.25220] |

**Timing.** At 100 volumes, the same block gave a slightly higher median score for each of the four participants. A clear positive difference over the SBRef remained on the opposite block for every participant. The original whole-run D scored **+0.76982** relative to A on these test images (range +0.41663 to +0.91508). D overlaps both blocks. Only the reconstructed opposite-block registrations separate the time points. Figure 1's +0.789 used a whole-run evaluation image and different voxel support.

**Averaging.** From 1 to 100 volumes the paired change on the opposite block was **+0.00104 points** (−0.00247 to +0.00191). Early–late RMS had a paired change of **−0.02361 mm** (−0.05705 to −0.01750). The lowest group RMS was at five volumes. More averaging gave no monotonic reduction. A better signal-to-noise ratio could help stabilize estimates, but the advantage over A with a single corrected volume argues against averaging alone as its explanation. Repeated registrations can agree and still be misplaced.

**Why the columns don't subtract.** In each direction we used the *same* 100-volume echo-2 evaluation image for A, D, and all reconstructed registrations. We took differences within that direction first, averaged the two directions within run, then took medians within visits, within people and across people. For example, the same-minus-other estimate is +0.00495 points. Subtracting the two separately summarized gains would incorrectly give +0.00638. The [checker](check_linux2.py) also reconstructs same-block minus A directly from direction scores.

**What remains shared.** The [frozen procedure](../../analysis/split/experiment.py) uses the first and last 100 retained frames. A fixed offset spreads nested echo-1 samples across each block. Each average receives its own [six-parameter registration](../../analysis/split/register.py). Both test images and all 14 transforms use the same measurable voxels per run. Reconstruction uses saved full-A native echoes, potentially including slice-time interpolation. [Original D](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/workflows/bold/fit.py#L723-L761) averages individually corrected volumes earlier in processing over the retained run.

The split removes direct reuse of the selected processed frames. Motion estimates, field processing, anatomy and the boundary criterion remain shared. The small same-block increment could reflect head pose, field drift or changes in state. Differences in geometry, contrast or interpolation could contribute to the persistent advantage. These comparisons cannot separate those explanations or quantify a percentage of bias.

## Did reward scores become more stable?

### Matched registrations | verified

The Linux2 [audit](retest-audit.tsv) confirmed both retest receipts, the table and Z image hashes, the motion values and the exact exclusions. All 36 primary A–F rows and eight separate D/G rows matched the earlier reports. The [analysis](../../analysis/retest/stats.py) and checker match participant, visit, run, motion and native fit keys within each A–F outcome and model. The comparisons are descriptive.

- **MID 7** compares reward with neutral anticipation. **Shared Reward 11** sums reward minus punishment across partners. **Shared Reward 14** subtracts the computer effect from the stranger effect.
- **BRS** is the signed spatial correlation of each unthresholded Z map with an independent Brain Reward Signature. **NAcc** is the bilateral nucleus accumbens mean nonzero Z. These yield one number per run. **Visit ICC** is the adjusted intraclass correlation fitted to actual two-run averages. **Paired SD** is the sample SD of adjusted run 2 minus run 1 differences divided by √2, in correlation units for BRS and Z units for NAcc. Smaller values indicate less fluctuation within visits.
- Each strategy used **87 MID runs, 43 complete pairs** and **88 Shared Reward runs, 44 pairs**. Four of 179 eligible runs lacked archived MRIQC motion records. The nested model can use the single unpaired MID run. Visit averages and agreement use complete pairs. These estimates include functional template training visits, unlike the 12 evaluation visits in Figure 1.

The last two columns count people whose adjusted variability fell with D. The first concerns runs within a visit. The second concerns visit means over time. There were no individual ties.

| Outcome | Visit ICC A | D | D−A | Paired SD A | D | D−A | Lower paired SD | Lower SD of visit means |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| MID 7 BRS | .31890 | .32941 | +.010504 | .034157 | .034746 | +.000590 | 1/4 | 2/4 |
| MID 7 NAcc | .054405 | .049221 | −.005184 | .42711 | .42834 | +.001235 | 2/4 | 0/4 |
| Shared 11 BRS | .074672 | .099523 | +.024851 | .029161 | .029136 | −.000025 | 2/4 | 2/4 |
| Shared 11 NAcc | .34671 | .37069 | +.023975 | .47556 | .47766 | +.002098 | 1/4 | 3/4 |
| Shared 14 BRS | .17218 | .19927 | +.027091 | .034658 | .034419 | −.000239 | 3/4 | 3/4 |
| Shared 14 NAcc | .10490 | .091284 | −.013612 | .52461 | .51262 | −.011986 | 3/4 | 2/4 |

D had higher visit ICCs for four outcomes and lower paired SDs for three. The same directions appeared for F versus E. The six outcomes are correlated measurements in four people. Small differences cannot establish equivalence. Individual strategy estimates retain [printed precision](reported-af.tsv). Changes use the [Linux2 differences](retest-deltas.tsv) rounded to six decimals **after** subtraction. These supersede differences previously calculated from rounded reports.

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
| MID 7 BRS | .00019105 → .00021110 | 0 → 0 | .0010585 → .0010934 | +.011546 | +.000612 |
| MID 7 NAcc | .0055254 → .0055003 | 0 → .0011497 | .17993 → .18373 | −.009675 | +.001582 |
| Shared 11 BRS | .000052775 → .000074113 | .00028218 → .00027951 | .00085357 → .00085228 | +.023417 | −.000037 |
| Shared 11 NAcc | .052569 → .058135 | 0 → 0 | .21424 → .21519 | +.020606 | +.001146 |
| Shared 14 BRS | .00019307 → .00021873 | .00039521 → .00041273 | .0012066 → .0011902 | +.024553 | −.000165 |
| Shared 14 NAcc | .0096339 → .0088867 | 0 → 0 | .22849 → .22262 | −.004517 | −.006309 |

For Shared 11 BRS, participant variance increased 40.4% from a small base while V and R fell about 0.95% and 0.15%. That pattern is consistent with greater separation between people. The paired SD barely changed. For Shared 14 NAcc the ICC fell even as paired SD fell. The nested components describe individual runs and do not algebraically decompose the separately fitted visit ICC. A zero variance estimate is a fit at the lower limit. It cannot rule out visit effects.

V can reflect genuine changes in state or scanner conditions. R contains unshared biological and measurement fluctuations. Mood induction between runs could produce genuine differences even after adjusting for average run order. We cannot identify measurement error alone. [All A–F estimates](reported-af.tsv) retain the run and stacked ICCs and all three components. Relative to A, changing just the SBRef field (B or C) moved visit ICCs by at most .00253.

### What was held fixed and what changed

The [matched extraction](../../analysis/retest/comparison.py) reuses one optimally combined native FEAT fit per run and nuisance model across A–F. The unsmoothed primary fit includes six motion parameters, cosine drift terms and nonsteady-frame indicators. Only the sensitivity fit adds six anatomical CompCor terms. Neither task model includes framewise displacement (FD). Both use the archived MRIQC mean FD at the reliability stage. The [original nuisance script](https://github.com/DVS-Lab/night-owls/blob/ec5197ed1dbf74717497ce69452974f096246dc7/code/MakeConfounds.py#L43-L48) included both six components and FD.

The [sampling code](../../analysis/retest/maps.py) uses a common interpolation mask per run across registrations and nuisance models. Support can change across runs, and removing exact zero Z values for ROI means can change the contributing subset. BRS includes zero signature weights. The 25% Harvard–Oxford NAcc source was linearly resampled and thresholded at 0.6 to reconstruct the missing study-grid mask (56 voxels). **All four participants used the exploratory 12-parameter standard-to-T1w FLIRT affine.** Minimum whole-brain Dice was 0.960 and minimum NAcc coverage was 1.000 at reported precision. Complete sampling of a mask does not independently validate its location.

**Sensitivity to nuisance modeling and smoothing.** The archived models targeted 5 mm smoothness on the time series before fitting. The new sensitivity applies a 5 mm Gaussian kernel to fitted Z maps. This does not replicate pre-fit smoothing. In the [56 contrast rows](retest-deltas.tsv), primary rows include counts of lower, tied and higher adjusted SDs. Sensitivity rows report only changes in ICC and paired SD. The D/G models are separate.

- All three BRS visit ICC changes favored corrected BOLD with and without the participant template across all four A–F model variants. Within-visit differences were less robust. For Shared Reward 14 BRS, D−A paired SD changed from **−0.000239** to **+0.000130** with six aCompCor regressors. For 11 it went from **−0.000025** to **+0.000454**. Both reversals persisted with smoothing and for F−E. These are changes in the contrast between registrations. They do not establish whether aCompCor itself helps.
- For Shared Reward 14 NAcc, paired SD fell in all four variants for D−A and F−E. In the primary D−A comparison it fell in three of four people while visit ICC fell and SD of visit means split evenly. This is a candidate for replication. More variable visit means could reflect real within-person change.
- The [fit diagnostics](retest-audit.tsv) count variance estimates at or near zero across models, strategies and the two measures. Of 144 A–F fits at each level, 76 nested fits reached that limit for visit variance and 12 visit-average fits reached it for participant variance. A fitted zero and an undefined script ICC remain distinct. The small number of people makes these estimates particularly sensitive.

**Separate D/G workflow.** The [verified Shared Reward rows](reported-dg.tsv) cover 88 runs and 44 pairs per workflow, with two of 90 runs excluded for missing MRIQC. G uses a static first-time-point field. Both earlier T1w models include FD and six aCompCor terms. Signals, nuisance values, registrations and masks can differ. The retest matched frame keys across workflows. Its D rows cannot be pooled with A–F.

For the partner difference BRS, G−D visit ICC was **+0.002287** while paired SD rose **+0.000784**, with increases in all four participants. Across partners BRS visit ICC fell by 0.014879. For the partner difference NAcc, both run-average ICCs and G's stacked ICC were undefined. Both visit ICCs were zero. These findings concern two full workflows. They do not isolate dynamic correction or cover MID.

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
| Five volumes suffice, or the split resolved the circularity. | The [56-run split](split-final.tsv) supersedes the [45-run interim RMS extract](split-interim.tsv). Five volumes had the lowest group RMS. Scores on other time points favored corrected BOLD even at one volume. Shared anatomy and corrections still limit the inference. |
| Higher ICC means less measurement error. | Paired SD and variance components tell different stories for different outcomes. More sessions improve estimates within each person, but four people still determine between-person variation. A reproducible reduction in matched within-person variability across people, robust to support, smoothing and nuisance choices, would strengthen the precision claim. |
| Static G failed permanently, or its results isolate dynamic correction. | The original frame-zero check rejected small scaled-data conversion differences. [Recovery](https://github.com/DVS-Lab/nosc-fmriprep-precision/commit/27bfe7b) was separate. The [D/G audit](retest-audit.tsv) verified the retest results. The two full workflows also differ in inputs to the model. |

## Evidence and checks

**Freeze.** The initial working tree was clean on `main` at [41d8927edbabd9c634e3f6e396610eff10c98829](https://github.com/DVS-Lab/nosc-fmriprep-precision/tree/41d8927edbabd9c634e3f6e396610eff10c98829). The remote listed only the same `main`. One local worktree. Separate local handoff copies were pilot `6c7788b`, cohort `294117a` and `1d7d508`, SBRef `2865313` and L1stats `4c58a10`. These are development copies. The tagged fMRIPrep source was `db68cd6ec`, Night Owls `ec5197ed` and the Linux2 resource reference `f09eac0a`.

| Evidence | Lineage and status |
|---|---|
| Study inputs | [Frozen manifest](../../manifests/cohort-runs.tsv) at `294117a`. The inventoried 89 MID and 90 Shared Reward runs intersected with the pinned archived MRIQC averages leave two missing runs per task from one additional visit, matching reported counts. The slice-spacing exclusion removes one more MID run relative to the archive. Linux2 confirmed the exact omissions and archived mean FD values for both groups. |
| Core validation | Corrected registrations from `2865313`, [common native analyses](../../docs/l1stats.md) from `4c58a10`, [core validator](https://github.com/DVS-Lab/nosc-fmriprep-precision/tree/f90402c/analysis/validation) at `f90402c`. The earlier completion record showed provenance and an empty issue list. [Reviewed tables](../README.md#verification-and-outstanding-work) at `784e5df`, `26343f7` and `64e4ba9` supply 23 anatomical and 75 functional rows. Figure revision `34b7430`. We checked the tables and participant quantiles, without remeasuring images. No completion inference about supplemental validation. |
| Archive | [Code](../../analysis/retest/archive.py) at `a1e1cd07`, [published archive](../retest/README.md) at `db0ecc87`. The local script, masks, OSF table and motion archive matched all seven [pinned hashes](../../analysis/retest/assets.py). Cached R and portable outputs matched the public tables after normalizing missing values. The participant ranges were regenerated from private agreement rows. |
| Matched retest | [Extractor](../../analysis/retest/comparison.py) from `a1e1cd07`. Linux2 ran [db0ecc878acd](https://github.com/DVS-Lab/nosc-fmriprep-precision/tree/db0ecc878acddda2e78b55beb05a6c27b49e22f7) on a clean `main`. The 15 December UTC check found the runner idle and no logged errors. Both groups passed [receipt, table, MRIQC and Z checks](retest-audit.tsv) with 526 A–F and 352 D/G Z hash entries. One run can contribute multiple hash checks. The [contrast table](retest-deltas.tsv) includes participant directions for the primary models. |
| Split reference | [Design](../../docs/split-reference.md) and clean `main` at [9980ecb8097b](https://github.com/DVS-Lab/nosc-fmriprep-precision/tree/9980ecb8097b148469e12f6e9f25569582fe31ad). The 45-run extract was interim. At 54/56 there was still no receipt. Linux2 recorded **Verified at 03:54:12 UTC on 15 December**. The runner was idle, with no logged errors. The [final counts](split-audit.tsv) and [estimates](split-final.tsv) came from the receipt check and score reconstruction. The earlier `41d8927` plotting commit contributed no measurements. |

### Final Linux2 verification

A [fresh checkout at `05a3623a80b6`](https://github.com/DVS-Lab/nosc-fmriprep-precision/tree/05a3623a80b67684c616747e6ebea28b73bf759e) rechecked the original receipts and regenerated all six aggregate tables from the saved results. The split scores and audit, both primary reliability tables, and the full retest contrast table matched byte for byte. The sixth file, [retest-audit.tsv](retest-audit.tsv), had two transposed diagnostic counts in the D/G row. The checker flagged **7 run 1 fits and 4 run 2 fits** with participant variance at or near zero. The correction leaves every score, ICC, variance estimate, paired SD and sensitivity contrast unchanged.

Both sets of tables now reproduce the identifiers printed by Linux2. The [verification test](../../tests/test_publish_closeout.py) checks these identifiers against the public files, including the audit columns.

- `split-reference-17fc177e73ff43c8` covers the [split results](split-final.tsv) and [audit](split-audit.tsv). In the 100-volume comparison, same-block and opposite-block advantages over the identical SBRef baseline were +0.77931 and +0.77293 percentile points. The directly paired difference was +0.00495 points.
- `retest-1b2d86fc05f1d4af` covers [A–F](reported-af.tsv), [D/G](reported-dg.tsv), [changes and sensitivities](retest-deltas.tsv) and the [corrected audit](retest-audit.tsv). For A–F, the checker confirmed matched observations and the saved visit ICC and paired SD differences across four variants. These used the primary model, 5 mm smoothing of fitted Z maps, six added aCompCor regressors, or both changes. The separate D/G comparison covered the original workflow fits with and without post-fit smoothing.

The [initial closeout](https://github.com/DVS-Lab/nosc-fmriprep-precision/tree/61235e4479f62013e9a92eb86a4173806419cc57/publication/closeout) preceded the final checks. Raw inputs and private receipts stayed on Linux2. Verification used existing results only.

The review used the supplied handoff, available thread excerpts, local notes, saved extracts and repository history. Separate private conversations and omitted messages were not independently reviewed. No transcripts are reproduced. No new preprocessing, task fitting or abstract edit was made.

### Storage after closeout

Keep the frozen Linux2 projects, including their hidden job records and project work directories. The [retention checklist and cleanup commands](../../docs/scratch-closeout.md) cover verified preprocessing scratch, the earlier pilot and the failed G artifacts needed for the original diagnostic.

### Reproduce the checks

<details>
<summary>Repeat the six-file check on Linux2 from a fresh checkout of main</summary>

Start in the directory containing the cohort, split-reference and retest checkouts. The commands use the cohort interpreter and write exports only inside a new reporting checkout. They do not launch a study or push to GitHub. A successful check prints six `MATCH` lines and the checked revision. The initial public-data check runs before the two private receipt checks.

```bash
(
  set -euo pipefail
  export NOSC_PROJECTS="$(pwd -P)"
  d=$(mktemp -d "$NOSC_PROJECTS/nosc-final-XXXXXX")
  git clone -q --depth 1 --branch main https://github.com/DVS-Lab/nosc-fmriprep-precision.git "$d"
  cd "$d"
  git rev-parse HEAD
  NOSC_PYTHON="$(cat "$NOSC_PROJECTS/nosc-fmriprep-precision-cohort/.nosc/python-path")"
  export NOSC_PYTHON
  "$NOSC_PYTHON" -B publication/closeout/reconcile.py
  ./publish-closeout split-reference
  ./publish-closeout retest
  for f in split-final split-audit reported-af reported-dg retest-deltas retest-audit; do
    cmp "publication/closeout/$f.tsv" review/closeout/*/"$f.tsv"
    echo "MATCH $f"
  done
  echo "PASS all six tables at $(git rev-parse --short=12 HEAD)"
)
```

</details>

From the repository root, `python3 publication/closeout/reconcile.py` checks the public denominators, visit signs, archive fits, direction counts, paired differences against report precision, units and ranges. The historical [rounded arithmetic](paired-changes.tsv) and [interim extract](split-interim.tsv) remain available for audit. Use [direct contrasts](retest-deltas.tsv) and the [final split](split-final.tsv) for interpretation.

On Linux2, `python -B -m publication.closeout.check_linux2 PROJECTS` with the cohort interpreter inspects both studies, older reports and registered worktrees. The [checker](check_linux2.py) verifies locks, output hashes, selected frames, input and product stamps, scores and reconstructed tables. It checks motion, exclusions, matching, normalization and reported retest estimates. No analysis is relaunched.

For future runs the [publisher](publish.py) can wait for completion, recheck private receipts and publish only de-identified aggregate tables. See [Linux2 instructions](../../docs/publish-closeout.md) for export, automatic Git publication and failure handling.
