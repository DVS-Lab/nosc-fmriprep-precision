# Night Owls | Which reference lines up better with anatomy?

**December 13, 2026, Eastern time** · [Three-page report](Night-Owls-validation.pdf) · [Night Owls on OpenNeuro](https://openneuro.org/datasets/ds006707/versions/1.1.3) · [Anatomical scores](anatomy.tsv) · [Participant summaries](boundary-by-person.tsv) · [Functional results](reviewed.tsv) · [Methods](../docs/validation.md)

**The answer changed when we scored the same functional image under both registrations.** A separate single-band reference scan (SBRef) appeared to align better when we scored the reference images themselves. When we applied both registrations to the same second-echo mean image, the corrected run average scored higher in all four participants and all 12 evaluation-visit medians. The median difference was small, **+0.79 percentile points**. The comparison measures how well image edges coincide with an anatomical boundary. It cannot establish true registration error.

![The reference images favor the separate scan on average. The same second-echo mean favors the corrected average at all 12 visits.](boundary.png)

[Vector figure](boundary.pdf) · The left panel uses the intersection of all six references and six projected mean images. The right panel uses the intersection of the six projected means alone. Each participant contributed three visits, so the minimum, median and maximum recover all three visit medians without identifying visit order. P1–P4 order participants by their median change. All positive visit medians can coexist with negative changes in individual runs.

## OHBM draft

**Methods.** In four intensively sampled Night Owls participants, we evaluated six fMRIPrep 26.0.0rc1 registration strategies using 56 four-echo runs from 12 evaluation visits. All used dynamic MEDIC distortion correction. We applied each registration to the same within-run second-echo mean and ranked functional image gradients at T1-weighted gray–white boundaries on shared voxels. We also correlated unthresholded task effects across visits matched by task and run number. We summarized paired differences within visits, then within and across participants.

**Results.** On identical voxels, replacing a separate single-band reference with an average of individually corrected volumes decreased median boundary rank by 0.88 percentile points when scoring the references themselves but increased it by 0.86 points when scoring the same functional image. Across the full common-image mask, the increase was 0.79 points (participant range 0.44–0.95), with positive medians at all 12 visits. Cross-visit spatial correlations increased slightly for Shared Reward partner effects and monetary reward anticipation (median changes +0.00545 and +0.00515, respectively, 24 pairs each). Absolute task correlations were low.

## Why scoring the reference can be misleading

The two registrations differ in how they define a run's reference. A corrects the separate magnitude SBRef with the mean field after initial unstable frames. D averages individually corrected functional volumes. Both use direct run-to-anatomy registration. To test each transform, we ask whether the functional image changes sharply where the anatomical segmentation places the gray–white boundary. We rank those changes relative to gradients elsewhere in the brain. A higher score means stronger image edges at that boundary. The score can change with contrast, blur and coverage even when the anatomy is stationary.

Changes are paired D minus A in percentile points, except for the template comparison F minus E. Ranges span the four participant medians.

| Image scored | Voxels and scoring rule | Median change | Participant range |
|---|---|---:|---:|
| Each method’s own reference | Original score, which penalizes missing boundary coverage | −4.828 | −7.533 to −2.595 |
| Each method’s own reference | Same voxels and gradient calculation for all 12 images | −0.882 | −2.187 to +0.589 |
| Identical second-echo mean | Same voxels and calculation as the preceding row | +0.864 | +0.461 to +1.154 |
| Identical second-echo mean, primary analysis | Voxels shared by all six projected means | +0.789 | +0.445 to +0.947 |
| Identical second-echo mean, with participant templates (F−E) | Voxels shared by all six projected means | +0.643 | +0.325 to +0.869 |

The clearest comparison is between the second and third rows. Changing the scored image reverses the group result while holding the scoring rule and voxel set fixed. This supports a role for reference-image properties. Higher SBRef contrast is one plausible explanation. Contrast, signal-to-noise ratio and sharpness were not manipulated independently. The first and second rows also differ in the handling of missing data and smoothing near mask edges, so their difference cannot be assigned entirely to coverage.

The corrected average's reference mask covered 4.939 percentage points less of the anatomical brain. For the projected means, the individual masks differed by only −0.013 percentage points in brain coverage and −0.021 in boundary coverage. The two transforms sampled locations **0.943 mm apart** in root mean square distance (participant range 0.667–1.386 mm). This measures disagreement between transforms. The direction of anatomical error is unknown. Apparent smoothness of the projected means was 0.102 mm lower with D, so increased blurring under D is an unlikely explanation for the higher score.

D uses some of the same acquisitions as the evaluation mean. Both registration and evaluation also depend on the participant's anatomy. These dependencies can favor particular solutions. An independent functional acquisition or a split of the volumes used to construct and evaluate the references would strengthen this test.

## Six registration strategies

We used 201 eligible runs across 45 functional visits. Two additional runs had incompatible slice spacing or mismatched magnitude and phase frame counts. Each participant contributed 14 held-out runs across three visits. Evaluation visits were excluded from the functional template intensities. The anatomical template used all eligible T1w images. [Inventory and exceptions](../docs/cohort.md)

| Method | Registration reference | Registration target | Median common-image boundary rank |
|---|---|---|---:|
| A | SBRef, run-mean field | Anatomy | 0.52565 |
| B | SBRef, first retained field | Anatomy | 0.52548 |
| C | SBRef, early low-motion fields | Anatomy | 0.52563 |
| D | Average of corrected volumes | Anatomy | 0.53380 |
| E | SBRef, run-mean field | Participant template, then anatomy | 0.52552 |
| F | Average of corrected volumes | Participant template, then anatomy | 0.53333 |

Changing the field used to correct the SBRef had little effect on the common-image score (B−A +0.00004, C−A −0.00001). Adding a participant template also produced small, mixed changes (E−A −0.00029, F−D −0.00009). Paired differences are computed before aggregation. Subtracting displayed group medians need not reproduce them.

## Repeatability across visits

Each held-out run was matched to the nearest eligible training visit with the same task and run number, breaking ties toward the earlier visit. We measured within-person spatial Pearson correlations of unthresholded images. Absolute correlations use the two maps’ overlap. Paired changes use the same four-map overlap for both methods. We took medians across runs within visits, across visits within each participant, then across participants. The study has four independent people. This analysis does not estimate between-person reliability or stability of individual differences.

| Map | Pairs | A, median r | D, median r | Paired change | Participant range of changes |
|---|---:|---:|---:|---:|---:|
| Second-echo mean | 56 | 0.98451 | 0.98540 | +0.00062 | +0.00020 to +0.00114 |
| Shared Reward, stranger versus computer | 24 | −0.02320 | −0.01002 | +0.00545 | +0.00086 to +0.00971 |
| Shared Reward, across partners | 24 | −0.01870 | −0.00837 | +0.00319 | −0.00040 to +0.00699 |
| Monetary incentive delay, anticipation | 24 | 0.06016 | 0.06228 | +0.00515 | +0.00246 to +0.00690 |
| Monetary incentive delay, feedback | 24 | 0.02245 | 0.02954 | +0.00064 | −0.00611 to +0.01879 |

All four participant medians favored D for the Shared Reward partner contrast and monetary reward anticipation. Absolute correlations for those task maps remained close to zero. The results provide little evidence of strong run-level task-map repeatability. They do not establish that the small changes are practically important.

![Changes in cross-visit correlation with participant ranges](registration.png)

The first retained field versus the mean field changed median correlation by +0.00002 for mean images and +0.00024 for Shared Reward partner maps. Adding a template changed these scores by +0.00041 and −0.00132 with the SBRef, and −0.00006 and −0.00055 with the corrected average. [Vector figure](registration.pdf)

## Sensitivity to six aCompCor regressors

The primary model used optimally combined echoes, six motion parameters, cosine drift terms and one indicator per unstable initial frame. We then added the first six anatomical CompCor (aCompCor) time courses while keeping the signal, frames, task design and registration fixed. The entries below are changes in spatial correlation after adding those regressors. Each task has 24 of 24 matched pairs. [First-level model](../docs/l1stats.md)

| Task effect | Separate scan (A) | Corrected average (D) |
|---|---:|---:|
| Shared Reward, stranger minus computer difference in reward versus punishment | −0.00469 | −0.00269 |
| Shared Reward, sum of reward versus punishment across partners | −0.00545 | −0.01764 |
| Monetary incentive delay, reward versus neutral anticipation | +0.00560 | +0.00233 |
| Monetary incentive delay, positive versus negative feedback | +0.00745 | +0.00616 |

![Paired change in task-map repeatability after adding six component regressors](components.png)

All eight comparisons included both positive and negative participant medians. With the final monetary incentive delay pair included, the median change for anticipation switched from negative to positive under both registrations. The earlier 23-pair estimate was sensitive to incomplete coverage. The full sample does not establish a uniform benefit or harm. [Vector figure](components.pdf)

With the six additional terms, the D−A differences were +0.00219 for Shared Reward partner effects (−0.00362 to +0.00980) and +0.00057 for anticipation (−0.00684 to +0.00493). Both ranges now span zero. The paired registration-by-model interaction requires the same eight maps’ overlap before aggregation. These separate medians cannot establish the interaction or identify removed neural signal.

## Verification and outstanding work

The Linux2 inventory on December 13 at 8:58 p.m. Eastern (December 14 at 01:58 UTC) verified all 112 A–F and prerequisite jobs, 64 corrected-reference jobs, 201 native means and 1,206 projections, and 179 native fits and 1,074 projections in **each** task model. The original G failures are historical. Recovery had verified 12 of 20 stages, with three running and five pending. The separate legacy Shared Reward workflow had 540 verified fits and 90 blocked. Its estimates are excluded here.

The [core validator at f90402c](https://github.com/DVS-Lab/nosc-fmriprep-precision/tree/f90402c/analysis/validation) measured all 56 pairs in the run started at 9:10 p.m. Eastern. The extract uses corrected registrations `edd7a04a9d15d4cc` and L1stats `3b880b418c4d3750`. The original, mixed reference selection used a motion reference on 188 of 201 runs. It is excluded from the comparisons above. All 201 runs subsequently passed the four-echo magnitude SBRef checks.

The public tables contain 58 pooled values from the complete core extract and six additional full-coverage registration comparisons from the [earlier extract](https://github.com/DVS-Lab/nosc-fmriprep-precision/blob/784e5df/publication/reviewed.tsv). When rounded values agreed at the same denominator, we retained the higher precision. All four incomplete monetary incentive delay component comparisons have been replaced. The participant table preserves all supplied summary statistics with study IDs removed. To regenerate the plots, run `python3 publication/figures.py` with Matplotlib. Then run `python3 publication/brief.py` with ReportLab and pypdf for the illustrated brief. Additional estimates and visit-level tables stay in the private Linux2 review directory.

The [extended validator](../docs/validation.md#additional-analyses) adds several checks. This extract does not establish their completion.

1. **Do motion and field changes predict registration differences?** Examine within-person visit summaries of movement, global field variation and spatially heterogeneous changes, including regions vulnerable to distortion.
2. **Are the effects localized?** Review independent anatomical masks and registration quality before interpreting regional coverage, gradients, task magnitudes and correlations.
3. **What explains the aCompCor results?** Check task–component overlap, design variance, residual variance and contrast uncertainty. Independent physiological measurements could help separate neural effects from task-correlated noise.
4. **What does dynamic correction add?** Verify G’s selected references, field registration and frame identities. G−A compares complete workflows. Isolating time-varying correction would require fixing reference, transforms, masks, frames and model while changing only the field applied during resampling.
