# Night Owls | Which reference lines up better with anatomy?

**[Study closeout](closeout/README.md)** · The final 56-run split and matched reward results are in the closeout. The corrected average retained a +0.773 percentile-point advantage over the separate reference when tested on different time points. Both registration and scoring still use the gray–white boundary.

**Reviewed December 14, 2026** · [Illustrated report](Night-Owls-validation.pdf) · [Night Owls on OpenNeuro](https://openneuro.org/datasets/ds006707/versions/1.1.3) · [Anatomical scores](anatomy.tsv) · [Participant summaries](boundary-by-person.tsv) · [Functional results](reviewed.tsv) · [Methods](../docs/validation.md)

**The answer changed when we scored the same functional image under both registrations.** A separate single-band reference scan (SBRef) appeared to align better when we scored the reference images themselves. When we applied both registrations to the same second-echo mean image, the corrected run average scored higher in all four participants and all 12 evaluation-visit medians. The median difference was small, **+0.79 percentile points**. The comparison measures how well image edges coincide with an anatomical boundary. It cannot establish true registration error.

![The reference images favor the separate scan on average. The same second-echo mean favors the corrected average at all 12 visits.](boundary.png)

[Vector figure](boundary.pdf) · The left panel uses the intersection of all six references and six projected mean images. The right panel uses the intersection of the six projected means alone. Each participant contributed three visits, so the minimum, median and maximum recover all three visit medians without identifying visit order. P1–P4 order participants by their median change. All positive visit medians can coexist with negative changes in individual runs.

## Suggested OHBM text

**Methods.** We compared four MEDIC reference strategies in 56 four-echo runs from 12 visits in four Night Owls participants (OpenNeuro ds006707). We used fMRIPrep 26.0.0rc1, MCFLIRT and run-level FSL boundary-based registration. For each registration, we ranked gradients in the same second-echo mean image at anatomical gray–white boundaries and correlated matched images across visits.

**Results.** Relative to the run-mean field, correcting the single-band reference with the first retained field or early low-motion fields changed median boundary rank by +0.004 and −0.001 percentile points, respectively. Using an average of individually corrected BOLD volumes as the reference raised it by 0.79 points. All 12 visit medians favored that average. Median paired changes in cross-visit correlation were below 0.001.

![Paired changes in gray–white boundary scores and mean-image similarity for the three alternatives to a mean-field single-band reference.](boldref.png)

**Figure caption.** Changes in gray–white boundary rank (A) and cross-visit spatial correlation of mean images (B) relative to a single-band reference corrected with the run-mean field (dashed line). The first two rows use the first retained field or an average of early low-motion fields. The third uses the average of individually corrected BOLD volumes as the reference. Dots show the median paired change across four participants. Bars span their individual medians.

[Vector figure](boldref.pdf) · [High-resolution PNG](boldref.png) · We compared registrations on shared voxels and took medians of paired differences within visits, within people and then across people. The corrected average shares volumes with the evaluation image, so a higher boundary score alone cannot establish greater anatomical accuracy.

### What changed in each comparison

The [Night Owls workflow](../docs/methods.md) used MCFLIRT and volumetric FSL FLIRT for boundary-based registration. The figure compares the four `--medic-boldref` choices with `--bold-coreg-level run`. All four use the same framewise MEDIC correction of the functional series. Each estimate is a paired difference from `mean-field` (A). The single-band reference comes from the shortest-echo magnitude image.

| Option | How the registration reference was made | Boundary change in percentile points | Change in cross-visit mean-image r |
|---|---|---:|---:|
| `first-field` (B) | Correct the separate scan with the first field after initial unstable frames | +0.004 | +0.00002 |
| `early-field` (C) | Correct the separate scan with a low-motion average from the first 30 retained fields | −0.001 | +0.00004 |
| `corrected-bold` (D) | Average individually corrected BOLD volumes, bypassing the separate scan | +0.789 | +0.00062 |

For B and C the ranges of the four participant medians span zero on both measures. For D the ranges are positive on both. The baseline median mean-image correlation was 0.98451, leaving limited room for an increase. The template comparisons below hold the reference type fixed. Adding the participant template changed median boundary rank by −0.029 percentile points with the separate scan and −0.009 with the corrected average.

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

The table gives the median spatial correlation for each registration. Mean images have 56 of 56 matched pairs. Each task effect has 24 of 24 pairs under the primary model.

| Map | A | B | C | D | E | F |
|---|---:|---:|---:|---:|---:|---:|
| Second-echo mean | 0.98451 | 0.98457 | 0.98463 | 0.98540 | 0.98538 | 0.98557 |
| Shared Reward, partner difference | −0.02320 | −0.02298 | −0.02184 | −0.01002 | −0.02164 | −0.01076 |
| Shared Reward, across partners | −0.01870 | −0.01859 | −0.01791 | −0.00837 | −0.01871 | −0.01332 |
| Monetary incentive delay, anticipation | 0.06016 | 0.06125 | 0.06113 | 0.06228 | 0.05904 | 0.05858 |
| Monetary incentive delay, feedback | 0.02245 | 0.02281 | 0.02294 | 0.02954 | 0.02230 | 0.02582 |

We then compare the corrected average with the separate reference, first with direct registration to anatomy (D−A), then with a participant-specific template (F−E). Each range spans the four participant medians.

| Map | D−A | Range | F−E | Range |
|---|---:|---:|---:|---:|
| Second-echo mean | +0.00062 | +0.00020 to +0.00114 | +0.00039 | −0.00007 to +0.00074 |
| Shared Reward, partner difference | +0.00545 | +0.00086 to +0.00971 | +0.00624 | −0.00046 to +0.01394 |
| Shared Reward, across partners | +0.00319 | −0.00040 to +0.00699 | +0.00351 | −0.00084 to +0.00438 |
| Monetary incentive delay, anticipation | +0.00515 | +0.00246 to +0.00690 | +0.00453 | +0.00230 to +0.00625 |
| Monetary incentive delay, feedback | +0.00064 | −0.00611 to +0.01879 | +0.00074 | −0.00257 to +0.01600 |

All four participant medians favored the corrected average for reward anticipation under both registration targets. For Shared Reward partner effects, all four favored it with direct registration, but the template comparison included a small negative change. Both feedback comparisons and the Shared Reward effects summed across partners varied in direction. Absolute task correlations remained close to zero at the group level. The results provide little evidence of strong run-level task-map repeatability.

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

### Did aCompCor change the comparison between references?

For each matched run pair, we calculated D−A with and without the six extra terms and subtracted the primary difference from the aCompCor difference. We restricted both calculations to voxels common to all eight maps (two visits, two references, two models). The first two columns summarize each model on its own four-map support. The third summarizes the paired changes on the eight-map support. Subtracting the first two columns cannot recover it.

| Task effect | Primary D−A | aCompCor D−A | Paired change in D−A | Participant range of paired changes |
|---|---:|---:|---:|---:|
| Shared Reward, partner difference | +0.00545 | +0.00219 | −0.00024 | −0.01011 to +0.00158 |
| Shared Reward, across partners | +0.00319 | +0.00161 | −0.00313 | −0.01454 to +0.00264 |
| Monetary incentive delay, anticipation | +0.00515 | +0.00057 | −0.00466 | −0.01245 to −0.00167 |
| Monetary incentive delay, feedback | +0.00064 | −0.00019 | −0.00036 | −0.00398 to +0.00464 |

For reward anticipation, adding aCompCor shifted the difference toward the separate scan in all four participants. For the other three task effects, the change varied in direction. A smaller group difference between registrations can coexist with improved repeatability under both. These descriptive comparisons do not identify whether the regressors removed neural signal or noise.

## Verification and outstanding work

The Linux2 inventory on December 13 at 8:58 p.m. Eastern (December 14 at 01:58 UTC) verified all 112 A–F and prerequisite jobs, 64 corrected-reference jobs, 201 native means and 1,206 projections, and 179 native fits and 1,074 projections in **each** task model. The original G failures are historical. Recovery had verified 12 of 20 stages, with three running and five pending. The separate legacy Shared Reward workflow had 540 verified fits and 90 blocked. Its estimates are excluded here.

The [core validator at f90402c](https://github.com/DVS-Lab/nosc-fmriprep-precision/tree/f90402c/analysis/validation) measured all 56 pairs in the run started at 9:10 p.m. Eastern. The extract uses corrected registrations `edd7a04a9d15d4cc` and L1stats `3b880b418c4d3750`. The original, mixed reference selection used a motion reference on 188 of 201 runs. It is excluded from the comparisons above. All 201 runs subsequently passed the four-echo magnitude SBRef checks.

The follow-up on December 14 at noon Eastern confirmed a final provenance file and an empty issue list for the core run. The public tables contain 98 pooled estimates. Two extracts from the same core run supplied 58 and 34 estimates, including all six absolute correlations for each primary map and the four paired model interactions. Six full-coverage registration comparisons came from the [earlier extract](https://github.com/DVS-Lab/nosc-fmriprep-precision/blob/784e5df/publication/reviewed.tsv). When rounded values agreed at the same denominator, we retained the higher precision. The participant table preserves the supplied boundary summaries with study IDs removed. Other participant estimates and visit-level tables stay in the private Linux2 review directory.

In `reviewed.tsv`, registration rows give correlations or paired differences. Nuisance rows labeled A and D give the change after adding aCompCor. Nuisance rows labeled D-A give the paired change in the registration difference. To regenerate the plots, run `python3 publication/figures.py` with Matplotlib. Then run `python3 publication/brief.py` with ReportLab and pypdf for the illustrated report.

The [extended validator](../docs/validation.md#additional-analyses) adds several checks. This extract does not establish their completion.

1. **Do motion and field changes predict registration differences?** Examine within-person visit summaries of movement, global field variation and spatially heterogeneous changes, including regions vulnerable to distortion.
2. **Are the effects localized?** Review independent anatomical masks and registration quality before interpreting regional coverage, gradients, task magnitudes and correlations.
3. **What explains the aCompCor results?** Check task–component overlap, design variance, residual variance and contrast uncertainty. Independent physiological measurements could help separate neural effects from task-correlated noise.
4. **What does dynamic correction add?** Verify G’s selected references, field registration and frame identities. G−A compares complete workflows. Isolating time-varying correction would require fixing reference, transforms, masks, frames and model while changing only the field applied during resampling.
