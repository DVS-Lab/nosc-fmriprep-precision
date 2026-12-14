# Night Owls | Registration and functional repeatability

**Reviewed December 13, 2026** · [OpenNeuro ds006707 v1.1.3](https://openneuro.org/datasets/ds006707/versions/1.1.3) · [Aggregate table](reviewed.tsv) · [Validation code and methods](../docs/validation.md)

Using a corrected run average in place of the separate single-band reference scan increased the cross-visit spatial correlation of Shared Reward partner-effect maps by a median **0.00545** across four participants. All four participant medians were positive. Adding six anatomical CompCor (aCompCor) nuisance regressors reduced the median difference to **0.00219**, with changes in both directions across participants. These are small, descriptive differences in within-person spatial repeatability. Anatomical accuracy and the neural origin of reproducible signal remain open questions.

## OHBM draft

**Methods.** We evaluated six functional-to-anatomical registration strategies in four participants with repeated four-echo fMRI in Night Owls. Using fMRIPrep 26.0.0rc1 with dynamic distortion correction, we projected each run's fixed second-echo mean and native-space task effects through each registration. We correlated maps across visits matched by task and run number on common voxel support. Paired changes in Pearson correlation were summarized by visit and then participant.

**Results.** Replacing a separate single-band reference corrected with the run-mean field with an average of individually corrected volumes increased median cross-visit correlation by 0.00062 for mean images (56 pairs) and 0.00545 for the stranger-versus-computer difference in reward response (24 pairs, participant range +0.00086 to +0.00971). With six additional aCompCor regressors, the latter difference was +0.00219 (range −0.00362 to +0.00980). Participant templates produced small, mixed changes in task-map repeatability.

## What was compared

The frozen sample has 201 eligible functional runs across 45 visits. Two additional acquisitions had incompatible slice spacing or unmatched magnitude and phase frames. Three evaluation visits per participant supplied 56 runs. Each was matched to the nearest eligible training visit with the same task and run number, breaking ties toward the earlier visit. Evaluation images were excluded from functional template intensities. The common anatomical template used all eligible T1w images. [Inventory and exceptions](../docs/cohort.md)

Each comparison uses the same native signal and task fit across methods. The primary first-level models used optimally combined echoes, six motion parameters, cosine drift terms and one indicator per nonsteady initial frame. We used unthresholded effects, evaluated spatial Pearson correlations within a person, and computed each registration difference over the intersection of four map masks. Medians were taken across runs in each visit, visits in each person and finally people. Ranges describe the four participant medians. All repeated measurements come from four independent participants. [Analysis details](../docs/l1stats.md)

A uses the separate reference with a mean distortion field. B uses the first field after nonsteady volumes and C the early low-motion average. D averages individually corrected functional volumes. A–D register directly to anatomy. E and F use participant templates with the reference choices from A and D. All six retain time-varying distortion correction for the functional series.

## Registration results

| Change | Mean echo 2, 56 pairs | Shared Reward partner effect, 24 pairs |
|---|---:|---:|
| Corrected average versus separate scan, D−A | +0.00062 | +0.00545 |
| First versus mean field for the separate scan, B−A | +0.00002 | +0.00024 |
| Add a participant template to the separate scan, E−A | +0.00041 | −0.00132 |
| Add a participant template to the corrected average, F−D | −0.00006 | −0.00055 |

![Changes in map repeatability with participant ranges](registration.png)

Using the first retained field to unwarp the separate scan produced near-zero median changes in both outcomes. The small benefit for mean images from adding a template to the separate scan occurred in all four participants. The template changes for the task maps spanned zero. Assessing equivalence would require a prespecified margin and a larger independent sample. [Vector figure](registration.pdf)

## Adding aCompCor

We held the registration fixed and changed only the six component time courses in the task model. Positive values mean higher repeatability with the components. The Shared Reward partner effect is (reward minus punishment for a stranger) minus (reward minus punishment for a computer). The second Shared Reward effect sums the differences across partners.

| Task effect | Separate scan (A) | Corrected average (D) | Pairs |
|---|---:|---:|---:|
| Shared Reward, partner difference | −0.00469 | −0.00269 | 24/24 |
| Shared Reward, across partners | −0.00545 | −0.01764 | 24/24 |
| Monetary incentive delay, reward versus neutral anticipation | −0.02660 | −0.03886 | 23/24 |
| Monetary incentive delay, positive versus negative feedback | +0.00745 | +0.00616 | 23/24 |

![Change in repeatability when adding six component regressors](components.png)

Every range includes participant medians on both sides of zero. The two monetary incentive delay outcomes moved in opposite directions. The median registration differences above and the medians for adding components estimate different quantities. Their subtraction does not estimate the paired interaction. The validation code computes that interaction on eight-map support before aggregation. [Vector figure](components.pdf)

## Scope of the evidence

The comparison of the original reference images showed a lower gradient rank at gray–white boundaries with D (median D−A −0.03957). That first analysis mixed reference types. The original A workflow used a motion reference on 188 of 201 runs and a single-band reference on 13. The subsequent corrected reference run verified all four magnitude echoes for all 201 runs. The task and mean-image results above use the corrected registrations. Cross-visit stability of a mean image cannot resolve the boundary question.

The table contains the aggregate rows available in the December 13 Linux2 extracts from L1stats `3b880b418c4d3750` using corrected registrations `edd7a04a9d15d4cc`. The primary and sensitivity registration rows preserve five-decimal report precision. Component changes use the supplied paired summary precision. The missing monetary incentive delay pair is retained in the denominator. Recreate the plots with `python3 publication/figures.py`. New validation runs compare matching denominators against this snapshot in `comparison-to-reviewed.tsv`.

Absolute corrected correlations, C−A and F−E, matched boundary ranks, regional estimates, field and motion associations, FEAT diagnostics and verified G comparisons require the Linux2 derivative review. Their absence from the extract gives no direction of effect. The earlier independent Shared Reward workflow used different data and nuisance models and is excluded from these estimates.

## Open questions and follow-up experiments

1. **Does the apparent boundary disadvantage persist on a fixed measurement?** Check matched edge ranks alongside coverage, apparent smoothness and transform displacement. An independently acquired evaluation image would reduce the dependence between D/F registration and the BOLD measurements used to score it.
2. **Does head position or field variability explain heterogeneous effects?** Inspect visit-level estimates within each participant, with particular attention to orbitofrontal cortex and ventral temporal regions. Replicate any pattern with more visits and independent participants.
3. **Do the components remove task-related variance or noise?** Compare task overlap, design variance factors, effect magnitudes, residual variances and contrast standard errors. Independent physiological recordings and a replication sample would help distinguish these explanations.
4. **What does time-varying correction contribute?** After auditing G, report G−A as a comparison of complete workflows. A later targeted resampling study could hold the reference, transforms, masks, retained frames and first-level model fixed, changing only the field applied to each volume.
