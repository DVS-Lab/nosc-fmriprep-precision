# What does a higher reward ICC mean?

**Archived Night Owls data · four participants · 44 visits · 88 runs per task.** These results use the original smoothed measurements deposited by [Mattoni et al.](https://doi.org/10.1002/hbm.70512) on [OSF](https://osf.io/df5t9/). The [matched A–F and separate D/G comparisons](../closeout/README.md#did-reward-scores-become-more-stable) use different measurements.

**The partner difference had a higher intraclass correlation (ICC) despite more run-to-run variability.** In the archived multiecho fMRIPrep model, the Brain Reward Signature ICC from both runs was 0.367 for the stranger-versus-computer contrast and 0.214 for reward across partners. The estimated between-person variance was 2.36 times as large for the partner difference. Residual variance was also 1.28 times as large. A larger separation between people can raise an ICC even when the measurements fluctuate more.

![Archived multiecho Brain Reward Signature ICCs and absolute variance components](archive.png)

**Figure.** A shows the average of the two run-specific ICCs, the ICC from a model containing both runs and a separate ICC fitted to visit means. B partitions variance in the same signature scores using participant and visit-within-participant random intercepts. The horizontal scale shows absolute variance, multiplied by 1,000. The visit component for MID was estimated at the zero boundary. [Vector graphic](archive.svg)

## Adjusted ICC and agreement

The Monetary Incentive Delay task (MID) contrasts reward versus neutral anticipation. Shared Reward measures reward versus punishment, either summed across partners or as the difference between stranger and computer. NAcc is the mean Z statistic in the nucleus accumbens. BRS is the signed spatial correlation between the unthresholded Z map and the Brain Reward Signature.

|Task contrast|Measure|Mean run ICC|Both runs ICC|Visit mean ICC|Run concordance|Paired SD|
|---|---|---:|---:|---:|---:|---:|
|MID anticipation|NAcc|0.089|0.083|0.145|0.048|0.609|
|MID anticipation|BRS|0.167|0.152|0.301|0.024|0.0390|
|Shared Reward across partners|NAcc|0.228|0.230|0.347|0.280|0.586|
|Shared Reward across partners|BRS|0.220|0.214|0.308|0.339|0.0304|
|Shared Reward partner difference|NAcc|Undefined|0.057|0.000|0.009|0.504|
|Shared Reward partner difference|BRS|0.323|0.367|0.552|0.233|0.0344|

Both run-specific NAcc models for the partner difference reached the zero participant-variance boundary. The original R implementation returned missing values. The separate visit-mean model reports its boundary estimate explicitly. Run concordance is Lin’s descriptive coefficient across raw pairs. Paired SD is the standard deviation of adjusted differences divided by √2. It is in Z units for NAcc and correlation units for BRS.

## What varied within people?

The participant-specific adjusted paired SD ranged from 0.031 to 0.043 for MID BRS, 0.020 to 0.048 for the across-partner BRS and 0.020 to 0.041 for the partner-difference BRS. Each participant contributed 9–12 complete visits. For NAcc the respective ranges were 0.387–0.714, 0.473–0.686 and 0.441–0.556 Z units.

For across-partner BRS, about 24% of the model's within-person variance was shared by the two runs at a visit. The estimate was 6% for the partner difference and at the zero boundary for MID. A visit effect could reflect state, positioning or scanner conditions. Residual differences can include genuine responses to mood induction between runs. Neither component identifies measurement error in isolation. With four participants these estimates are descriptive and sensitive to who is included.

## Reproduction and scope

The [original R script](https://github.com/DVS-Lab/night-owls/blob/ec5197ed1dbf74717497ce69452974f096246dc7/code/Mattoni2025/RetestReliability.R) was executed with only its input paths redirected. Its Shared Reward contrast is the partner difference (14). The paper's methods describe the across-partner contrast (11). We report both. Contrast 11, explicit visit means, variance components and agreement estimates are extensions. The table uses the archived multiecho signal with fMRIPrep confounds. See the [full results](summary.tsv) for the single-echo and TEDANA alternatives. The archived acquisition labels never identify the new registration strategies.

The portable estimator matched all 19 defined adjusted ICCs to within 0.00000005 and all five missing values. We checked the new variance decomposition against six separate R mixed models. [Original ICC comparison](icc-check.tsv) · [Nested model comparison](nested-check.tsv) · [Protocol, deviations and Linux2 instructions](../../docs/retest.md)
