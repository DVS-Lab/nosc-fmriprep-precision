# Final Night Owls validation

Start in a **new sibling checkout** under /ZPOOL/data/projects. The Python launcher selects the cohort interpreter and disables bytecode writes. The status command reads only existing checkouts, receipts, file metadata, host counters and supervisor locks. It never calls a workflow launcher.

```bash
cd /ZPOOL/data/projects &&
v=$(mktemp -d /ZPOOL/data/projects/nosc-validation-XXXXXX) &&
git clone --depth 1 https://github.com/DVS-Lab/nosc-fmriprep-precision.git "$v" &&
cd "$v" && {
    ./validate-nosc status
    ./validate-nosc run
}
```

Use `./validate-nosc status --json` to list outstanding jobs individually. Run as the study owner without sudo. Discovery filters sibling names before checking any files. It recognizes nosc-fmriprep-precision, nosc-l1stats, nosc-sharedreward, nosc-sbref and nosc-validation, including copies with a dash, dot or underscore suffix. Symlinked siblings are skipped. Set NOSC_VALIDATION_CHECKOUTS to a colon-separated list of other explicitly selected study paths for renamed copies. Defaults can be set with NOSC_PROJECTS, NOSC_COHORT_ROOT, NOSC_SBREF_ROOT, NOSC_L1_ROOT and NOSC_PYTHON. Launch and lock state describe activity. Verified jobs require matching generations, software tokens and file sizes and modification times. Native task fits and projections are checked separately against the current cohort and corrected registration sources. Original failed G receipts remain in the historical inventory after recovery. Discrepancies during active writes are a point-in-time snapshot.

Each analysis creates a new private `review/validation-<UTC>/` in this checkout. Read `report.md`, `readout.txt`, `pooled.tsv`, `summary.tsv`, `visits.tsv`, `observations.tsv`, `issues.json` and `provenance.json`. Figures are PDF and PNG. The console extract contains aggregate numbers only. Review coverage and issues before release. Source paths, private run tables, masks and images belong on Linux2.

## Estimands

We use the [preselected 56 evaluation pairs](l1stats.md), including 24 for each task. Run-level scores refer to the held-out run. Pair scores match the nearest training visit with the same task and run index. The primary estimates are medians of runs in each visit, then of visits in each person, then of the four participant summaries. The range and quartiles in a pooled row describe participants, in a participant row they describe visits, and in a visit row they describe runs. Missing scores reduce the numerator. Independent experimental units are participants.

- `boundary_rank` ranks gradients in the **same second-echo mean image** sampled by each registration. The 3 mm T1w evaluation mask comes from the participant's segmentation. The boundary consists of gray voxels with a white-matter face neighbor, inside the eroded brain. All A–F images must be available. We divide the Gaussian-filtered masked data by the Gaussian-filtered common mask (σ 0.65 voxels), then use a central difference and rank the gradient magnitude among eroded common brain voxels. We average ranks on common boundary voxels. Out-of-coverage edges do not receive zero scores.
- `reference_rank` uses the original coverage-penalized reference metric on the corrected registrations. It is a diagnostic for image choice. Image type and support rules can both affect the difference from the common-image metric. `brain_coverage` and `boundary_coverage` use fixed anatomical denominators. Boundary eligibility requires the face neighbors. Matched coverage uses the six-way intersection.
- `distance_to_A_mm` is displacement relative to A. `between_rms_mm` is the unsigned root mean square separation between the two physical sampling transforms throughout the fixed brain. Neither has a ground-truth direction.
- In `maps`, task magnitude and smoothness use common six-way support. Apparent FWHM is 3 mm times sqrt(−2 log(2)/log(ρ)), with ρ the average of three face-neighbor Pearson correlations. Undefined widths are missing. This measures map texture including anatomy and activation. It is a descriptive Gaussian-equivalent width, distinct from estimates based on noise residuals. [Smoothness calculation](https://pmc.ncbi.nlm.nih.gov/articles/PMC5857431/)
- In `repeatability`, a single method uses both maps' intersection. Each difference uses its own four-map intersection. The numerator and denominator for voxels are recoverable from `voxels` and the `pair_coverage` fraction. For a contrast the coverage is the common fraction. Each paired difference precedes aggregation. The `nuisance` analysis compares models within each method on four maps and their registration interactions on eight maps. `interaction_r` is the paired change in a registration difference with six extra components.
- The corrected run average shares acquisitions with the evaluation image. Interpret gradients and repeatability as complementary proxies. Record any sensitivity to coverage, smoothness and nuisance choice. A small sample cannot establish equivalence or a general advantage.

## Additional analyses

Use a **fresh validation clone** with the current code. Keep the cohort, SBRef, Shared Reward and L1stats directories on their original revisions. The following block creates a private directory, records the inventory and runs the common-image and supplemental analyses sequentially. The process is detached. Losing the terminal does not send the job a hangup.

```bash
cd /ZPOOL/data/projects &&
v=$(mktemp -d /ZPOOL/data/projects/nosc-validation-XXXXXX) &&
git clone --depth 1 https://github.com/DVS-Lab/nosc-fmriprep-precision.git "$v" &&
cd "$v" && {
    umask 077
    nohup bash -c './validate-nosc status > inventory.txt; exec ./validate-nosc run --extended --atlas-affine' >validation.log 2>&1 </dev/null &
    printf 'Validation PID %s in %s\n' "$!" "$PWD"
}
```

From this new directory, use `cat inventory.txt` and `tail -n 20 validation.log` to check progress. The common-image analysis runs first. The field and legacy checks can read substantial amounts of 4-D data. A single process runs at reduced scheduling priority with BLAS and OpenMP limited to one thread. No preprocessing or task fits are submitted. Omit `--atlas-affine` to require existing transforms exclusively. Without `--extended`, the default run performs the whole-brain registration, repeatability and paired nuisance comparisons.

The extended run saves the primary tables and an early numerical extract in `review/validation-<UTC>/primary-results/` before inspecting G, FEAT and fieldmaps. This allows the abstract analysis to be reviewed while the larger reads continue. The final report, inventory of issues and file hashes are in its parent directory.

### Distinguishing contrast from alignment

Compare D−A first on the six projected echo means. For a separate check, `matched_reference_rank` and `matched_mean_rank` use the same gradient calculation and the intersection of all six projected mean masks and six reference masks. The original reference rank used a different coverage rule. Inspect person-level changes, support, displacement and width together. A preference for the single-band reference confined to the reference images would be consistent with an influence of image contrast or sharpness. A preference that persists on the same mean images would warrant a test with a measurement independent of both registrations. These comparisons cannot recover a ground-truth transform.

### Motion and time-varying fields

`exposures.tsv` contains both run measurements and summaries for each of the 56 pairs. Motion uses the existing run-specific rigid transforms. We measure absolute changes at the image center and Euler rotation changes scaled to 50 mm. Mean, maximum and fraction exceeding 0.5 mm use all consecutive transitions, omitting the undefined first difference. For a pair we average the two means, take the larger maximum and weight the high-motion fraction by transition count.

For the between-run position proxy we map the same anatomical brain points to scanner coordinates through A and each motion transform. We average positions over retained frames and calculate the root mean square difference between the two visits. This includes registration and scan-origin changes. Independent scanner tracking would be needed to separate these effects from true head position.

Fieldmaps must be in Hz. For each visit we sample the 4-D field using A and each retained frame's head-motion transform. Both visits use the eroded overlap of the same participant's anatomical brain and A's mean-image supports. Only voxels finite at every retained frame and not identically zero in either visit contribute. The global statistic is the temporal standard deviation of the spatial mean. The heterogeneous statistic is the square root of the average voxelwise temporal variance after removing each frame's spatial mean. Both use sample variances. Pair-level predictors average the two visit statistics.

`associations.tsv` relates spatial changes to held-out run measurements and repeatability changes to paired measurements. Between-run position always uses both visits. Each predictor and response is summarized over the same eligible runs within each evaluation visit. Estimate one slope and Spearman correlation per person with three visits, then take the median of available estimates. Constant predictors have no slope. These exploratory associations have very low precision and cannot separate task composition, motion and field effects.

### Independent regions

We use the [FSL Harvard–Oxford atlases](https://fsl.fmrib.ox.ac.uk/fsl/docs/other/datasets.html) with the 25% maximum-probability labels at 2 mm. The [XML indices and label images](https://pages.fmrib.ox.ac.uk/fsl/fslpy/fsl.data.atlases.html) are checked against the local installation. Exact labels are in [regions.py](../analysis/validation/regions.py). Bilateral accumbens approximates ventral striatum. Frontal medial cortex approximates ventromedial prefrontal cortex. Frontal orbital cortex defines the orbitofrontal region. Anterior and posterior temporal fusiform and temporal occipital fusiform cortex approximate ventral temporal cortex.

We first use a verified MNI152NLin6Asym to participant T1w transform or compose a local TemplateFlow bridge with a verified MNI152NLin2009cAsym to T1w transform. A lone 2009c transform is insufficient. If neither is available, the optional `--atlas-affine` fallback estimates a 12-parameter FSL FLIRT transform of the template brain to the brain-masked T1w image. It uses no functional measurements. Nearest-neighbor interpolation preserves labels. Require whole-brain Dice of at least 0.80 and ten mapped anatomical voxels per region. These screening thresholds are analysis choices. Inspect each private `regions/<participant>/check-placement.png` before reporting results, particularly for small regions and affine fits.

Each region uses the whole-brain gradient percentile scale, restricted to its eligible gray–white edge voxels. Regions with fewer than three common boundary voxels have no rank. Coverage, regional displacement, mean signal relative to the brain median, signed and absolute task effects, and cross-visit correlations appear in the same tables as the brain-wide results. An absent region contributes no estimate. Check participant counts and atlas exclusions in `provenance.json` and `issues.json`.

### First-level models

We compare the original motion, cosine and nonsteady-frame model with the same design plus six aCompCor columns. The code checks the actual FEAT matrices and contrasts, common optimal combination and identical nuisance columns. Each task column is correlated with each component before and after projecting out an intercept and the original nuisance columns. Joint partial R² measures how much of the residualized task column all six residualized components explain. Constant event terms remain unavailable. See `design-associations.tsv` and `design-summary.tsv`.

The design variance factor compares squared norms of the contrast times the design pseudoinverse, with versus without components. This is an unwhitened design diagnostic. We separately compare the fitted contrast magnitude, residual variance and square root of the fitted contrast variance within the two native fit masks and the fixed A mapping of each anatomical region. FEAT's variance images were not included in the original receipt. We check grid, finite values, nonnegative variance and stability during reading, and record fresh SHA-256 values in `auxiliary-stats.tsv`. The original receipt covers primary contrasts and designs. A new hash cannot verify an earlier state of a variance image.

`glm` and `design` use held-out runs. The corresponding `_all_runs` rows describe all eligible task runs. Neither estimates a registration effect. Declining magnitude with high task overlap is consistent with attenuation, while reduced residual variance and reduced contrast uncertainty support a noise reduction explanation. Both processes can coexist. Task-correlated noise and neural activity are not identifiable from these diagnostics alone.

### Static workflow

Only the verified recovery tree can contribute G measurements. `G-audit.tsv` records the actual reference source for minimal and full G, membership in the static field subset, FLIRT provenance, run-to-anatomy and run-to-field identifiers, and the static Hz map checks. The fieldmap and anatomical transforms must be finite and invertible. A missing, ambiguous, phase or inconsistent reference prevents inclusion. Corrected A must have used the verified magnitude single-band image.

The G−A comparison uses matched second-echo frame identities, motion, echo time, repetition time and four-map support. Examine the whole-workflow and source-stratified estimates separately. A change in reference construction, field registration, masking or other steps can contribute to G−A. An isolated static-versus-dynamic experiment would require holding all of those choices fixed.

### Publication review

Check the verified job counts, the common-image denominator of 56, both tasks' planned 24 pairs and `issues.json`. Compare `comparison-to-reviewed.tsv` against the [anatomical](../publication/anatomy.tsv) and [functional](../publication/reviewed.tsv) Linux2 tables. The comparison checks all 64 pooled results, including participant and visit counts, observed and expected counts, medians and participant ranges. The [per-person table](../publication/boundary-by-person.tsv) separately records the primary D−A result. Coverage changes require inspection separately from numerical disagreements. Do not combine the earlier mixed-reference or separate Shared Reward workflow estimates with the corrected common-signal results. Only manually reviewed aggregate tables and plots belong in the public repository.
