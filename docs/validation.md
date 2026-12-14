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
