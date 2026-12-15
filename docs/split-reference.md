# Does averaging more corrected BOLD volumes help registration?

[Final results for 56 runs](../publication/closeout/README.md#does-averaging-help) · [Automatically publish verified tables](publish-closeout.md)

The [initial comparison](../publication/README.md) gave the corrected run average a small advantage over a separate single-band reference scan (SBRef) on one anatomical measure. The two images used to estimate and evaluate the registration came from different echoes at the same times. This follow-up tests how the advantage changes when the echoes come from different parts of the run.

## Start on Linux2

Keep the original cohort and corrected SBRef directories in place. The new checkout reads their verified products. It writes under its own ignored `.nosc/split-reference/` directory. Use the same unprivileged account as the original runs.

```bash
cd /ZPOOL/data/projects &&
git clone --depth 1 https://github.com/DVS-Lab/nosc-fmriprep-precision.git nosc-split-reference &&
cd nosc-split-reference &&
./split-reference launch --jobs 8
```

The supervisor runs in a separate session with no terminal input. It checks the saved inputs and container, runs all 12 registrations and both scoring directions for one run, then permits up to eight runs at once. The default without `--jobs` is six. Each worker runs one registration at a time at lower priority. Admission allows 6 GiB per worker, keeps 24 GiB and 16 CPUs in reserve and protects the existing 700 GiB disk reserve. The supervisor leaves previous attempts in place. It stops on a first-run failure.

```bash
cd /ZPOOL/data/projects/nosc-split-reference
./split-reference status
```

Status shows current work, an approximate time remaining after three new runs and the numerical report when verified. Use `./split-reference log` for the supervisor log path and `./split-reference results` for the private report directory. Each active run also has a `registration.log` in the work directory printed by the supervisor. To resume an interrupted experiment, run the same launch command in the existing checkout. A lock prevents a duplicate supervisor there. Verified runs with unchanged inputs and output stamps are reused. Each launch writes its own report and final receipt.

## Plot early versus late displacement alone

The [plotting script](../code/plot_split_disagreement.py) reads an existing summary. It uses the six recorded volume counts on a logarithmic axis, in order from 1 to 100. For each run, we map the same anatomical brain coordinates through the two registrations and calculate the root mean square distance in millimeters. Each fine line shows one participant’s median across visits after taking medians across runs within visits. The heavy line shows the median across the four participants. Lower values mean closer agreement. Both estimates share the motion reference, field processing and anatomy, so agreement alone cannot establish accuracy.

On Linux2, this creates a separate checkout for plotting and leaves the active study untouched.

```bash
cd /ZPOOL/data/projects &&
plotdir=$(mktemp -d /ZPOOL/data/projects/nosc-rms-XXXXXX) &&
git clone --depth 1 https://github.com/DVS-Lab/nosc-fmriprep-precision.git "$plotdir" &&
q=$(./nosc-split-reference/split-reference results) &&
py=$(cat nosc-fmriprep-precision-cohort/.nosc/python-path) &&
"$py" "$plotdir/code/plot_split_disagreement.py" "$q" "$plotdir/figures"
```

The plotter writes a PDF, PNG, SVG and de-identified TSV. Without a verified receipt it marks the figure interim. Run the last command again in the same shell after verification to create the final files. For final results, it checks the SHA-256 of the summary and the 56-run denominator. The paired change printed for 100 versus 1 volume is calculated within run before aggregation. It can differ from subtracting the plotted medians.

## Frozen comparison

1. Use all 56 [held-out runs](../manifests/cohort-runs.tsv) from 12 visits in four people. Each contributes 14 runs. The original full-A outputs supply individually motion- and distortion-corrected native echoes. The [SBRef analysis](sbref.md) supplies the audited A registration, which used a separate shortest-echo magnitude SBRef corrected with the motion-aligned mean field, and D, the original whole-run corrected BOLD registration.
2. Omit initial nonsteady frames. Use the first and last 100 retained time points and require at least 20 unused frames in between. In each block average 1, 5, 10, 20, 50 or 100 first-echo volumes. Selections are nested and spread across the block. A hash of the run name sets a common starting offset for both blocks. No image quality or outcome determines which frames enter. Each attempt records the original zero-based indices in `frames.json`.
3. Recreate the bias-corrected reference and the six-degree-of-freedom run-to-anatomy registration using the [pinned fMRIPrep workflow](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/workflows/bold/registration.py#L467-L699). The volumetric path initializes with `mri_coreg` and refines with FSL FLIRT boundary-based registration. No surface reconstruction, motion estimation, field estimation, new task modeling or full fMRIPrep execution is needed. There are 672 new registrations.
4. For each test block, keep its 100-volume second-echo mean fixed. Compare the transform estimated on the opposite block with the transform estimated on the same block, and with the existing A and D transforms. Reverse the blocks. Use one linear interpolation per projection on the same 3 mm T1w grid and the same measurable voxels across both blocks and all 14 transforms. Report retained boundary coverage.
5. Use the [common-image gray–white boundary score](validation.md). Higher means the functional image has relatively strong intensity gradients where anatomy places the gray–white boundary. Score differences are in percentile points. Independently, calculate the root mean square distance in millimeters between early and late transforms applied to the same anatomical brain coordinates. Lower means greater agreement.
6. Compute paired differences before aggregation. Average the two directions per run. Take medians over runs per visit, visits per participant, then across four participants. The two blocks and reference sizes are repeated measurements. This is an exploratory analysis.

## Reading the result

- **Averaging.** The main contrast is 100 minus 1 volume on the opposite block. A rise in held-out scores with more volumes accompanied by smaller discrepancies between early and late registrations would support a benefit from averaging. A gain with one volume would also be consistent with a closer geometric match or differences in SBRef realignment.
- **Shared time points.** A positive same-block minus opposite-block difference, especially with 100 volumes, suggests that matching the acquisition period helps. Head position, field drift and physiological state can also produce a difference.
- **Limits.** The split separates processed time indices. The two blocks share a motion reference, motion and field processing, and anatomy. [The saved echoes](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/workflows/bold/fit.py#L983-L1086) can include slice timing interpolation. [The original D reference](https://github.com/nipreps/fmriprep/blob/26.0.0rc1/fmriprep/workflows/bold/fit.py#L723-L761) is built earlier. D is a descriptive control. Registration and the boundary score both use anatomy. These checks cannot isolate the physical signal-to-noise ratio, establish true anatomical accuracy or substitute for cross-visit reliability.

The verified directory contains `report.md`, `split.png`, `directions.tsv`, `runs.tsv`, `visits.tsv`, `summary.tsv` and `verified.json`. Partial tables include missing runs for coverage checks. Use the verified report for interpretation.

## Separate feasibility question about functional connectivity

[Lynch and colleagues](https://pubmed.ncbi.nlm.nih.gov/42330956/) measure how much of each seed’s connectivity pattern can be explained by canonical network maps. Their [Network Similarity Index software](https://github.com/cjl2007/pfm-nsi#quick-start) accepts a cortical CIFTI time series on fsLR-32k or fsaverage6. The latter requires Connectome Workbench. The present experiment produced volumetric images. The frozen inventory contains 22 eligible rest runs, about 41–63 minutes per person before censoring. An A versus D comparison would require corresponding individual surface geometry, identical denoising, retained frames, surface sampling and seed targets. No NSI score is computed here.
