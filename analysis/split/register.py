"""Run inside the pinned fMRIPrep image. No BIDS workflow, motion fit or field fit."""

from pathlib import Path
import sys


def workflow(work, anatomy, key):
    from fmriprep.workflows.bold.registration import init_fsl_bbr_wf
    from nipype.interfaces.io import ExportFile
    import nipype.pipeline.engine as pe
    from niworkflows.func.util import init_enhance_and_skullstrip_bold_wf

    graph = pe.Workflow(name="fit_" + key, base_dir=str(work / "nodes"))
    enhance = init_enhance_and_skullstrip_bold_wf(omp_nthreads=1)
    enhance.inputs.inputnode.in_file = str(work / (key + ".nii.gz"))
    bbr = init_fsl_bbr_wf(
        use_bbr=True, bold2anat_dof=6, bold2anat_init="t1w", omp_nthreads=1, sloppy=False
    )
    bbr.inputs.inputnode.t1w_preproc = str(anatomy / "t1.nii.gz")
    bbr.inputs.inputnode.t1w_mask = str(anatomy / "mask.nii.gz")
    bbr.inputs.inputnode.t1w_dseg = str(anatomy / "dseg.nii.gz")
    export = pe.Node(
        ExportFile(out_file=str(work / (key + ".txt")), check_extension=False),
        name="save_transform",
    )
    # As in rc1's run-level workflow, use the bias-corrected reference itself.
    graph.connect(enhance, "outputnode.bias_corrected_file", bbr, "inputnode.in_file")
    graph.connect(bbr, "outputnode.itk_bold_to_t1", export, "in_file")
    return graph


def main(keys):
    import os
    from importlib.metadata import version
    import nipype

    if version("fmriprep") != "26.0.0rc1":
        raise RuntimeError("Unexpected fMRIPrep image")
    os.environ["ANTS_RANDOM_SEED"] = "20261214"
    nipype.config.update_config(
        {"execution": {"stop_on_first_crash": "true", "crashdump_dir": "/work"}}
    )
    for index, key in enumerate(keys, 1):
        print(f"Registration {index}/{len(keys)} {key}", flush=True)
        workflow(Path("/work"), Path("/split-anat"), key).run(plugin="Linear")


if __name__ == "__main__":
    main(sys.argv[1:])
