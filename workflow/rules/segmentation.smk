#######################################
#              Functions              #
#######################################

def _use_gpu() -> bool:
    return get_dict_value(
        config,
        "gpu",
        "available",
        replace_none=False,
    )

def get_slurm_gpu_partition_name(wildcards) -> str:
    return get_dict_value(
        config,
        "gpu",
        "partition_name",
        replace_none="gpu",
    )

def get_slurm_extra(wildcards, num_device: int = 1) -> str:
    return f"--gres=gpu:{num_device}" if _use_gpu() else ""

def get_link_morphology_cmd(wildcards) -> str:
    """
    Command run after xeniumranger as `<cmd> normalised_results/outs [<input bundle>]`: replaces the copied
    morphology images with symlinks to the identical images in the raw Xenium folder, also for reprocessed
    samples, or in the input bundle (`segmentation._link_morphology`, default true), or does nothing.
    """
    if get_dict_value(config, "segmentation", "_link_morphology", replace_none=True, inexist_key_ok=True):
        raw_dir: str = normalise_path(
            f'{config["experiments"][cc.EXPERIMENTS_BASE_PATH_NAME]}/{wildcards.sample_id}',
            pat_flags=re.IGNORECASE,
            return_dir=True,
            check_exist=True,
        )
        return " ".join([
            "bash",
            os.path.join(workflow.basedir, "scripts/_segmentation/link_morphology.sh"),
            os.path.abspath(raw_dir),
        ])

    return "true"

def get_keep_needed_files_cmd() -> str:
    """
    Command run in the folder of normalised_results after a segmentation was imported into Xenium Ranger: deletes the
    files no later rule reads (`segmentation._normalisation._keep_files: needed`), or does nothing (`all`, the default).
    """
    keep: str = get_dict_value(config, "segmentation", "_normalisation", "_keep_files", replace_none="all", inexist_key_ok=True)

    if keep not in ("all", "needed"):
        raise RuntimeError(f"Error! segmentation._normalisation._keep_files must be 'all' or 'needed', got {keep}.")

    if keep == "all":
        return "true"

    # Read by the workflow: Seurat, Scanpy and coexpression (counts, cells, specs, metrics), cell ID mapping
    files: list[str] = [
        "experiment.xenium",
        "metrics_summary.csv",
        "gene_panel.json",
        "cell_feature_matrix.h5",
        "cells.parquet",
        "cell_id_map.csv.gz",
        "cell_boundaries.parquet",
        "nucleus_boundaries.parquet",
    ]

    # Ovrlpy and resolVI start from the transcripts
    if any(i.startswith(("ovrlpy", "resolvi")) for i in COUNT_CORRECTION_ID):
        files.append("transcripts.parquet")

    files.extend(get_dict_value(config, "segmentation", "_normalisation", "_keep_extra_files", replace_none=[], inexist_key_ok=True))

    return " ".join([
        "bash",
        os.path.join(workflow.basedir, "scripts/_segmentation/keep_needed_files.sh"),
        "normalised_results/outs",
        *files,
    ])


######################################
#              Subrules              #
######################################

include: '_segmentation/10x.smk'
include: '_segmentation/baysor.smk'
include: '_segmentation/proseg.smk'
include: '_segmentation/segger.smk'


#######################################
#                Rules                #
#######################################

rule zipNormalisedAuxiliary10xFiles:
    input:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/normalised_results'
    output:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/normalised_results/_auxiliary_files.tar'
    log:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/logs/zipNormalisedAuxiliary10xFiles.log'
    params:
        abs_output=lambda wildcards: os.path.abspath(
            f'{config["output_path"]}/segmentation/{wildcards.compact_segmentation_id}/{wildcards.sample_id}/normalised_results/_auxiliary_files.tar'
        ),
        filenames=get_auxiliary_10x_files
    shell:
        "cd {input} && "
        "tar --remove-files -cf {params.abs_output} {params.filenames} &> {log}"
