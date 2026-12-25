#######################################
#              Functions              #
#######################################

def _get_gpu_option(key: str, default: Any, section: str | None = None) -> Any:
    # `gpu.<section>.<key>` (section: `basis`) if it is set, otherwise `gpu.<key>`
    val: Any = (config["gpu"].get(section) or {}).get(key)

    return get_dict_value(config, "gpu", key, replace_none=default) if val is None else val

def _use_gpu(section: str | None = None) -> bool:
    return _get_gpu_option("available", False, section)

def get_slurm_gpu_partition_name(wildcards, section: str | None = None) -> str:
    return _get_gpu_option("partition_name", "gpu", section)

def get_slurm_extra(wildcards, num_device: int = 1, section: str | None = None) -> str:
    return f"--gres=gpu:{num_device}" if _use_gpu(section) else ""

def get_link_morphology_cmd(wildcards) -> str:
    """
    Command run after xeniumranger as `<cmd> normalised_results/outs`: replaces the copied
    morphology.ome.tif with a symlink to the image in the raw Xenium folder, also for reprocessed
    samples (`segmentation._link_morphology`, default true), or does nothing.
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


######################################
#              Subrules              #
######################################

include: '_segmentation/10x.smk'
include: '_segmentation/baysor.smk'
include: '_segmentation/proseg.smk'
include: '_segmentation/segger.smk'
include: '_segmentation/basis.smk'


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
