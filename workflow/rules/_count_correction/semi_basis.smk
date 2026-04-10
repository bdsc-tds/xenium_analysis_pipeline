#######################################
#              Functions              #
#######################################

def get_input2_or_params4runSemiBasisPreprocess(
    wildcards,
    for_input: bool = True,
) -> str:
    ret = f'{config["output_path"]}/segmentation/{wildcards.compact_segmentation_id}/{wildcards.sample_id}/normalised_results'

    if for_input:
        return ret

    return normalise_path(
        ret,
        candidate_paths=("outs",),
        pat_flags=re.IGNORECASE,
        return_dir=True,
        check_exist=False
    )

def get_config4runSemiBasis(wildcards) -> str:
    return os.path.abspath(
        get_dict_value(
            config,
            "count_correction",
            wildcards.compact_count_correction_id,
            "_config",
        )
    )

def get_other_options4runSemiBasisSegment(wildcards) -> str:
    ret: list[str] = []

    options: list[tuple[str]] = [
        ("--num-iter", "num_iter"),
        ("--burn-in", "burn_in"),
        ("--thin", "thin"),
    ]

    for cli, key in options:
        val = get_dict_value(
            config,
            "count_correction",
            wildcards.compact_count_correction_id,
            key,
        )

        if val is not None:
            ret.extend([cli, str(val)])

    return " ".join(ret)


#######################################
#                Rules                #
#######################################

rule runSemiBasisPreprocess:
    input:
        data_dir=get_input2_or_params4runSemiBasisPreprocess,
        labels=f'{config["output_path"]}/cell_type_annotation/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/labels.parquet'
    output:
        directory(f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/raw_results/preprocess.zarr')
    log:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/logs/runSemiBasisPreprocess.log'
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"
    params:
        input_data_dir=lambda wildcards: get_input2_or_params4runSemiBasisPreprocess(
            wildcards,
            for_input=False,
        ),
        abs_config=get_config4runSemiBasis
    threads:
        lambda wildcards: get_dict_value(
            config,
            "count_correction",
            wildcards.compact_count_correction_id,
            "_threads",
            replace_none=1,
        )
    resources:
        mem_mb=lambda wildcards, attempt: get_dict_value(
            config,
            "count_correction",
            wildcards.compact_count_correction_id,
            "_memory",
            replace_none=100,
        ) * 1024 * attempt
    container:
        config["containers"]["basis"]
    shell:
        "mamba run -n basis_cuda python3 -m bats preprocess "
        "--input {params.input_data_dir} "
        "--output {output} "
        "--cell-labels {input.labels} "
        "--threads {threads} "
        "{params.abs_config} > {log}"

use rule runBasisSegment as runSemiBasisSegment with:
    input:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/raw_results/preprocess.zarr'
    output:
        directory(f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/raw_results/seg.zarr')
    log:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/logs/runSemiBasisSegment.log'
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"
    params:
        abs_config=get_config4runSemiBasis,
        other_options=get_other_options4runSemiBasisSegment
    resources:
        slurm_partition=lambda wildcards: get_slurm_gpu_partition_name(
            wildcards,
        ) if _use_gpu() else "cpu",
        slurm_extra=get_slurm_extra,
        mem_mb=lambda wildcards, attempt: get_dict_value(
            config,
            "count_correction",
            wildcards.compact_count_correction_id,
            "_memory",
            replace_none=20,
        ) * 1024 * attempt,
        runtime=lambda wildcards: 600 if _use_gpu() else 4320

use rule runBasis2Baysor as runSemiBasis2Baysor with:
    input:
        xe=get_input2_or_params4runSemiBasisPreprocess,
        basis=f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/raw_results/seg.zarr'
    output:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/processed_results/basis_transcripts.csv',
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/processed_results/basis_cell_polygons.geojson',
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/processed_results/basis_cells.parquet'
    log:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/logs/runSemiBasis2Baysor.log'
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"
    params:
        input_xe=lambda wildcards: get_input2_or_params4runSemiBasisPreprocess(
            wildcards,
            for_input=False,
        ),
        output_prefix=f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/processed_results'
    threads:
        lambda wildcards: min(
            2,
            get_dict_value(
                config,
                "count_correction",
                wildcards.compact_count_correction_id,
                "_threads",
                replace_none=1,
            ),
        )

use rule extractExpectedCountsFromBasis as extractExpectedCountsFromSemiBasis with:
    input:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/raw_results/seg.zarr'
    output:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/processed_results/expected_counts.parquet'
    log:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/logs/extractExpectedCountsFromSemiBasis.log'
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"

checkpoint normaliseSemiBasis:
    input:
        data_dir=get_input2_or_params4runSemiBasisPreprocess,
        segmentation=f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/processed_results/basis_transcripts.csv',
        polygons=f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/processed_results/basis_cell_polygons.geojson',
    output:
        directory(f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/normalised_results')
    log:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/logs/normaliseSemiBasis.log'
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"
    params:
        work_dir=f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}',
        abs_input_data_dir=lambda wildcards: os.path.abspath(
            get_input2_or_params4runSemiBasisPreprocess(
                wildcards,
                for_input=False,
            )
        ),
        abs_input_segmentation=lambda wildcards, input: os.path.abspath(
            input["segmentation"]
        ),
        abs_input_polygons=lambda wildcards, input: os.path.abspath(
            input["polygons"]
        ),
        abs_log=lambda wildcards: os.path.abspath(
            f'{config["output_path"]}/count_correction/{wildcards.compact_segmentation_id}/{wildcards.sample_id}/{wildcards.normalisation_id}/{wildcards.annotation_id}/{wildcards.compact_count_correction_id}/logs/normaliseSemiBasis.log'
        ),
        localmem=get_dict_value(
            config,
            "segmentation",
            "_normalisation",
            "_memory"
        )
    retries:
        0
    threads:
        get_dict_value(
            config,
            "segmentation",
            "_normalisation",
            "_threads"
        )
    resources:
        mem_mb=get_dict_value(
            config,
            "segmentation",
            "_normalisation",
            "_memory"
        ) * 1024
    container:
        config["containers"]["10x"]
    shell:
        "cd {params.work_dir} && "
        "xeniumranger import-segmentation --id=normalised_results "
        "--xenium-bundle {params.abs_input_data_dir} "
        "--transcript-assignment={params.abs_input_segmentation} "
        "--viz-polygons={params.abs_input_polygons} "
        "--units=microns "
        "--localcores={threads} "
        "--localmem={params.localmem} &> {params.abs_log}"

# TODO: implement
use rule mapBasisRawAndNormalisedCells as mapSemiBasisRawAndNormalisedCells with:
    input:
        get_input2_or_params4mapBasisRawAndNormalisedCells
    output:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/mapped_cell_ids/mapped_cell_ids.parquet'
    log:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/logs/mapSemiBasisRawAndNormalisedCells.log'
    wildcard_constraints:
        compact_count_correction_id=r"semi_basis.*"

rule zipNormalisedAuxiliary10xFilesFromSemiBasis:
    input:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/normalised_results'
    output:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/normalised_results/_auxiliary_files.tar'
    log:
        f'{config["output_path"]}/count_correction/{{compact_segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{compact_count_correction_id}}/logs/zipNormalisedAuxiliary10xFiles.log'
    params:
        abs_output=lambda wildcards: os.path.abspath(
            f'{config["output_path"]}/count_correction/{wildcards.compact_segmentation_id}/{wildcards.sample_id}/{wildcards.normalisation_id}/{wildcards.annotation_id}/{wildcards.compact_count_correction_id}/normalised_results/_auxiliary_files.tar'
        ),
        filenames=get_auxiliary_10x_files
    shell:
        "cd {input} && "
        "tar --remove-files -cf {params.abs_output} {params.filenames} &> {log}"
