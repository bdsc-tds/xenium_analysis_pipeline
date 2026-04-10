#######################################
#              Functions              #
#######################################

def get_input2_or_params4runBasisPreprocess(
    wildcards,
    for_input: bool = True,
) -> str:
    load_from: str = get_dict_value(
        config,
        "segmentation",
        wildcards.compact_segmentation_id,
        "load_from",
    )

    if load_from == "raw":
        return get_input2_or_params4run10x(
            wildcards,
            for_input,
        )

    ret = f'{config["output_path"]}/segmentation/{load_from}/{wildcards.sample_id}/normalised_results'

    if for_input:
        return ret

    return normalise_path(
        ret,
        candidate_paths=("outs",),
        pat_flags=re.IGNORECASE,
        return_dir=True,
        check_exist=False
    )

def get_config4runBasis(wildcards) -> str:
    return os.path.abspath(
        get_dict_value(
            config,
            "segmentation",
            wildcards.compact_segmentation_id,
            "_config",
        )
    )

def get_other_options4runBasisSegment(wildcards) -> str:
    ret: list[str] = []

    options: list[tuple[str]] = [
        ("--num-iter", "num_iter"),
        ("--burn-in", "burn_in"),
        ("--thin", "thin"),
        ("--num-clusters", "num_clusters"),
    ]

    for cli, key in options:
        val = get_dict_value(
            config,
            "segmentation",
            wildcards.compact_segmentation_id,
            key,
        )

        if val is not None:
            ret.extend([cli, str(val)])

    return " ".join(ret)

def get_input2_or_params4mapBasisRawAndNormalisedCells(
    wildcards,
    for_input: bool = True,
) -> list[str]:
    ret: list[str] = [
        f'{config["output_path"]}/segmentation/{wildcards.compact_segmentation_id}/{wildcards.sample_id}/processed_results/basis_cells.parquet'
    ]

    if for_input:
        ret.append(f'{config["output_path"]}/segmentation/{wildcards.compact_segmentation_id}/{wildcards.sample_id}/normalised_results')
    else:
        ret.append(
            normalise_path(
                f'{config["output_path"]}/segmentation/{wildcards.compact_segmentation_id}/{wildcards.sample_id}/normalised_results',
                candidate_paths=("outs",),
                pat_anchor_file="cells.parquet",
                pat_flags=re.IGNORECASE,
                return_dir=False,
                check_exist=False,
            )
        )

    return ret


#######################################
#                Rules                #
#######################################

rule runBasisPreprocess:
    input:
        get_input2_or_params4runBasisPreprocess
    output:
        directory(f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/raw_results/preprocess.zarr')
    log:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/logs/runBasisPreprocess.log'
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    params:
        input=lambda wildcards: get_input2_or_params4runBasisPreprocess(
            wildcards,
            for_input=False,
        ),
        abs_config=get_config4runBasis
    threads:
        lambda wildcards: get_dict_value(
            config,
            "segmentation",
            wildcards.compact_segmentation_id,
            "_threads",
            replace_none=1,
        )
    resources:
        mem_mb=lambda wildcards, attempt: get_dict_value(
            config,
            "segmentation",
            wildcards.compact_segmentation_id,
            "_memory",
            replace_none=100,
        ) * 1024 * attempt
    container:
        config["containers"]["basis"]
    shell:
        "mamba run -n basis_cuda python3 -m bats preprocess "
        "--input {params.input} "
        "--output {output} "
        "--threads {threads} "
        "{params.abs_config} > {log}"

rule runBasisSegment:
    input:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/raw_results/preprocess.zarr'
    output:
        directory(f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/raw_results/seg.zarr')
    log:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/logs/runBasisSegment.log'
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    params:
        abs_config=get_config4runBasis,
        other_options=get_other_options4runBasisSegment
    threads:
        1
    resources:
        slurm_partition=lambda wildcards: get_slurm_gpu_partition_name(
            wildcards,
        ) if _use_gpu() else "cpu",
        slurm_extra=get_slurm_extra,
        mem_mb=lambda wildcards, attempt: get_dict_value(
            config,
            "segmentation",
            wildcards.compact_segmentation_id,
            "_memory",
            replace_none=20,
        ) * 1024 * attempt,
        runtime=lambda wildcards: 600 if _use_gpu() else 4320
    container:
        config["containers"]["basis"]
    shell:
        "mamba run -n basis_cuda python3 -m bats segment "
        "--input {input} "
        "--output {output} "
        "{params.other_options} "
        "{params.abs_config} > {log}"

rule runBasis2Baysor:
    input:
        xe=get_input2_or_params4runBasisPreprocess,
        basis=f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/raw_results/seg.zarr'
    output:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/processed_results/basis_transcripts.csv',
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/processed_results/basis_cell_polygons.geojson',
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/processed_results/basis_cells.parquet'
    log:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/logs/runBasis2Baysor.log'
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    params:
        input_xe=lambda wildcards: get_input2_or_params4runBasisPreprocess(
            wildcards,
            for_input=False,
        ),
        output_prefix=f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/processed_results'
    threads:
        lambda wildcards: min(
            2,
            get_dict_value(
                config,
                "segmentation",
                wildcards.compact_segmentation_id,
                "_threads",
                replace_none=1,
            ),
        )
    resources:
        mem_mb=lambda wildcards, attempt: min(
            25 * attempt * 1024,
            1024000,
        )
    container:
        config["containers"]["basis"]
    shell:
        "mamba run -n basis_cuda python3 -m bats to-baysor-fmt "
        "--input-xe {params.input_xe} "
        "--input-seg {input.basis} "
        "--output {params.output_prefix} "
        "--use-geom "
        "--threads {threads} "
        "> {log}"

rule extractExpectedCountsFromBasis:
    input:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/raw_results/seg.zarr'
    output:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/processed_results/expected_counts.parquet'
    log:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/logs/extractExpectedCountsFromBasis.log'
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    threads:
        1
    resources:
        mem_mb=lambda wildcards, attempt: min(
            10 * attempt**2 * 1024,
            102400,
        )
    container:
        config["containers"]["basis"]
    shell:
        "mamba run -n basis_cuda python3 workflow/scripts/_segmentation/extract_expected_counts_basis.py "
        "--input {input} "
        "--output {output} "
        "-l {log}"

checkpoint normaliseBasis:
    input:
        data_dir=get_input2_or_params4runBasisPreprocess,
        segmentation=f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/processed_results/basis_transcripts.csv',
        polygons=f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/processed_results/basis_cell_polygons.geojson'
    output:
        directory(f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/normalised_results')
    log:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/logs/normaliseBasis.log'
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    params:
        work_dir=f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}',
        abs_input_data_dir=lambda wildcards: os.path.abspath(
            get_input2_or_params4runBasisPreprocess(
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
            f'{config["output_path"]}/segmentation/{wildcards.compact_segmentation_id}/{wildcards.sample_id}/logs/normaliseBasis.log'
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

# TODO: the script has to be updated
rule mapBasisRawAndNormalisedCells:
    input:
        get_input2_or_params4mapBasisRawAndNormalisedCells
    output:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/mapped_cell_ids/mapped_cell_ids.parquet'
    params:
        lambda wildcards: get_input2_or_params4mapBasisRawAndNormalisedCells(
            wildcards,
            for_input=False,
        )
    log:
        f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}/logs/mapBasisRawAndNormalisedCells.log'
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    resources:
        mem_mb=lambda wildcards, attempt: min(
            5 * attempt * 1024,
            102400,
        )
    conda:
        "../../envs/pyarrow.yml"
    shell:
        "python3 workflow/scripts/_segmentation/map_proseg_raw_and_normalised_cells.py "
        "--raw {params[0][0]} "
        "--normalised {params[0][1]} "
        "-l {log} "
        "--out {output}"
