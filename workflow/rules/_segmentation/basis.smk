# BASIS without cell type labels. Semi-supervised BASIS (_count_correction/semi_basis.smk) uses the same rules
# with other folders, so the functions below serve both.

import tomllib


#######################################
#              Functions              #
#######################################

_BASIS_DIR: str = f'{config["output_path"]}/segmentation/{{compact_segmentation_id}}/{{sample_id}}'


def get_basis_option(wildcards, key: str, default: Any = None) -> Any:
    """Option of the BASIS run of this job, or `default` if it is missing or empty."""
    semi_id: str | None = wildcards.get("compact_count_correction_id")
    opts: dict = config["segmentation"][wildcards.compact_segmentation_id] if semi_id is None else config["count_correction"][semi_id]

    return default if opts.get(key) is None else opts[key]


def get_input2runBasisPreprocess(wildcards) -> str:
    load_from: str = get_basis_option(wildcards, "load_from")

    if load_from == "raw":
        return get_input2_or_params4run10x(wildcards)

    return f'{config["output_path"]}/segmentation/{load_from}/{wildcards.sample_id}/normalised_results'


def get_xenium_dir4runBasis(wildcards) -> str:
    if get_basis_option(wildcards, "load_from") == "raw":
        return os.path.abspath(get_input2_or_params4run10x(wildcards, for_input=False))

    return os.path.abspath(os.path.join(get_input2runBasisPreprocess(wildcards), "outs"))


def get_config4runBasis(wildcards) -> str:
    return os.path.abspath(get_basis_option(wildcards, "_config"))


def get_env4runBasis(wildcards) -> str:
    # The container starts with a clean environment. Some steps of BASIS read the quality cutoff only from this variable
    with open(get_config4runBasis(wildcards), "rb") as fh:
        qc_value: int = tomllib.load(fh)["preprocess"]["general"].get("qc_value", 20)

    return (
        f"export BASIS_QC_VALUE={qc_value} PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True "
        f'CT_INTERVAL={get_basis_option(wildcards, "_cell_type_interval", 1)}'
    )


def get_overrides4runBasis(wildcards, for_check: bool = False) -> str:
    # Settings in the pipeline config that replace those of the BASIS config file: (key here, key in the file)
    keys: list[tuple[str, str]] = [("num_iter", "n_iters"), ("burn_in", "burnin_frac"), ("thin", "thin"), ("num_clusters", "num_clusters")]

    return " ".join(
        f"{basis_key}={val}" if for_check else f'--{key.replace("_", "-")} {val}'
        for key, basis_key in keys
        if (val := get_basis_option(wildcards, key)) is not None
    )


def get_mem4runBasis(wildcards, attempt: int, kind: str) -> int:
    mem_gb: int = get_per_sample_resource(wildcards, kind, get_basis_option(wildcards, "_memory", 100))

    return min(1024 * attempt * mem_gb, 1024000)


#######################################
#                Rules                #
#######################################

rule runBasisPreprocess:
    input:
        data_dir=get_input2runBasisPreprocess
    output:
        directory(f"{_BASIS_DIR}/raw_results/preprocess.zarr")
    log:
        f"{_BASIS_DIR}/logs/runBasisPreprocess.log"
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    params:
        xenium_dir=get_xenium_dir4runBasis,
        env=get_env4runBasis,
        labels="",
        abs_config=get_config4runBasis
    retries:
        1
    threads:
        lambda wildcards: get_basis_option(wildcards, "_threads", 1)
    resources:
        mem_mb=lambda wildcards, attempt: get_mem4runBasis(wildcards, attempt, "preprocess_memory")
    container:
        config["containers"].get("basis")
    shell:
        "{params.env} && "
        "mamba run --no-capture-output -n basis_cuda python3 -m basis preprocess "
        "--input {params.xenium_dir} "
        "--output {output} "
        "{params.labels} "
        "--threads {threads} "
        "{params.abs_config} &> {log}"

rule runBasisSegment:
    input:
        f"{_BASIS_DIR}/raw_results/preprocess.zarr"
    output:
        directory(f"{_BASIS_DIR}/raw_results/seg.zarr")
    log:
        f"{_BASIS_DIR}/logs/runBasisSegment.log"
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    params:
        env=get_env4runBasis,
        overrides=get_overrides4runBasis,
        abs_config=get_config4runBasis
    retries:
        1
    threads:
        lambda wildcards: get_basis_option(wildcards, "_segment_threads", 1)
    resources:
        slurm_partition=lambda wildcards: get_per_sample_resource(
            wildcards,
            "gpu_partition",
            get_slurm_gpu_partition_name(wildcards, "basis"),
        ) if _use_gpu("basis") else "cpu",
        slurm_extra=lambda wildcards: get_slurm_extra(wildcards, section="basis"),
        mem_mb=lambda wildcards, attempt: get_mem4runBasis(wildcards, attempt, "segment_memory"),
        runtime=lambda wildcards: get_per_sample_resource(
            wildcards,
            "runtime",
            get_basis_option(wildcards, "_runtime", 600),
        )
    container:
        config["containers"].get("basis")
    shell:
        "{params.env} && "
        "mamba run --no-capture-output -n basis_cuda python3 workflow/scripts/_segmentation/basis_segment.py segment "
        "--input {input} "
        "--output {output} "
        "{params.overrides} "
        "{params.abs_config} &> {log}"

# The later steps need checks.json, so they do not run when a check fails; the output of BASIS itself is kept
rule checkBasis:
    input:
        preprocess=f"{_BASIS_DIR}/raw_results/preprocess.zarr",
        seg=f"{_BASIS_DIR}/raw_results/seg.zarr"
    output:
        f"{_BASIS_DIR}/raw_results/checks.json"
    log:
        f"{_BASIS_DIR}/logs/checkBasis.log"
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    params:
        abs_config=get_config4runBasis,
        overrides=lambda wildcards: get_overrides4runBasis(wildcards, for_check=True)
    resources:
        mem_mb=lambda wildcards, attempt: max(16384, get_mem4runBasis(wildcards, attempt, "segment_memory") // 2)
    container:
        config["containers"].get("basis")
    shell:
        "mamba run --no-capture-output -n basis_cuda python3 workflow/scripts/_segmentation/check_basis_results.py "
        "{input.seg} {input.preprocess} {params.abs_config} {output} {params.overrides} &> {log}"

rule runBasis2Baysor:
    input:
        data_dir=get_input2runBasisPreprocess,
        seg=f"{_BASIS_DIR}/raw_results/seg.zarr",
        checks=f"{_BASIS_DIR}/raw_results/checks.json"
    output:
        # Large, and only read by the Xenium Ranger import
        temp(f"{_BASIS_DIR}/processed_results/basis_transcripts.csv"),
        f"{_BASIS_DIR}/processed_results/basis_cell_polygons.geojson",
        f"{_BASIS_DIR}/processed_results/basis_cells.parquet"
    log:
        f"{_BASIS_DIR}/logs/runBasis2Baysor.log"
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    params:
        xenium_dir=get_xenium_dir4runBasis,
        out_dir=lambda wildcards, output: os.path.dirname(output[0])
    threads:
        2
    resources:
        mem_mb=lambda wildcards, attempt: min(50 * attempt * 1024, 1024000)
    container:
        config["containers"].get("basis")
    shell:
        "mamba run --no-capture-output -n basis_cuda python3 -m basis to-baysor-fmt "
        "--input-xe {params.xenium_dir} "
        "--input-seg {input.seg} "
        "--output {params.out_dir} "
        "--use-geom "
        "--threads {threads} &> {log}"

rule extractExpectedCountsFromBasis:
    input:
        seg=f"{_BASIS_DIR}/raw_results/seg.zarr",
        checks=f"{_BASIS_DIR}/raw_results/checks.json"
    output:
        f"{_BASIS_DIR}/processed_results/expected_counts.parquet"
    log:
        f"{_BASIS_DIR}/logs/extractExpectedCountsFromBasis.log"
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    resources:
        mem_mb=lambda wildcards, attempt: min(10 * attempt**2 * 1024, 102400)
    container:
        config["containers"].get("basis")
    shell:
        "mamba run --no-capture-output -n basis_cuda python3 workflow/scripts/_segmentation/extract_expected_counts_basis.py "
        "{input.seg} {output} &> {log}"

# Xenium Ranger 4 or later: the cell IDs of the import are looked up in its cell_id_map.csv.gz
rule normaliseBasis:
    input:
        data_dir=get_input2runBasisPreprocess,
        transcripts=f"{_BASIS_DIR}/processed_results/basis_transcripts.csv",
        polygons=f"{_BASIS_DIR}/processed_results/basis_cell_polygons.geojson"
    output:
        directory(f"{_BASIS_DIR}/normalised_results")
    log:
        f"{_BASIS_DIR}/logs/normaliseBasis.log"
    wildcard_constraints:
        compact_segmentation_id=r"basis.*"
    params:
        work_dir=lambda wildcards, output: os.path.dirname(output[0]),
        xenium_dir=get_xenium_dir4runBasis,
        link_morphology=get_link_morphology_cmd,
        localmem=config["segmentation"]["_normalisation"]["_memory"]
    retries:
        0
    threads:
        config["segmentation"]["_normalisation"]["_threads"]
    resources:
        mem_mb=config["segmentation"]["_normalisation"]["_memory"] * 1024
    container:
        config["containers"]["10x"]
    shell:
        "log=$(realpath {log}) && cd {params.work_dir} && "
        "xeniumranger import-segmentation --id=normalised_results "
        "--xenium-bundle {params.xenium_dir} "
        "--transcript-assignment=$PWD/processed_results/basis_transcripts.csv "
        "--viz-polygons=$PWD/processed_results/basis_cell_polygons.geojson "
        "--units=microns "
        "--localcores={threads} "
        "--localmem={params.localmem} &> $log && "
        "{{ {params.link_morphology} normalised_results/outs >> $log 2>&1 || echo 'link_morphology: failed, kept the copy' >> $log; }}"
