#######################################
#              Functions              #
#######################################

def get_compact_seg_id4basis(name: str) -> str:
    return "_".join(
        re.split(
            "_",
            name,
        )[:-1]
    )

def get_compact_seg_id(name: str) -> str:
    if name.startswith("proseg"):
        return "proseg"
    elif name.startswith("basis") or name.startswith("semi_basis"):
        return get_compact_seg_id4basis(name)
    else:
        return name

def get_input2_or_params4loadSegmentation2Seurat(wildcards, for_input: bool = True) -> str:
    ret = f'{config["output_path"]}/segmentation/{get_compact_seg_id(wildcards.segmentation_id)}/{wildcards.sample_id}/normalised_results'

    if for_input:
        return ret

    return normalise_path(
        ret,
        candidate_paths=("outs",),
        pat_flags=re.IGNORECASE,
        return_dir=True,
        check_exist=False,
    )

def get_normalised_dir4seg(
    query_id: str,
    **kwargs,
) -> str:
    if query_id.startswith("proseg"):
        return checkpoints.normaliseProseg.get(**kwargs).output[0]
    elif query_id.startswith("basis"):
        return checkpoints.normaliseBasis.get(**kwargs).output[0]
    else:
        raise RuntimeError(f"Error! Unimplemented branch for segmentation method: {query_id}")

def is_xr_ge_4(
    func: Callable,
    **kwargs,
) -> tuple[bool, str]:
    file_dir: str = func(**kwargs)

    file_path: str = normalise_path(
        file_dir,
        candidate_paths=("outs",),
        pat_anchor_file="experiment.xenium",
        pat_flags=re.IGNORECASE,
        return_dir=False,
        check_exist=False,
    )

    with open(
        file_path,
        "r",
        encoding="utf-8",
    ) as fh:
        vs: str = re.match(
            r"^xenium-([\d.]+)$",
            json.load(fh)["xenium_ranger"]["version"],
            flags=re.IGNORECASE,
        ).group(1)

        is_xr_v4: bool = True if int(vs.split(
            ".",
        )[0]) >= 4 else False

    return is_xr_v4, file_dir

def get_mapped_cell_ids(
    func: Callable,
    fall_back: str,
    **kwargs,
) -> tuple[bool, str]:
    is_xr_v4, file_dir = is_xr_ge_4(
        func,
        **kwargs,
    )

    if is_xr_v4:
        ret:str = normalise_path(
            file_dir,
            candidate_paths=("outs",),
            pat_anchor_file="cell_id_map.csv.gz",
            pat_flags=re.IGNORECASE,
            return_dir=False,
            check_exist=False,
        )
    else:
        ret = fall_back

    return is_xr_v4, ret

def get_input2_or_params4loadProseg2Seurat(
    wildcards,
    for_input: bool = True,
) -> dict[str, str]:
    ret: dict[str, str] = {
        "cell_metadata": f'{config["output_path"]}/segmentation/proseg/{wildcards.sample_id}/raw_results/cell-metadata.csv.gz',
        "expected_counts": f'{config["output_path"]}/segmentation/proseg/{wildcards.sample_id}/raw_results/expected-counts.csv.gz',
        "dir": get_input2_or_params4loadSegmentation2Seurat(
            wildcards,
            for_input=for_input,
        ),
    }

    def _get_normalised_dir4seg(**kwargs):
        return get_normalised_dir4seg(
            "proseg",
            **kwargs,
        )

    is_xr_v4, path2mapping = get_mapped_cell_ids(
        _get_normalised_dir4seg,
        f'{config["output_path"]}/segmentation/proseg/{wildcards.sample_id}/mapped_cell_ids/mapped_cell_ids.parquet',
        compact_segmentation_id="proseg",
        sample_id=wildcards.sample_id,
    )

    if not (is_xr_v4 and for_input):
        ret["mapping"] = path2mapping

    return ret

def use_mode_counts4load2Seurat(
    query_id: str,
    pat: str = r"^proseg_(\w+)",
) -> bool:
    matched = re.match(
        pat,
        query_id,
        flags=re.IGNORECASE,
    )
    assert matched is not None

    if matched.group(1) == "mode":
        return True
    elif matched.group(1) == "expected":
        return False

    raise RunError(f"Error! Invalid segmentation method: {matched.group(0)}")

def get_mapping_param4load2Seurat_seg(
    wildcards,
    pat: str,
) -> bool:
    use_mode_counts: bool = use_mode_counts4load2Seurat(
        wildcards.segmentation_id,
        pat=pat,
    )

    seg_method: str = get_compact_seg_id(wildcards.segmentation_id)

    return get_dict_value(
        config,
        "segmentation",
        seg_method,
        "mode" if use_mode_counts else "expected",
        "use_mapping",
    )

def is_xr_v4_seg(
    segmentation_id: str,
    sample_id: str,
) -> bool:
    seg_id: str = get_compact_seg_id(
        segmentation_id,
    )

    def _get_normalised_dir4seg(**kwargs):
        return get_normalised_dir4seg(
            seg_id,
            **kwargs,
        )
    
    return is_xr_ge_4(
        _get_normalised_dir4seg,
        compact_segmentation_id=seg_id,
        sample_id=sample_id,
    )[0]

def get_imported_cell_id4mapping_seg(wildcards) -> str:
    return "imported_cell_id" if is_xr_v4_seg(
        wildcards.segmentation_id,
        wildcards.sample_id,
    ) else "imported_cell_id"

def get_xenium_cell_id4mapping_seg(wildcards) -> str:
    return "xenium_ranger_new_cell_id" if is_xr_v4_seg(
        wildcards.segmentation_id,
        wildcards.sample_id,
    ) else "xr_cell_id"

def get_input2_or_params4loadBasis2Seurat(
    wildcards,
    for_input: bool = True,
) -> dict[str, str]:
    seg_id: str = get_compact_seg_id4basis(wildcards.segmentation_id)

    ret: dict[str, str] = {
        "cell_metadata": f'{config["output_path"]}/segmentation/{seg_id}/{wildcards.sample_id}/processed_results/basis_cells.parquet',
        "expected_counts": f'{config["output_path"]}/segmentation/{seg_id}/{wildcards.sample_id}/processed_results/expected_counts.parquet',
        "dir": get_input2_or_params4loadSegmentation2Seurat(
            wildcards,
            for_input=for_input,
        ),
    }

    def _get_normalised_dir4seg(**kwargs):
        return get_normalised_dir4seg(
            seg_id,
            **kwargs,
        )

    is_xr_v4, path2mapping = get_mapped_cell_ids(
        _get_normalised_dir4seg,
        f'{config["output_path"]}/segmentation/{seg_id}/{wildcards.sample_id}/mapped_cell_ids/mapped_cell_ids.parquet',
        compact_segmentation_id=seg_id,
        sample_id=wildcards.sample_id,
    )

    if not (is_xr_v4 and for_input):
        ret["mapping"] = path2mapping

    return ret


#######################################
#                Rules                #
#######################################

rule loadSegmentation2Seurat:
    input:
        get_input2_or_params4loadSegmentation2Seurat
    output:
        f'{config["output_path"]}/std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/raw_seurat.rds'
    params:
        data_dir=lambda wildcards: get_input2_or_params4loadSegmentation2Seurat(
            wildcards,
            for_input=False
        ),
        spatial_dimname=sec.SEURAT_SPATIAL_DIM_NAME,
        sample_id=lambda wildcards: wildcards.sample_id,
        segmentation_id=lambda wildcards: wildcards.segmentation_id,
        condition=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            0,
        )[0],
        gene_panel=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            1,
        )[0],
        donor=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            2,
        )[0],
        sample=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            3,
        )[0],
        segmentation_method=lambda wildcards: extract_layers_from_experiments(
            wildcards.segmentation_id,
            0,
            sep_in="_",
        )[0]
    log:
        f'{config["output_path"]}/std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/logs/loadSegmentation2Seurat.log'
    container:
        config["containers"]["r"]
    wildcard_constraints:
        segmentation_id=r"(?!proseg|basis).*"
    resources:
        mem_mb=lambda wildcards, attempt: min(attempt**2 * 2048, 512000)
    script:
        "../../scripts/_standard_seurat_analysis/load_segmentation2seurat.R"

rule loadProseg2Seurat:
    input:
        unpack(get_input2_or_params4loadProseg2Seurat)
    output:
        f'{config["output_path"]}/std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/raw_seurat.rds'
    params:
        input_data=lambda wildcards: get_input2_or_params4loadProseg2Seurat(
            wildcards,
            for_input=False,
        ),
        spatial_dimname=sec.SEURAT_SPATIAL_DIM_NAME,
        sample_id=lambda wildcards: wildcards.sample_id,
        segmentation_id=lambda wildcards: wildcards.segmentation_id,
        control_gene_pat=sec.XENIUM_CONTROL_GENE_PAT,
        condition=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            0,
        )[0],
        gene_panel=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            1,
        )[0],
        donor=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            2,
        )[0],
        sample=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            3,
        )[0],
        segmentation_method=lambda wildcards: extract_layers_from_experiments(
            wildcards.segmentation_id,
            0,
            sep_in="_",
        )[0],
        xr_cell_id_col_name=get_xenium_cell_id4mapping_seg,
        imported_cell_id_col_name=get_imported_cell_id4mapping_seg,
        use_mode_counts=lambda wildcards: use_mode_counts4load2Seurat(
            wildcards.segmentation_id,
            pat=r"^proseg_(\w+)",
        ),
        use_mapping=lambda wildcards: get_mapping_param4load2Seurat_seg(
            wildcards,
            pat=r"^proseg_(\w+)",
        )
    log:
        f'{config["output_path"]}/std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/logs/loadProseg2Seurat.log'
    container:
        config["containers"]["r"]
    wildcard_constraints:
        segmentation_id=r"proseg_\w+"
    resources:
        mem_mb=lambda wildcards, attempt: min(attempt**2 * 4096, 1024000)
    script:
        "../../scripts/_standard_seurat_analysis/load_proseg2seurat.R"

rule loadBasis2Seurat:
    input:
        unpack(get_input2_or_params4loadBasis2Seurat)
    output:
        f'{config["output_path"]}/std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/raw_seurat.rds'
    params:
        input_data=lambda wildcards: get_input2_or_params4loadBasis2Seurat(
            wildcards,
            for_input=False,
        ),
        spatial_dimname=sec.SEURAT_SPATIAL_DIM_NAME,
        sample_id=lambda wildcards: wildcards.sample_id,
        segmentation_id=lambda wildcards: wildcards.segmentation_id,
        control_gene_pat=sec.XENIUM_CONTROL_GENE_PAT,
        condition=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            0,
        )[0],
        gene_panel=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            1,
        )[0],
        donor=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            2,
        )[0],
        sample=lambda wildcards: extract_layers_from_experiments(
            wildcards.sample_id,
            3,
        )[0],
        segmentation_method=lambda wildcards: get_compact_seg_id4basis(
            wildcards.segmentation_id,
        ),
        xr_cell_id_col_name=get_xenium_cell_id4mapping_seg,
        imported_cell_id_col_name=get_imported_cell_id4mapping_seg,
        use_mode_counts=lambda wildcards: use_mode_counts4load2Seurat(
            wildcards.segmentation_id,
            pat=r"^basis_\w*?([^_]+$)",
        ),
        use_mapping=lambda wildcards: get_mapping_param4load2Seurat_seg(
            wildcards,
            pat=r"^basis_\w*?([^_]+$)",
        )
    log:
        f'{config["output_path"]}/std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/logs/loadBasis2Seurat.log'
    container:
        config["containers"]["r"]
    wildcard_constraints:
        segmentation_id=r"basis_.+"
    resources:
        mem_mb=lambda wildcards, attempt: min(attempt**2 * 4096, 1024000)
    script:
        "../../scripts/_standard_seurat_analysis/load_basis2seurat.R"
