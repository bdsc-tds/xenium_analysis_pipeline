#######################################
#              Functions              #
#######################################

def get_corrected_counts4adaptCorrectedCounts2Seurat(wildcards) -> str:
    _prefix: str = f'{config["output_path"]}/count_correction/{wildcards.segmentation_id}/{wildcards.sample_id}'
    suffix: str = "corrected_counts.h5"

    if re.fullmatch(
        r"^ovrlpy$",
        wildcards.count_correction_id,
        flags=re.IGNORECASE,
    ) is not None:
        return os.path.join(
            _prefix,
            "ovrlpy",
            f'signal_integrity_threshold={get_dict_value(
                config,
                "count_correction",
                "ovrlpy",
                "signal_integrity_threshold",
            )}',
            suffix,
        )
    elif re.fullmatch(
        r"^resolvi_unsupervised$",
        wildcards.count_correction_id,
        flags=re.IGNORECASE,
    ) is not None:
        return os.path.join(
            _prefix,
            "resolvi_unsupervised",
            f'mixture_k={get_dict_value(
                config,
                "count_correction",
                "resolvi",
                "train",
                "mixture_k",
            )}',
            f'num_samples={get_dict_value(
                config,
                "count_correction",
                "resolvi",
                "predict",
                "num_samples",
            )}',
            suffix,
        )
    elif re.fullmatch(
        r"^resolvi_supervised$",
        wildcards.count_correction_id,
        flags=re.IGNORECASE,
    ) is not None:
        return os.path.join(
            _prefix,
            wildcards.normalisation_id,
            wildcards.annotation_id,
            "resolvi_supervised",
            f'mixture_k={get_dict_value(
                config,
                "count_correction",
                "resolvi",
                "train",
                "mixture_k",
            )}',
            f'num_samples={get_dict_value(
                config,
                "count_correction",
                "resolvi",
                "predict",
                "num_samples",
            )}',
            suffix,
        )
    else:
        return os.path.join(
            _prefix,
            wildcards.normalisation_id,
            wildcards.annotation_id,
            wildcards.count_correction_id,
            suffix,
        )

def get_compact_count_correction_id(name: str) -> str:
    if name.startswith("semi_basis"):
        return get_compact_seg_id4basis(name)
    else:
        return name

def get_normalised_dir4semiBasis(
    wildcards,
    for_input: bool = True,
) -> str:
    ret = f'{config["output_path"]}/count_correction/{get_compact_seg_id(wildcards.segmentation_id)}/{wildcards.sample_id}/{wildcards.normalisation_id}/{wildcards.annotation_id}/{get_compact_count_correction_id(wildcards.count_correction_id)}/normalised_results'

    if for_input:
        return ret

    return normalise_path(
        ret,
        candidate_paths=("outs",),
        pat_flags=re.IGNORECASE,
        return_dir=True,
        check_exist=False,
    )

def get_normalised_dir4count_correction(
    query_id: str,
    **kwargs,
) -> str:
    if query_id.startswith("semi_basis"):
        return checkpoints.normaliseSemiBasis.get(**kwargs).output[0]
    else:
        raise RuntimeError(f"Error! Unimplemented branch for count correction method: {query_id}")

def get_input2_or_params4loadSemiBasis2Seurat(
    wildcards,
    for_input: bool = True,
) -> dict[str, str]:
    compact_seg_id: str = get_compact_seg_id(wildcards.segmentation_id)
    compact_cc_id: str = get_compact_count_correction_id(wildcards.count_correction_id)

    ret: dict[str, str] = {
        "cell_metadata": f'{config["output_path"]}/count_correction/{compact_seg_id}/{wildcards.sample_id}/{wildcards.normalisation_id}/{wildcards.annotation_id}/{compact_cc_id}/processed_results/basis_cells.parquet',
        "expected_counts": f'{config["output_path"]}/count_correction/{compact_seg_id}/{wildcards.sample_id}/{wildcards.normalisation_id}/{wildcards.annotation_id}/{compact_cc_id}/processed_results/expected_counts.parquet',
        "dir": get_normalised_dir4semiBasis(
            wildcards,
            for_input=for_input,
        ),
    }

    def _get_normalised_dir4count_correction(**kwargs):
        return get_normalised_dir4count_correction(
            compact_cc_id,
            **kwargs,
        )

    is_xr_v4, path2mapping = get_mapped_cell_ids(
        _get_normalised_dir4count_correction,
        f'{config["output_path"]}/count_correction/{compact_seg_id}/{wildcards.sample_id}/{wildcards.normalisation_id}/{wildcards.annotation_id}/{compact_cc_id}/mapped_cell_ids/mapped_cell_ids.parquet',
        compact_segmentation_id=compact_seg_id,
        sample_id=wildcards.sample_id,
        normalisation_id=wildcards.normalisation_id,
        annotation_id=wildcards.annotation_id,
        compact_count_correction_id=compact_cc_id,
    )

    if not (is_xr_v4 and for_input):
        ret["mapping"] = path2mapping

    return ret

def is_xr_v4_count_correction(
    segmentation_id: str,
    sample_id: str,
    normalisation_id: str,
    annotation_id: str,
    count_correction_id: str,
) -> bool:
    compact_cc_id: str = get_compact_count_correction_id(
        count_correction_id,
    )

    def _get_normalised_dir4count_correction(**kwargs):
        return get_normalised_dir4count_correction(
            compact_cc_id,
            **kwargs,
        )
    
    return is_xr_ge_4(
        _get_normalised_dir4count_correction,
        compact_segmentation_id=get_compact_seg_id(segmentation_id),
        sample_id=sample_id,
        normalisation_id=normalisation_id,
        annotation_id=annotation_id,
        compact_count_correction_id=compact_cc_id,
    )[0]

def get_imported_cell_id4mapping_count_correction(wildcards) -> str:
    return "imported_cell_id" if is_xr_v4_count_correction(
        wildcards.segmentation_id,
        wildcards.sample_id,
        wildcards.normalisation_id,
        wildcards.annotation_id,
        wildcards.count_correction_id,
    ) else "imported_cell_id"

def get_xenium_cell_id4mapping_count_correction(wildcards) -> str:
    return "xenium_ranger_new_cell_id" if is_xr_v4_count_correction(
        wildcards.segmentation_id,
        wildcards.sample_id,
        wildcards.normalisation_id,
        wildcards.annotation_id,
        wildcards.count_correction_id,
    ) else "xr_cell_id"

def get_mapping_param4load2Seurat_count_correction(
    wildcards,
    pat: str,
) -> bool:
    use_mode_counts: bool = use_mode_counts4load2Seurat(
        wildcards.count_correction_id,
        pat=pat,
    )

    compact_cc_id: str = get_compact_count_correction_id(wildcards.count_correction_id)

    return get_dict_value(
        config,
        "count_correction",
        compact_cc_id,
        "mode" if use_mode_counts else "expected",
        "use_mapping",
    )


#######################################
#                Rules                #
#######################################

rule adaptCorrectedCountsBySplit2Seurat:
    input:
        raw_obj=f'{config["output_path"]}/std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/raw_seurat.rds',
        corrected_counts=get_corrected_counts4adaptCorrectedCounts2Seurat
    output:
        f'{config["output_path"]}/post_count_correction_std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{count_correction_id}}/raw_seurat.rds'
    params:
        spatial_dimname=sec.SEURAT_SPATIAL_DIM_NAME,
        segmentation_id=lambda wildcards: wildcards.segmentation_id,
        segmentation_method=lambda wildcards: extract_layers_from_experiments(
            wildcards.segmentation_id,
            0,
            sep_in="_",
        )[0],
        sample_id=lambda wildcards: wildcards.sample_id,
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
        normalisation_id=lambda wildcards: wildcards.normalisation_id,
        annotation_id=lambda wildcards: wildcards.annotation_id,
        annotation_approach=lambda wildcards: extract_layers_from_experiments(
            wildcards.annotation_id,
            0,
        )[0],
        annotation_reference_name=lambda wildcards: extract_layers_from_experiments(
            wildcards.annotation_id,
            1,
        )[0],
        annotation_method=lambda wildcards: extract_layers_from_experiments(
            wildcards.annotation_id,
            2,
        )[0],
        annotation_level=lambda wildcards: extract_layers_from_experiments(
            wildcards.annotation_id,
            3,
        )[0],
        annotation_mode=lambda wildcards: extract_layers_from_experiments(
            wildcards.annotation_id,
            4,
        )[0],
        count_correction_id=lambda wildcards: wildcards.count_correction_id,
        count_correction_method=lambda wildcards: get_compact_count_correction_id(
            wildcards.count_correction_id,
        )
    log:
        f'{config["output_path"]}/post_count_correction_std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{count_correction_id}}/logs/adaptCorrectedCountsBySplit2Seurat.log'
    container:
        config["containers"]["r"]
    wildcard_constraints:
        count_correction_id=r"split.+"
    resources:
        mem_mb=lambda wildcards, attempt: min(attempt**3 * 2048, 512000)
    script:
        "../../scripts/_standard_seurat_analysis/adapt_corrected_counts2seurat.R"

use rule adaptCorrectedCountsBySplit2Seurat as adaptCorrectedCountsByOvrlpy2Seurat with:
    output:
        f'{config["output_path"]}/post_count_correction_std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/{{count_correction_id}}/signal_integrity_threshold={config["count_correction"]["ovrlpy"]["signal_integrity_threshold"]}/raw_seurat.rds'
    params:
        spatial_dimname=sec.SEURAT_SPATIAL_DIM_NAME,
        segmentation_id=lambda wildcards: wildcards.segmentation_id,
        segmentation_method=lambda wildcards: extract_layers_from_experiments(
            wildcards.segmentation_id,
            0,
            sep_in="_",
        )[0],
        sample_id=lambda wildcards: wildcards.sample_id,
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
        normalisation_id=None,
        annotation_id=None,
        annotation_approach=None,
        annotation_reference_name=None,
        annotation_method=None,
        annotation_level=None,
        annotation_mode=None,
        count_correction_id=lambda wildcards: wildcards.count_correction_id,
        count_correction_method=lambda wildcards: get_compact_count_correction_id(
            wildcards.count_correction_id,
        )
    log:
        f'{config["output_path"]}/post_count_correction_std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/{{count_correction_id}}/signal_integrity_threshold={config["count_correction"]["ovrlpy"]["signal_integrity_threshold"]}/logs/adaptCorrectedCountsByOvrlpy2Seurat.log'
    wildcard_constraints:
        count_correction_id=r"ovrlpy"

use rule adaptCorrectedCountsBySplit2Seurat as adaptCorrectedCountsByResolviUnsupervised2Seurat with:
    output:
        f'{config["output_path"]}/post_count_correction_std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/{{count_correction_id}}/mixture_k={config["count_correction"]["resolvi"]["train"]["mixture_k"]}/num_samples={config["count_correction"]["resolvi"]["predict"]["num_samples"]}/raw_seurat.rds'
    params:
        spatial_dimname=sec.SEURAT_SPATIAL_DIM_NAME,
        segmentation_id=lambda wildcards: wildcards.segmentation_id,
        segmentation_method=lambda wildcards: extract_layers_from_experiments(
            wildcards.segmentation_id,
            0,
            sep_in="_",
        )[0],
        sample_id=lambda wildcards: wildcards.sample_id,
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
        normalisation_id=None,
        annotation_id=None,
        annotation_approach=None,
        annotation_reference_name=None,
        annotation_method=None,
        annotation_level=None,
        annotation_mode=None,
        count_correction_id=lambda wildcards: wildcards.count_correction_id,
        count_correction_method=lambda wildcards: get_compact_count_correction_id(
            wildcards.count_correction_id,
        )
    log:
        f'{config["output_path"]}/post_count_correction_std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/{{count_correction_id}}/mixture_k={config["count_correction"]["resolvi"]["train"]["mixture_k"]}/num_samples={config["count_correction"]["resolvi"]["predict"]["num_samples"]}/logs/adaptCorrectedCountsByResolviUnsupervised2Seurat.log'
    wildcard_constraints:
        count_correction_id=r"resolvi_unsupervised"

use rule adaptCorrectedCountsBySplit2Seurat as adaptCorrectedCountsByResolviSupervised2Seurat with:
    output:
        f'{config["output_path"]}/post_count_correction_std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{count_correction_id}}/mixture_k={config["count_correction"]["resolvi"]["train"]["mixture_k"]}/num_samples={config["count_correction"]["resolvi"]["predict"]["num_samples"]}/raw_seurat.rds'
    log:
        f'{config["output_path"]}/post_count_correction_std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{count_correction_id}}/mixture_k={config["count_correction"]["resolvi"]["train"]["mixture_k"]}/num_samples={config["count_correction"]["resolvi"]["predict"]["num_samples"]}/logs/adaptCorrectedCountsByResolviSupervised2Seurat.log'
    wildcard_constraints:
        count_correction_id=r"resolvi_supervised"

use rule loadBasis2Seurat as loadSemiBasis2Seurat with:
    input:
        unpack(get_input2_or_params4loadSemiBasis2Seurat)
    output:
        f'{config["output_path"]}/post_count_correction_std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{count_correction_id}}/raw_seurat.rds'
    params:
        input_data=lambda wildcards: get_input2_or_params4loadSemiBasis2Seurat(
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
        segmentation_method=lambda wildcards: get_compact_seg_id(
            wildcards.segmentation_id,
        ),
        normalisation_id=lambda wildcards: wildcards.normalisation_id,
        annotation_id=lambda wildcards: wildcards.annotation_id,
        annotation_approach=lambda wildcards: extract_layers_from_experiments(
            wildcards.annotation_id,
            0,
        )[0],
        annotation_reference_name=lambda wildcards: extract_layers_from_experiments(
            wildcards.annotation_id,
            1,
        )[0],
        annotation_method=lambda wildcards: extract_layers_from_experiments(
            wildcards.annotation_id,
            2,
        )[0],
        annotation_level=lambda wildcards: extract_layers_from_experiments(
            wildcards.annotation_id,
            3,
        )[0],
        annotation_mode=lambda wildcards: extract_layers_from_experiments(
            wildcards.annotation_id,
            4,
        )[0],
        count_correction_id=lambda wildcards: wildcards.count_correction_id,
        count_correction_method=lambda wildcards: get_compact_count_correction_id(
            wildcards.count_correction_id,
        ),
        xr_cell_id_col_name=get_xenium_cell_id4mapping_count_correction,
        imported_cell_id_col_name=get_imported_cell_id4mapping_count_correction,
        use_mode_counts=lambda wildcards: use_mode_counts4load2Seurat(
            wildcards.count_correction_id,
            pat=r"^semi_basis_\w*?([^_]+$)",
        ),
        use_mapping=lambda wildcards: get_mapping_param4load2Seurat_count_correction(
            wildcards,
            pat=r"^semi_basis_\w*?([^_]+$)",
        )
    log:
        f'{config["output_path"]}/post_count_correction_std_seurat_analysis/{{segmentation_id}}/{{sample_id}}/{{normalisation_id}}/{{annotation_id}}/{{count_correction_id}}/logs/loadSemiBasis2Seurat.log'
    wildcard_constraints:
        segmentation_id=r".*(?<!_expected)",
        count_correction_id=r"semi_basis_.+"
