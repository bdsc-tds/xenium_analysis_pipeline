import scripts._standard_seurat_analysis.standard_seurat_constants as sec


#######################################
#              Functions              #
#######################################

def temp_seurat(path: str) -> str:
    """
    Seurat objects and tables that are only steps on the way to the results: kept by default, temporary with
    `standard_seurat_analysis._keep_intermediate_files: false`.
    """
    return path if get_dict_value(
        config,
        "standard_seurat_analysis",
        "_keep_intermediate_files",
        replace_none=True,
        inexist_key_ok=True,
    ) else temp(path)


######################################
#              Subrules              #
######################################

include: "_standard_seurat_analysis/load_segmentation2seurat.smk"
include: "_standard_seurat_analysis/adapt_corrected_counts2seurat.smk"
include: "_standard_seurat_analysis/standard_qc.smk"
include: "_standard_seurat_analysis/standard_lognorm.smk"
include: "_standard_seurat_analysis/standard_sctransform.smk"
include: "_standard_seurat_analysis/standard_dimred_clust.smk"
include: "_standard_seurat_analysis/standard_seurat_report.smk"
