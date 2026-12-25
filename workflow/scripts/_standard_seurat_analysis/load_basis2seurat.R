log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "output")
sink(log, type = "message")

snakemake@source("../../scripts/utils/run_time_utils.R")

library(arrow)

spatial_dimname <- snakemake@params[["spatial_dimname"]]
outs <- file.path(snakemake@input[["normalised"]], "outs")

xe <- LoadXenium(data.dir = outs, molecule.coordinates = FALSE)

# Imported cell "cell-<n>" is cell n of BASIS
mapping <- read.csv(file.path(outs, "cell_id_map.csv.gz"), check.names = FALSE)
new_ids <- mapping[["Xenium Ranger new cell ID"]]

if (!is.null(snakemake@input[["expected_counts"]])) {
  cells <- as.data.frame(read_parquet(snakemake@input[["cells"]]))
  counts <- as.data.frame(read_parquet(snakemake@input[["expected_counts"]]))

  basis_ids <- cells$xe_cell_id[match(as.integer(sub("^cell-", "", mapping[["Imported cell ID"]])), cells$cell)]
  counts <- counts[match(basis_ids, counts$cell_id), !grepl(paste0("^cell_id$|", snakemake@params[["control_gene_pat"]]), colnames(counts))]
  rownames(counts) <- new_ids

  xe <- replace_counts_in_seurat(xe, counts)
} else {
  xe <- xe[, new_ids]
}

snakemake@source("../../scripts/_standard_seurat_analysis/_post_seurat_load_xenium.R")
snakemake@source("../../scripts/_standard_seurat_analysis/_add_metadata_post_seurat_load_xenium.R")

saveRDS(xe, file = snakemake@output[[1]])
