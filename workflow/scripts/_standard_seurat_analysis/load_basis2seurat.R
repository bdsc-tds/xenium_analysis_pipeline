log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "output")
sink(log, type = "message")

snakemake@source("../../scripts/utils/run_time_utils.R")

library(arrow)

spatial_dimname <- snakemake@params[["spatial_dimname"]]
imported_cell_id_col_name <- snakemake@params[["imported_cell_id_col_name"]]
xr_cell_id_col_name <- snakemake@params[["xr_cell_id_col_name"]]
use_mapping <- snakemake@params[["use_mapping"]]

if (length(snakemake@params[["count_correction_method"]]) == 0) {
  is_basis <- FALSE
} else {
  is_basis <- TRUE
}

xe <- LoadXenium(
  data.dir = snakemake@params[["input_data"]][["dir"]],
  molecule.coordinates = FALSE
)

mapping <- load_cell_id_mapping(snakemake@params[["input_data"]][["mapping"]], imported_cell_id_col_name)

if (snakemake@params[["use_mode_counts"]]) {
  if (use_mapping) {
    xe <- xe[, mapping[[xr_cell_id_col_name]]]
  }
} else {
  # Adjust indexing from Python 0-based to R 1-based
  cell_metadata <- read_table_data(snakemake@params[["input_data"]][["cell_metadata"]]) %>%
    mutate(cell = cell + 1) %>%
    arrange(cell)

  expected_counts <- read_table_data(snakemake@params[["input_data"]][["expected_counts"]])

  rownames(expected_counts) <- expected_counts$cell_id
  expected_counts <- expected_counts %>% select(-cell_id)

  expected_counts <- expected_counts[, colnames(expected_counts)[!grepl(
    snakemake@params[["control_gene_pat"]],
    colnames(expected_counts)
  )]]

  cell_coords <- NULL
  cell_id_prefix <- ""
  if (use_mapping) {
    cell_metadata <- cell_metadata[cell_metadata$cell %in% mapping[[imported_cell_id_col_name]], ]

    common_info <- cell_metadata %>% select(
      cell,
      xe_cell_id
    ) %>% inner_join(
      mapping,
      by = c("cell" = imported_cell_id_col_name)
    )

    expected_counts <- expected_counts[common_info[["xe_cell_id"]], ]
    rownames(expected_counts) <- common_info[[xr_cell_id_col_name]]
  } else {
    rownames(expected_counts) <- NULL
    cell_coords <- cell_metadata[, c("x_centroid", "y_centroid")]

    if (is_basis) {
      cell_id_prefix <- paste0(snakemake@params[["segmentation_method"]], "-")
    } else {
      cell_id_prefix <- paste0(snakemake@params[["count_correction_method"]], "-")
    }
  }

  xe <- replace_counts_in_seurat(
    xe,
    expected_counts,
    cell_coords,
    cell_id_prefix
  )
}

snakemake@source("../../scripts/_standard_seurat_analysis/_post_seurat_load_xenium.R")

if (is_basis) {
  snakemake@source("../../scripts/_standard_seurat_analysis/_add_metadata_post_seurat_load_xenium.R")
} else {
  snakemake@source("../../scripts/_standard_seurat_analysis/_add_metadata_post_seurat_replace_counts.R")
}

# Save object
saveRDS(
  xe, 
  file = file.path(snakemake@output[[1]])
)
