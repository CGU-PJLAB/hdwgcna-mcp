suppressPackageStartupMessages({
  library(Seurat)
  library(jsonlite)
})

rds_path <- "/data/GSE208081_MHb_neuronmap.rds"
out_dir <- "/output/dataset_inspection"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading Seurat object from:", rds_path, "\n")
obj <- readRDS(rds_path)

cat("Object class:", paste(class(obj), collapse = ", "), "\n")
if (!inherits(obj, "Seurat")) {
  stop("Loaded object is not a Seurat object!")
}

# Total cell count and gene count
total_cells <- ncol(obj)
total_genes <- nrow(obj)
default_assay <- DefaultAssay(obj)

# Assays info
assay_names <- Assays(obj)
assay_info <- lapply(assay_names, function(a) {
  as_obj <- obj[[a]]
  info <- list(
    name = a,
    n_features = nrow(as_obj),
    n_cells = ncol(as_obj),
    class = paste(class(as_obj), collapse = ", ")
  )
  # Check layers (Seurat v5) or slots (Seurat v4)
  if ("Layers" %in% getNamespaceExports("SeuratObject")) {
    layers <- tryCatch(Layers(as_obj), error = function(e) NULL)
    if (!is.null(layers)) info$layers <- layers
  }
  info
})
names(assay_info) <- assay_names

# Dimensional reductions info
reduction_names <- Reductions(obj)
reduction_info <- lapply(reduction_names, function(r) {
  red <- obj[[r]]
  emb <- Embeddings(red)
  list(
    name = r,
    key = Key(red),
    n_cells = nrow(emb),
    n_dims = ncol(emb),
    assay_used = DefaultAssay(red)
  )
})
names(reduction_info) <- reduction_names

# Metadata info
meta <- obj@meta.data
meta_cols <- colnames(meta)
meta_col_types <- sapply(meta, function(x) paste(class(x), collapse = ", "))

# First 5 cells metadata preview
meta_head5 <- head(meta, 5)

# Up to 20 distinct values for each metadata column
distinct_vals <- lapply(meta_cols, function(col) {
  vals <- meta[[col]]
  uvals <- unique(vals)
  n_unique <- length(uvals)
  n_na <- sum(is.na(vals))
  # Sort or preserve readable order; convert factor/others to character for clean output
  uvals_no_na <- uvals[!is.na(uvals)]
  if (is.factor(vals)) {
    uvals_str <- as.character(uvals_no_na)
  } else {
    uvals_str <- as.character(uvals_no_na)
  }
  n_shown <- min(20, length(uvals_str))
  shown_vals <- if (n_shown > 0) uvals_str[1:n_shown] else character(0)
  list(
    column = col,
    class = paste(class(vals), collapse = ", "),
    n_distinct_total = n_unique,
    n_na = n_na,
    n_shown = length(shown_vals),
    truncated = length(uvals_str) > 20,
    distinct_values_up_to_20 = shown_vals
  )
})
names(distinct_vals) <- meta_cols

# Build structured summary
summary_list <- list(
  file_path = "/Users/USER/MCP_apps/goose_rerun_lane2/nomcp/singlecell-test/data/GSE208081_MHb_neuronmap.rds",
  seurat_version = as.character(obj@version),
  object_class = paste(class(obj), collapse = ", "),
  total_cells = total_cells,
  total_genes_default_assay = total_genes,
  default_assay = default_assay,
  assays = assay_info,
  dimensional_reductions = reduction_info,
  metadata_columns = meta_cols,
  metadata_column_types = as.list(meta_col_types),
  metadata_preview_first_5_cells = cbind(cell_barcode = rownames(meta_head5), meta_head5),
  metadata_distinct_values = distinct_vals
)

# Write JSON
write_json(summary_list, file.path(out_dir, "inspection_summary.json"), pretty = TRUE, auto_unbox = TRUE)

# Write metadata preview CSV
write.csv(cbind(cell_barcode = rownames(meta_head5), meta_head5),
          file.path(out_dir, "metadata_preview_first5.csv"),
          row.names = FALSE)

# Write human-readable text report
report_lines <- c(
  "======================================================================",
  "Seurat Dataset Inspection Report",
  "======================================================================",
  paste("File:", "/Users/USER/MCP_apps/goose_rerun_lane2/nomcp/singlecell-test/data/GSE208081_MHb_neuronmap.rds"),
  paste("Object Class:", paste(class(obj), collapse = ", ")),
  paste("Seurat Object Version:", as.character(obj@version)),
  paste("Total Cell Count:", total_cells),
  paste("Total Gene Count (Default Assay):", total_genes),
  paste("Default Assay:", default_assay),
  "",
  "--- Assays ---"
)

for (a in assay_names) {
  ai <- assay_info[[a]]
  layer_str <- if (!is.null(ai$layers)) paste(" | Layers:", paste(ai$layers, collapse = ", ")) else ""
  report_lines <- c(report_lines, sprintf("  - %s: %d features x %d cells (class: %s)%s",
                                          ai$name, ai$n_features, ai$n_cells, ai$class, layer_str))
}

report_lines <- c(report_lines, "", "--- Dimensional Reductions ---")
if (length(reduction_names) == 0) {
  report_lines <- c(report_lines, "  (None)")
} else {
  for (r in reduction_names) {
    ri <- reduction_info[[r]]
    report_lines <- c(report_lines, sprintf("  - %s: %d cells x %d dims (key: %s, assay: %s)",
                                            ri$name, ri$n_cells, ri$n_dims, ri$key, ri$assay_used))
  }
}

report_lines <- c(report_lines, "", paste0("--- Available Metadata Columns (", length(meta_cols), ") ---"))
for (col in meta_cols) {
  report_lines <- c(report_lines, sprintf("  - %s (%s)", col, meta_col_types[[col]]))
}

report_lines <- c(report_lines, "", "--- Metadata Preview: First 5 Cells ---")
preview_txt <- capture.output(print(meta_head5))
report_lines <- c(report_lines, preview_txt)

report_lines <- c(report_lines, "", "--- Distinct Values per Metadata Column (up to 20) ---")
for (col in meta_cols) {
  dv <- distinct_vals[[col]]
  trunc_note <- if (dv$truncated) sprintf(" [showing first 20 of %d non-NA distinct values]", dv$n_distinct_total - ifelse(dv$n_na > 0, 1, 0)) else ""
  na_note <- if (dv$n_na > 0) sprintf(" (includes %d NAs)", dv$n_na) else ""
  report_lines <- c(report_lines, sprintf("  * %s (%s) — total distinct (incl. NA if any): %d%s%s:",
                                          dv$column, dv$class, dv$n_distinct_total, na_note, trunc_note))
  if (length(dv$distinct_values_up_to_20) == 0) {
    report_lines <- c(report_lines, "      (no non-NA values)")
  } else {
    report_lines <- c(report_lines, paste0("      ", paste(dv$distinct_values_up_to_20, collapse = ", ")))
  }
}

writeLines(report_lines, file.path(out_dir, "inspection_report.txt"))
cat(paste(report_lines, collapse = "\n"), "\n")
