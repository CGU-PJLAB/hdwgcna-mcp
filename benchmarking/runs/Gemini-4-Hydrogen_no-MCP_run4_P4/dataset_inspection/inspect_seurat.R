suppressPackageStartupMessages({
  library(Seurat)
  library(jsonlite)
})

rds_path <- "/Users/USER/MCP_apps/goose_rerun_lane2/nomcp/singlecell-test/data/GSE208081_MHb_neuronmap.rds"
out_dir <- "/output/dataset_inspection"

cat("Loading Seurat object from:", rds_path, "\n")
obj <- readRDS(rds_path)

cat("Object class:", paste(class(obj), collapse = ", "), "\n")
if (!inherits(obj, "Seurat")) {
  stop("Loaded object is not a Seurat object!")
}

n_cells <- ncol(obj)
n_genes_default <- nrow(obj)
default_assay <- DefaultAssay(obj)
assays_list <- Assays(obj)
reductions_list <- Reductions(obj)
meta_df <- obj@meta.data
meta_cols <- colnames(meta_df)

# Per-assay details
assay_info <- list()
for (a in assays_list) {
  assay_obj <- obj[[a]]
  dims <- dim(assay_obj)
  layer_names <- tryCatch({
    Layers(assay_obj)
  }, error = function(e) {
    slotNames(assay_obj)
  })
  assay_info[[a]] <- list(
    class = paste(class(assay_obj), collapse = ", "),
    n_features = nrow(assay_obj),
    n_cells = ncol(assay_obj),
    layers_or_slots = layer_names
  )
}

# Per-reduction details
reduction_info <- list()
for (r in reductions_list) {
  red_obj <- obj[[r]]
  emb <- Embeddings(red_obj)
  reduction_info[[r]] <- list(
    class = paste(class(red_obj), collapse = ", "),
    n_cells = nrow(emb),
    n_dims = ncol(emb),
    key = Key(red_obj),
    assay_used = DefaultAssay(red_obj)
  )
}

# First 5 cells metadata
first5 <- head(meta_df, 5)
first5_with_barcode <- cbind(cell_barcode = rownames(first5), first5)
write.csv(first5_with_barcode, file = file.path(out_dir, "first_five_cells_metadata.csv"), row.names = FALSE)

# Up to 20 distinct values for each metadata column
distinct_summary <- list()
for (col in meta_cols) {
  vals <- meta_df[[col]]
  col_class <- paste(class(vals), collapse = ", ")
  n_na <- sum(is.na(vals))
  uniq_vals <- unique(vals[!is.na(vals)])
  n_unique <- length(uniq_vals)
  
  # Convert factor/other to character cleanly for display
  if (is.factor(uniq_vals)) {
    uniq_char <- as.character(uniq_vals)
  } else {
    uniq_char <- as.character(uniq_vals)
  }
  
  shown_vals <- head(uniq_char, 20)
  distinct_summary[[col]] <- list(
    column = col,
    class = col_class,
    n_unique_non_na = n_unique,
    n_na = n_na,
    up_to_20_distinct_values = shown_vals,
    truncated = n_unique > 20
  )
}

# Save JSON report
report_list <- list(
  rds_path = rds_path,
  seurat_version_object = as.character(Version(obj)),
  n_cells = n_cells,
  n_genes_default_assay = n_genes_default,
  default_assay = default_assay,
  assays = assay_info,
  reductions = reduction_info,
  metadata_columns = meta_cols,
  first_five_cells_metadata = first5_with_barcode,
  metadata_distinct_values = distinct_summary
)

write_json(report_list, path = file.path(out_dir, "dataset_inspection.json"), pretty = TRUE, auto_unbox = TRUE)

# Save human-readable text report
txt_path <- file.path(out_dir, "dataset_inspection_report.txt")
sink(txt_path)
cat("=== Seurat Dataset Inspection Report ===\n")
cat("File:", rds_path, "\n")
cat("Seurat Object Version:", as.character(Version(obj)), "\n")
cat("Cell count (ncol):", n_cells, "\n")
cat("Gene/Feature count in default assay (nrow):", n_genes_default, "\n")
cat("Default Assay:", default_assay, "\n\n")

cat("--- Assays (", length(assays_list), ") ---\n", sep = "")
for (a in names(assay_info)) {
  info <- assay_info[[a]]
  cat(sprintf("  * %s [%s]: %d features x %d cells | layers: %s\n",
              a, info$class, info$n_features, info$n_cells,
              paste(info$layers_or_slots, collapse = ", ")))
}
cat("\n")

cat("--- Dimensional Reductions (", length(reductions_list), ") ---\n", sep = "")
for (r in names(reduction_info)) {
  info <- reduction_info[[r]]
  cat(sprintf("  * %s [%s]: %d cells x %d dims | key: %s | assay: %s\n",
              r, info$class, info$n_cells, info$n_dims, info$key, info$assay_used))
}
cat("\n")

cat("--- Available Metadata Columns (", length(meta_cols), ") ---\n", sep = "")
for (i in seq_along(meta_cols)) {
  col <- meta_cols[i]
  info <- distinct_summary[[col]]
  cat(sprintf("  %2d. %s (%s) - %d distinct non-NA values, %d NAs\n",
              i, col, info$class, info$n_unique_non_na, info$n_na))
}
cat("\n")

cat("--- Metadata for First 5 Cells ---\n")
print(first5)
cat("\n")

cat("--- Up to 20 Distinct Values per Metadata Column ---\n")
for (col in meta_cols) {
  info <- distinct_summary[[col]]
  cat(sprintf("[%s] (%s; %d unique non-NA, %d NA):\n",
              col, info$class, info$n_unique_non_na, info$n_na))
  cat("  ", paste(info$up_to_20_distinct_values, collapse = ", "),
      if (info$truncated) " ... (truncated at 20)" else "", "\n", sep = "")
}
sink()

cat("Inspection complete. Files saved in:", out_dir, "\n")
cat(readLines(txt_path), sep = "\n")
