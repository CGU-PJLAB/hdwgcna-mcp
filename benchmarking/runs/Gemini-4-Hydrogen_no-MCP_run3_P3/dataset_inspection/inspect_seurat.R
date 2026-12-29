suppressPackageStartupMessages({
  library(Seurat)
  library(jsonlite)
})

rds_path <- "/Users/USER/MCP_apps/goose_rerun_lane2/nomcp/singlecell-test/data/GSE208081_MHb_neuronmap.rds"
out_dir <- "/output/dataset_inspection"

cat("Loading Seurat object from:", rds_path, "\n")
obj <- readRDS(rds_path)
cat("Object class:", paste(class(obj), collapse = ", "), "\n")
cat("Seurat object version:", as.character(Version(obj)), "\n\n")

# Dimensions
n_genes <- nrow(obj)
n_cells <- ncol(obj)
cat("=== Dimensions ===\n")
cat("Default assay:", DefaultAssay(obj), "\n")
cat("Number of genes (default assay):", n_genes, "\n")
cat("Number of cells:", n_cells, "\n\n")

# Assays
assays <- Assays(obj)
cat("=== Assays ===\n")
cat(paste(assays, collapse = ", "), "\n")
assay_dims <- lapply(assays, function(a) {
  d <- dim(obj[[a]])
  cat(sprintf("  - %s: %d features x %d cells\n", a, d[1], d[2]))
  list(assay = a, features = d[1], cells = d[2])
})
cat("\n")

# Dimensional reductions
reductions <- Reductions(obj)
cat("=== Dimensional Reductions ===\n")
if (length(reductions) == 0) {
  cat("None\n")
} else {
  cat(paste(reductions, collapse = ", "), "\n")
  for (r in reductions) {
    emb <- Embeddings(obj, reduction = r)
    cat(sprintf("  - %s: %d cells x %d dims (key: %s)\n", r, nrow(emb), ncol(emb), Key(obj[[r]])))
  }
}
cat("\n")

# Metadata columns
meta <- obj@meta.data
meta_cols <- colnames(meta)
cat("=== Metadata Columns (", length(meta_cols), ") ===\n", sep = "")
for (col in meta_cols) {
  cat(sprintf("  - %s (%s)\n", col, paste(class(meta[[col]]), collapse = "/")))
}
cat("\n")

# First five cells metadata
cat("=== Metadata for First 5 Cells ===\n")
first5 <- head(meta, 5)
print(first5)
write.csv(first5, file = file.path(out_dir, "first_5_cells_metadata.csv"), row.names = TRUE)
cat("\n")

# Up to 20 distinct values per metadata column
cat("=== Distinct Values per Metadata Column (up to 20) ===\n")
distinct_info <- list()
for (col in meta_cols) {
  vals <- meta[[col]]
  n_na <- sum(is.na(vals))
  uniq_vals <- unique(vals[!is.na(vals)])
  n_uniq <- length(uniq_vals)
  shown <- head(uniq_vals, 20)
  shown_chr <- as.character(shown)
  cat(sprintf("Column: %s | class: %s | total distinct (non-NA): %d | NAs: %d\n",
              col, paste(class(vals), collapse = "/"), n_uniq, n_na))
  cat("  Values (up to 20): ", paste(shown_chr, collapse = ", "), "\n")
  distinct_info[[col]] <- list(
    class = paste(class(vals), collapse = "/"),
    n_distinct_non_na = n_uniq,
    n_na = n_na,
    values_up_to_20 = shown_chr
  )
}

# Save summary JSON and text report
summary_list <- list(
  rds_path = rds_path,
  object_class = paste(class(obj), collapse = ", "),
  seurat_version = as.character(Version(obj)),
  default_assay = DefaultAssay(obj),
  n_genes = n_genes,
  n_cells = n_cells,
  assays = assay_dims,
  reductions = lapply(reductions, function(r) {
    emb <- Embeddings(obj, reduction = r)
    list(name = r, cells = nrow(emb), dims = ncol(emb), key = Key(obj[[r]]))
  }),
  metadata_columns = meta_cols,
  first_5_cells = first5,
  metadata_distinct_values = distinct_info
)

write_json(summary_list, path = file.path(out_dir, "inspection_summary.json"), pretty = TRUE, auto_unbox = TRUE)
cat("\nSaved inspection outputs to:", out_dir, "\n")
