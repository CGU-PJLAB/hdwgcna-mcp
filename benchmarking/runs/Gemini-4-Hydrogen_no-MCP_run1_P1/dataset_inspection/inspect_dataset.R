suppressPackageStartupMessages({
  library(Seurat)
  library(jsonlite)
})

rds_path <- "/data/GSE208081_MHb_neuronmap.rds"
out_dir <- "/output/dataset_inspection"

obj <- readRDS(rds_path)

cat("=== OBJECT CLASS ===\n")
print(class(obj))

cat("=== DEFAULT ASSAY ===\n")
cat(DefaultAssay(obj), "\n")

cat("=== DIMENSIONS (genes x cells) ===\n")
dims <- dim(obj)
cat("Genes (default assay):", dims[1], "\n")
cat("Cells:", dims[2], "\n")

assay_names <- Assays(obj)
cat("=== ASSAYS ===\n")
for (a in assay_names) {
  a_obj <- obj[[a]]
  cat(sprintf("- %s: %d features x %d cells (class: %s)\n", a, nrow(a_obj), ncol(a_obj), paste(class(a_obj), collapse=", ")))
}

red_names <- Reductions(obj)
cat("=== REDUCTIONS ===\n")
for (r in red_names) {
  r_obj <- obj[[r]]
  emb <- Embeddings(r_obj)
  cat(sprintf("- %s: %d cells x %d dims (key: %s, assay.used: %s)\n", r, nrow(emb), ncol(emb), Key(r_obj), DefaultAssay(r_obj)))
}

meta <- obj@meta.data
cat("=== METADATA COLUMNS ===\n")
cat(paste(colnames(meta), collapse=", "), "\n")

cat("=== METADATA PREVIEW (FIRST 5 CELLS) ===\n")
preview_df <- head(meta, 5)
print(preview_df)

# Save preview as CSV
write.csv(preview_df, file.path(out_dir, "metadata_preview_first5.csv"), row.names = TRUE)

# Collect up to 20 distinct values for each metadata column
distinct_vals <- list()
cat("=== DISTINCT VALUES PER METADATA COLUMN (UP TO 20) ===\n")
for (col in colnames(meta)) {
  vals <- meta[[col]]
  u_vals <- unique(vals)
  n_unique <- length(u_vals)
  n_na <- sum(is.na(vals))
  u_non_na <- u_vals[!is.na(u_vals)]
  shown <- head(as.character(u_non_na), 20)
  distinct_vals[[col]] <- list(
    class = paste(class(vals), collapse = ", "),
    n_unique = n_unique,
    n_na = n_na,
    sample_values = shown
  )
  cat(sprintf("\n[%s] (class: %s, unique: %d, NA: %d)\n", col, paste(class(vals), collapse=", "), n_unique, n_na))
  cat("  Values (up to 20): ", paste(shown, collapse = " | "), "\n")
}

# Save structured JSON summary
summary_list <- list(
  file = rds_path,
  object_class = as.character(class(obj)),
  default_assay = DefaultAssay(obj),
  n_genes_default_assay = dims[1],
  n_cells = dims[2],
  assays = lapply(assay_names, function(a) {
    a_obj <- obj[[a]]
    list(
      name = a,
      n_features = nrow(a_obj),
      n_cells = ncol(a_obj),
      class = as.character(class(a_obj)),
      layers_or_slots = tryCatch(Layers(a_obj), error = function(e) slotNames(a_obj))
    )
  }),
  reductions = lapply(red_names, function(r) {
    r_obj <- obj[[r]]
    emb <- Embeddings(r_obj)
    list(
      name = r,
      n_cells = nrow(emb),
      n_dims = ncol(emb),
      key = Key(r_obj),
      assay_used = DefaultAssay(r_obj)
    )
  }),
  metadata_columns = colnames(meta),
  metadata_preview_first5 = cbind(cell_barcode = rownames(preview_df), preview_df),
  metadata_distinct_values = distinct_vals
)

write_json(summary_list, file.path(out_dir, "inspection_summary.json"), pretty = TRUE, auto_unbox = TRUE)
