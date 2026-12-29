library(Seurat)

rds_path <- "/Users/USER/MCP_apps/goose_rerun_lane2/nomcp/singlecell-test/data/GSE208081_MHb_neuronmap.rds"
out_dir <- "/output/dataset_inspection"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(rds_path)

# Check class and version
obj_class <- paste(class(obj), collapse = ", ")
seurat_version <- tryCatch(as.character(Version(obj)), error = function(e) "N/A")

# Dimensions (default assay) and per-assay dimensions
default_assay <- DefaultAssay(obj)
assay_names <- Assays(obj)
assay_info <- lapply(assay_names, function(a) {
  mat <- obj[[a]]
  # handle Seurat v4 vs v5 layers/slots
  n_features <- nrow(mat)
  n_cells <- ncol(mat)
  slots_or_layers <- tryCatch({
    if ("Layers" %in% getNamespaceExports("SeuratObject")) {
      paste(Layers(mat), collapse = ", ")
    } else {
      paste(slotNames(mat), collapse = ", ")
    }
  }, error = function(e) "")
  data.frame(
    assay = a,
    n_genes_features = n_features,
    n_cells = n_cells,
    layers_or_slots = slots_or_layers,
    stringsAsFactors = FALSE
  )
})
assay_df <- do.call(rbind, assay_info)

# Reductions
red_names <- Reductions(obj)
red_info <- if (length(red_names) > 0) {
  do.call(rbind, lapply(red_names, function(r) {
    emb <- Embeddings(obj, reduction = r)
    data.frame(
      reduction = r,
      n_cells = nrow(emb),
      n_dims = ncol(emb),
      assay_used = tryCatch(DefaultAssay(obj[[r]]), error = function(e) NA_character_),
      stringsAsFactors = FALSE
    )
  }))
} else {
  data.frame(reduction = character(), n_cells = integer(), n_dims = integer(), assay_used = character())
}

# Metadata
meta <- obj@meta.data
meta_cols <- colnames(meta)

# Preview first 5 cells
meta_head5 <- head(meta, 5)
write.csv(meta_head5, file.path(out_dir, "metadata_first5_cells.csv"), row.names = TRUE)

# Distinct values (up to 20) per metadata column
distinct_list <- lapply(meta_cols, function(col) {
  vals <- meta[[col]]
  n_total <- length(vals)
  n_na <- sum(is.na(vals))
  uvals <- unique(vals[!is.na(vals)])
  n_unique <- length(uvals)
  if (is.factor(uvals)) uvals <- as.character(uvals)
  shown <- head(uvals, 20)
  list(
    column = col,
    class = paste(class(vals), collapse = "/"),
    n_unique_non_na = n_unique,
    n_na = n_na,
    values_up_to_20 = shown
  )
})

# Write structured summary text/markdown and JSON-like/TSV files
report_lines <- c(
  "# Seurat Dataset Inspection Report",
  "",
  paste0("- **Dataset path**: `", rds_path, "`"),
  paste0("- **Object class**: `", obj_class, "` (Seurat object version: `", seurat_version, "`)"),
  paste0("- **Total cells (`ncol(obj)`)**: ", ncol(obj)),
  paste0("- **Total genes/features in default assay (`nrow(obj)`, default assay `", default_assay, "`)**: ", nrow(obj)),
  paste0("- **Default assay**: `", default_assay, "`"),
  paste0("- **Assays present**: ", paste(assay_names, collapse = ", ")),
  paste0("- **Dimensional reductions present**: ", ifelse(length(red_names) > 0, paste(red_names, collapse = ", "), "None")),
  paste0("- **Metadata columns (", length(meta_cols), ")**: ", paste(meta_cols, collapse = ", ")),
  "",
  "## Assays Detail",
  ""
)

write.csv(assay_df, file.path(out_dir, "assays_summary.csv"), row.names = FALSE)
for (i in seq_len(nrow(assay_df))) {
  report_lines <- c(report_lines, paste0(
    "- **", assay_df$assay[i], "**: ", assay_df$n_genes_features[i], " genes/features x ",
    assay_df$n_cells[i], " cells (layers/slots: `", assay_df$layers_or_slots[i], "`)"
  ))
}

report_lines <- c(report_lines, "", "## Dimensional Reductions Detail", "")
write.csv(red_info, file.path(out_dir, "reductions_summary.csv"), row.names = FALSE)
if (nrow(red_info) > 0) {
  for (i in seq_len(nrow(red_info))) {
    report_lines <- c(report_lines, paste0(
      "- **", red_info$reduction[i], "**: ", red_info$n_cells[i], " cells x ",
      red_info$n_dims[i], " dimensions (assay used: `", red_info$assay_used[i], "`)"
    ))
  }
} else {
  report_lines <- c(report_lines, "- None")
}

report_lines <- c(report_lines, "", "## Metadata Preview (First 5 Cells)", "", "```")
report_lines <- c(report_lines, capture.output(print(meta_head5, width = 1000)))
report_lines <- c(report_lines, "```", "", "## Metadata Columns & Distinct Values (Up to 20 per Column)", "")

distinct_df_rows <- list()
for (item in distinct_list) {
  vals_str <- paste(as.character(item$values_up_to_20), collapse = ", ")
  trunc_note <- if (item$n_unique_non_na > 20) paste0(" ... (showing 20 of ", item$n_unique_non_na, ")") else ""
  report_lines <- c(report_lines, paste0(
    "- **`", item$column, "`** (type: `", item$class, "`, unique non-NA: ", item$n_unique_non_na,
    ", NAs: ", item$n_na, "): ", vals_str, trunc_note
  ))
  distinct_df_rows[[length(distinct_df_rows) + 1]] <- data.frame(
    column = item$column,
    class = item$class,
    n_unique_non_na = item$n_unique_non_na,
    n_na = item$n_na,
    distinct_values_up_to_20 = paste0(vals_str, trunc_note),
    stringsAsFactors = FALSE
  )
}

distinct_df <- do.call(rbind, distinct_df_rows)
write.csv(distinct_df, file.path(out_dir, "metadata_distinct_values.csv"), row.names = FALSE)

# Also write plain text summary and markdown report
writeLines(report_lines, file.path(out_dir, "dataset_inspection_report.md"))
writeLines(report_lines, file.path(out_dir, "dataset_inspection_summary.txt"))

cat("Inspection completed successfully.\n")
