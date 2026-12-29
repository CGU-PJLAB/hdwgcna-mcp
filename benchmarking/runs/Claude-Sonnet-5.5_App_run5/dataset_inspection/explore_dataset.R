suppressPackageStartupMessages({
  library(Seurat)
  library(jsonlite)
})

seurat_rds_path <- "/Users/USER/MCP_apps/goose_rerun_lane2/workspace/GSE208081_MHb_neuronmap.rds"
result_json_path <- "/Users/USER/MCP_apps/goose_rerun_lane2/workspace/Claude_APP_5/dataset_inspection/dataset_exploration.json"
max_rows <- 20
max_unique_values <- 50

seurat_obj <- readRDS(seurat_rds_path)
metadata <- seurat_obj@meta.data
metadata_head <- head(seurat_obj@meta.data, max_rows)
metadata_colnames <- colnames(seurat_obj@meta.data)
metadata_column_classes <- as.list(vapply(metadata, function(x) paste(class(x), collapse = '/'), character(1)))
unique_values <- lapply(metadata, function(column) {
  values <- unique(as.character(column))
  values <- values[!is.na(values)]
  head(sort(values), max_unique_values)
})
unique_value_counts <- as.list(vapply(unique_values, length, integer(1)))
object_attributes <- attributes(seurat_obj)
attribute_summary <- list(
  names = names(object_attributes),
  class = class(seurat_obj)
)
assays <- tryCatch(names(seurat_obj@assays), error = function(e) character())
reductions <- tryCatch(names(seurat_obj@reductions), error = function(e) character())
active_ident <- tryCatch(as.character(levels(Idents(seurat_obj))), error = function(e) character())
dims <- tryCatch(dim(seurat_obj), error = function(e) c(NA_integer_, NA_integer_))
payload <- list(
  object_class = class(seurat_obj),
  dimensions = list(features = dims[[1]], cells = dims[[2]]),
  assays = assays,
  reductions = reductions,
  active_ident_levels = active_ident,
  metadata_colnames = metadata_colnames,
  metadata_column_classes = metadata_column_classes,
  metadata_head = metadata_head,
  unique_values = unique_values,
  unique_value_counts = unique_value_counts,
  attributes = attribute_summary
)
write_json(payload, result_json_path, auto_unbox = TRUE, pretty = TRUE, null = 'null')
