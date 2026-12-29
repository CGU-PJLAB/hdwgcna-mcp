suppressPackageStartupMessages({
  library(hdWGCNA, attach.required = FALSE)
  library(WGCNA)
  library(Seurat)
  library(tidyverse)
  library(cowplot)
  library(patchwork)
  library(igraph)

  library(jsonlite)
})

app_version <- "1.0.0"
random_seed <- 1
set.seed(random_seed)

step_name <- "setup_metacells"
output_dir <- "/Users/USER/MCP_apps/goose_rerun/workspace/ClaudeDesktop_APP_1"
input_rds_path <- NULL
state_rds_path <- "/Users/USER/MCP_apps/goose_rerun/workspace/ClaudeDesktop_APP_1/state/02_prepare_data.rds"
plots_dir <- file.path(output_dir, "plots")
tables_dir <- file.path(output_dir, "tables")
state_dir <- file.path(output_dir, "state")
enrichr_dir <- file.path(output_dir, "enrichr_plots")
result_json_path <- "/Users/USER/MCP_apps/goose_rerun/workspace/ClaudeDesktop_APP_1/results/setup_metacells_result.json"
n_threads <- 10
wgcna_name <- "WGCNA"
sample_column <- "Sample"
annotation_column <- "cell_type"
condition_column <- "Group"
group_name <- "MHb-Neuron"
group_by <- c("Sample", "Group", "cell_type", "annotation")
ident_group <- "annotation"
reduction <- "harmony"
umap_reduction <- "umap"
assay_name <- "RNA"
slot_name <- "data"
gene_select <- "fraction"
fraction <- 0.05
metacell_k <- 25
max_shared <- 15
min_cells <- 25
target_metacells <- 100
network_type <- "signed"
tom_type <- "signed"
cor_type <- "pearson"
soft_power <- 7
r2_threshold <- 0.8
min_module_size <- 30
merge_cut_height <- 0.25
n_hubs <- 10
n_other <- 5
edge_prop <- 0.75
module_umap_edge_prop <- 0.05
module_umap_label_hubs <- 5
module_score_n_genes <- 25
module_score_method <- "UCell"
enrichr_dbs <- c("GO_Biological_Process_2021", "GO_Cellular_Component_2021", "GO_Molecular_Function_2021", "WikiPathways_2019_Mouse", "KEGG_2019_Mouse")
enrichr_max_genes <- 100
enrichr_n_terms <- 10
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(state_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(enrichr_dir, recursive = TRUE, showWarnings = FALSE)
artifacts <- list()
summary <- list()
add_artifact <- function(path, type) {
  artifacts[[length(artifacts) + 1]] <<- list(
    path = normalizePath(path, winslash = "/", mustWork = FALSE),
    type = type,
    step = step_name
  )
}

atomic_save_rds <- function(object, path) {
  temporary <- tempfile(pattern = ".hdwgcna-state-", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) stop("Could not replace Seurat checkpoint: ", path)
}
seurat_obj <- readRDS(state_rds_path)
n_cells_read <- ncol(seurat_obj)
if (!annotation_column %in% colnames(seurat_obj@meta.data)) stop("Cell annotation column is missing from Seurat metadata.")
cells_use <- rownames(seurat_obj@meta.data)[which(as.character(seurat_obj@meta.data[[annotation_column]]) == group_name)]
if (length(cells_use) == 0) stop("No cells match the selected cell group.")
seurat_obj <- SetupForWGCNA(seurat_obj, gene_select = gene_select, fraction = fraction, wgcna_name = wgcna_name)
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = group_by,
  cells.use = cells_use,
  k = metacell_k,
  max_shared = max_shared,
  min_cells = min_cells,
  target_metacells = target_metacells,
  reduction = reduction,
  ident.group = ident_group
)
seurat_obj <- NormalizeMetacells(seurat_obj)
metacell_obj <- GetMetacellObject(seurat_obj, wgcna_name = wgcna_name)
n_metacells_created <- ncol(metacell_obj)
metacell_plot_mode <- "UMAP"
p_metacells <- tryCatch({
  features_for_plot <- VariableFeatures(seurat_obj)
  if (n_metacells_created < 6 || length(features_for_plot) < 3) stop("Too few metacells or variable genes for UMAP")
  plot_obj <- metacell_obj
  features_for_plot <- intersect(features_for_plot, rownames(plot_obj))
  if (length(features_for_plot) < 3) stop("Too few shared variable genes for UMAP")
  VariableFeatures(plot_obj) <- features_for_plot
  plot_dims <- min(15, n_metacells_created - 2, length(features_for_plot) - 1)
  plot_obj <- ScaleData(plot_obj, features = features_for_plot, verbose = FALSE)
  plot_obj <- RunPCA(plot_obj, features = features_for_plot, npcs = plot_dims, verbose = FALSE)
  plot_obj <- RunUMAP(plot_obj, reduction = "pca", dims = seq_len(plot_dims), n.neighbors = min(15, n_metacells_created - 1), verbose = FALSE)
  p_sample <- DimPlot(plot_obj, reduction = "umap", group.by = sample_column) + ggtitle("By sample")
  p_condition <- DimPlot(plot_obj, reduction = "umap", group.by = condition_column) + ggtitle("By condition")
  p_sample + p_condition
}, error = function(e) {
  metacell_plot_mode <<- "sample_condition_counts"
  plot_meta <- metacell_obj@meta.data
  plot_meta$sample_label <- if (sample_column %in% colnames(plot_meta)) as.character(plot_meta[[sample_column]]) else "All samples"
  plot_meta$condition_label <- if (condition_column %in% colnames(plot_meta)) as.character(plot_meta[[condition_column]]) else "All conditions"
  ggplot(plot_meta, aes(x = sample_label, fill = condition_label)) +
    geom_bar(position = "dodge") +
    labs(x = "Sample", y = "Metacells", fill = "Condition") +
    theme_minimal() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
})
metacell_plot_path <- file.path(plots_dir, "metacell_distribution.png")
ggsave(metacell_plot_path, plot = p_metacells, width = 10, height = 5, dpi = 300)
add_artifact(metacell_plot_path, "metacell_distribution_png")
metacell_metadata <- metacell_obj@meta.data
if (!ident_group %in% colnames(metacell_metadata)) stop("Metacell identity column is missing from metacell metadata.")
count_labels <- as.character(metacell_metadata[[ident_group]])
count_labels[is.na(count_labels) | trimws(count_labels) == ""] <- "Unassigned"
metacell_counts <- as.data.frame(table(count_labels), stringsAsFactors = FALSE)
colnames(metacell_counts) <- c("cell_group", "metacells")
metacell_counts <- metacell_counts[order(-metacell_counts$metacells, metacell_counts$cell_group), , drop = FALSE]
metacell_counts$cell_group <- factor(metacell_counts$cell_group, levels = metacell_counts$cell_group)
count_plot <- ggplot(metacell_counts, aes(x = cell_group, y = metacells, fill = cell_group)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = metacells), vjust = -0.4, fontface = "bold", size = 4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = setNames(grDevices::hcl.colors(nrow(metacell_counts), "Spectral"), levels(metacell_counts$cell_group))) +
  labs(title = "Metacell distribution across cell groups", x = ident_group, y = "Number of metacells") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none", panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1), plot.title = element_text(face = "bold"))
metacell_counts_plot_path <- file.path(plots_dir, "metacell_counts.png")
ggsave(metacell_counts_plot_path, plot = count_plot, width = max(8, min(20, nrow(metacell_counts) * 0.8)), height = 5, dpi = 300)
add_artifact(metacell_counts_plot_path, "metacell_counts_png")
metacell_counts_path <- file.path(tables_dir, "metacell_counts.csv")
write.csv(metacell_counts, metacell_counts_path, row.names = FALSE)
add_artifact(metacell_counts_path, "metacell_counts_csv")
summary <- list(
  wgcna_name = wgcna_name,
  group_by = group_by,
  ident_group = ident_group,
  group_name = group_name,
  annotation_column = annotation_column,
  sample_column = sample_column,
  condition_column = condition_column,
  metacell_k = metacell_k,
  max_shared = max_shared,
  min_cells = min_cells,
  target_metacells = target_metacells,
  reduction = reduction,
  n_input_cells = n_cells_read,
  n_cells_read = n_cells_read,
  n_cells_selected = length(cells_use),
  n_metacells = n_metacells_created,
  n_metacells_created = n_metacells_created,
  metacell_plot_mode = metacell_plot_mode,
  metacell_group_column = ident_group,
  n_metacell_groups = nrow(metacell_counts),
  metacells_by_group = as.list(setNames(metacell_counts$metacells, as.character(metacell_counts$cell_group)))
)
state_rds_path <- file.path(state_dir, "02_prepare_data.rds")
atomic_save_rds(seurat_obj, state_rds_path)
add_artifact(state_rds_path, "hdwgcna_state_rds")

loaded_packages <- sort(loadedNamespaces())
software <- list(
  hdwgcna_mcp_app = app_version,
  r = R.version.string,
  platform = R.version$platform,
  random_seed = random_seed,
  packages = setNames(lapply(loaded_packages, function(p) as.character(utils::packageVersion(p))), loaded_packages)
)
payload <- list(
  step = step_name,
  state_rds_path = state_rds_path,
  artifacts = artifacts,
  summary = summary,
  software = software
)
write_json(payload, result_json_path, auto_unbox = TRUE, pretty = TRUE, null = "null")
