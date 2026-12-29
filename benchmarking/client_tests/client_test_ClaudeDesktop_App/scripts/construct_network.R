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

step_name <- "construct_network"
output_dir <- "/Users/USER/MCP_apps/goose_rerun/workspace/ClaudeDesktop_APP_1"
input_rds_path <- NULL
state_rds_path <- "/Users/USER/MCP_apps/goose_rerun/workspace/ClaudeDesktop_APP_1/state/03_network.rds"
plots_dir <- file.path(output_dir, "plots")
tables_dir <- file.path(output_dir, "tables")
state_dir <- file.path(output_dir, "state")
enrichr_dir <- file.path(output_dir, "enrichr_plots")
result_json_path <- "/Users/USER/MCP_apps/goose_rerun/workspace/ClaudeDesktop_APP_1/results/construct_network_result.json"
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
min_module_size <- 50
merge_cut_height <- 0.2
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
seurat_obj <- ConstructNetwork(
  seurat_obj,
  soft_power = soft_power,
  tom_outdir = file.path(output_dir, "TOM"),
  tom_name = "network",
  overwrite_tom = TRUE,
  networkType = network_type,
  TOMType = tom_type,
  corType = cor_type,
  minModuleSize = min_module_size,
  mergeCutHeight = merge_cut_height
)
net <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
if (!is.null(net$TOMFiles) && length(net$TOMFiles) > 0) {
  current_tom <- net$TOMFiles[[1]]
  expected_tom <- file.path(output_dir, "TOM", basename(current_tom))
  if (!file.exists(current_tom) && file.exists(expected_tom)) {
    net$TOMFiles[[1]] <- normalizePath(expected_tom, winslash = "/")
    seurat_obj <- SetNetworkData(seurat_obj, net, wgcna_name = wgcna_name)
  }
}
net <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
for (tom_file in net$TOMFiles) {
  if (file.exists(tom_file)) add_artifact(tom_file, "tom_rda")
}
dendrogram_path <- file.path(plots_dir, "dendrogram.png")
png(dendrogram_path, width = 3000, height = 1500, res = 300)
PlotDendrogram(seurat_obj, main = paste(group_name, "hdWGCNA Dendrogram"))
dev.off()
add_artifact(dendrogram_path, "dendrogram_png")
network_modules <- GetModules(seurat_obj, wgcna_name = wgcna_name)
network_power_table <- GetPowerTable(seurat_obj)
used_power <- network_power_table[network_power_table$Power == soft_power, , drop = FALSE]
summary <- list(soft_power = soft_power, cor_type = cor_type,
  n_modules = length(setdiff(unique(as.character(network_modules$module)), "grey")),
  n_network_genes = nrow(network_modules),
  used_power_r2 = if (nrow(used_power)) used_power$SFT.R.sq[[1]] else NULL,
  used_power_mean_connectivity = if (nrow(used_power)) used_power$mean.k.[[1]] else NULL)
state_rds_path <- file.path(state_dir, "03_network.rds")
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
