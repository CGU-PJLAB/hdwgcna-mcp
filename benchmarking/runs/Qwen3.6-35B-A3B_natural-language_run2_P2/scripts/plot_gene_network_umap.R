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

step_name <- "plot_gene_network_umap"
output_dir <- "/Users/USER/MCP_apps/goose_rerun/workspace/Qwen35B_NL_P2"
input_rds_path <- NULL
state_rds_path <- "/Users/USER/MCP_apps/goose_rerun/workspace/Qwen35B_NL_P2/state/04_module_analysis.rds"
plots_dir <- file.path(output_dir, "plots")
tables_dir <- file.path(output_dir, "tables")
state_dir <- file.path(output_dir, "state")
enrichr_dir <- file.path(output_dir, "enrichr_plots")
result_json_path <- "/Users/USER/MCP_apps/goose_rerun/workspace/Qwen35B_NL_P2/results/plot_gene_network_umap_result.json"
n_threads <- 10
wgcna_name <- "WGCNA"
sample_column <- "orig.ident"
annotation_column <- "final_annotation"
condition_column <- "condition"
group_name <- "MHb-Neuron"
group_by <- c("final_annotation", "orig.ident", "condition")
ident_group <- "final_annotation"
reduction <- "integrated.cca"
umap_reduction <- "umap.cca"
assay_name <- "RNA"
slot_name <- "data"
gene_select <- "fraction"
fraction <- 0.05
metacell_k <- 20
max_shared <- 10
min_cells <- 100
target_metacells <- 1000
network_type <- "signed"
tom_type <- "signed"
cor_type <- "pearson"
soft_power <- NULL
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
net <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
if (!is.null(net$TOMFiles) && length(net$TOMFiles) > 0) {
  current_tom <- net$TOMFiles[[1]]
  expected_tom <- file.path(output_dir, "TOM", basename(current_tom))
  if (!file.exists(current_tom) && file.exists(expected_tom)) {
    net$TOMFiles[[1]] <- normalizePath(expected_tom, winslash = "/")
    seurat_obj <- SetNetworkData(seurat_obj, net, wgcna_name = wgcna_name)
  }
}
options(future.globals.maxSize = 64 * 1024^3)
future::plan(future::sequential)
seurat_obj <- RunModuleUMAP(seurat_obj, n_hubs = n_hubs, n_neighbors = 15, min_dist = 0.1)
gene_network_umap_path <- file.path(plots_dir, "gene_network_umap.png")
png(gene_network_umap_path, width = 3000, height = 2700, res = 300)
ModuleUMAPPlot(
  seurat_obj,
  edge_prop = module_umap_edge_prop,
  label_hubs = module_umap_label_hubs,
  keep_grey_edges = FALSE
)
dev.off()
add_artifact(gene_network_umap_path, "gene_network_umap_png")
summary <- list(n_hubs = n_hubs)
state_rds_path <- file.path(state_dir, "04_module_analysis.rds")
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
