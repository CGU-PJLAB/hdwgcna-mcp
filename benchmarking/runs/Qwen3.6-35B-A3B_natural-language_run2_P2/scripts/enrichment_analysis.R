suppressPackageStartupMessages({
  library(hdWGCNA, attach.required = FALSE)
  library(WGCNA)
  library(Seurat)
  library(tidyverse)
  library(cowplot)
  library(patchwork)
  library(igraph)
  library(enrichR)
  library(jsonlite)
})

app_version <- "1.0.0"
random_seed <- 1
set.seed(random_seed)

step_name <- "enrichment_analysis"
output_dir <- "/Users/USER/MCP_apps/goose_rerun/workspace/Qwen35B_NL_P2"
input_rds_path <- NULL
state_rds_path <- "/Users/USER/MCP_apps/goose_rerun/workspace/Qwen35B_NL_P2/state/04_module_analysis.rds"
plots_dir <- file.path(output_dir, "plots")
tables_dir <- file.path(output_dir, "tables")
state_dir <- file.path(output_dir, "state")
enrichr_dir <- file.path(output_dir, "enrichr_plots")
result_json_path <- "/Users/USER/MCP_apps/goose_rerun/workspace/Qwen35B_NL_P2/results/enrichment_analysis_result.json"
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
seurat_obj <- RunEnrichr(seurat_obj, dbs = enrichr_dbs, max_genes = enrichr_max_genes, wgcna_name = wgcna_name)
enrich_df <- GetEnrichrTable(seurat_obj, wgcna_name = wgcna_name)
enrichment_path <- file.path(tables_dir, "enrichment.csv")
write.csv(enrich_df, enrichment_path, row.names = FALSE)
add_artifact(enrichment_path, "enrichment_csv")
EnrichrBarPlot(
  seurat_obj,
  outdir = enrichr_dir,
  n_terms = enrichr_n_terms,
  plot_size = c(5, 7),
  logscale = TRUE
)
for (path in list.files(enrichr_dir, full.names = TRUE)) {
  add_artifact(path, "enrichr_plot")
}
summary <- list(analysis_scope = "all modules", databases = enrichr_dbs, n_enrichment_rows = nrow(enrich_df))
state_rds_path <- file.path(output_dir, "analyzed_hdwgcna_seurat.rds")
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
