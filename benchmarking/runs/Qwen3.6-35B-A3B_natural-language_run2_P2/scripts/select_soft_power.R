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

step_name <- "select_soft_power"
output_dir <- "/Users/USER/MCP_apps/goose_rerun/workspace/Qwen35B_NL_P2"
input_rds_path <- NULL
state_rds_path <- "/Users/USER/MCP_apps/goose_rerun/workspace/Qwen35B_NL_P2/state/03_network.rds"
plots_dir <- file.path(output_dir, "plots")
tables_dir <- file.path(output_dir, "tables")
state_dir <- file.path(output_dir, "state")
enrichr_dir <- file.path(output_dir, "enrichr_plots")
result_json_path <- "/Users/USER/MCP_apps/goose_rerun/workspace/Qwen35B_NL_P2/results/select_soft_power_result.json"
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
select_soft_power <- function(seurat_obj, r2_threshold = 0.8) {
  power_table <- GetPowerTable(seurat_obj)
  suitable_powers <- power_table %>%
    filter(SFT.R.sq >= r2_threshold) %>%
    arrange(Power)

  if (nrow(suitable_powers) == 0) {
    warning(
      "No soft power meets the R^2 threshold. Consider lowering the threshold.",
      " Choosing the power with the highest R^2 value instead."
    )
    best_idx <- which.max(power_table$SFT.R.sq)
    selected_power <- power_table$Power[best_idx]
    selected_r2 <- power_table$SFT.R.sq[best_idx]
    selected_mean_connectivity <- power_table$mean.k.[best_idx]
  } else {
    selected_power <- suitable_powers$Power[1]
    selected_r2 <- suitable_powers$SFT.R.sq[1]
    selected_mean_connectivity <- suitable_powers$mean.k.[1]
  }

  message(
    "Selected soft power: ", selected_power,
    " with R^2: ", selected_r2,
    " and mean connectivity: ", selected_mean_connectivity
  )
  list(
    selected_soft_power = selected_power,
    selected_r2 = selected_r2,
    selected_mean_connectivity = selected_mean_connectivity
  )
}

selected <- select_soft_power(seurat_obj, r2_threshold = r2_threshold)
summary <- selected
summary$r2_threshold <- r2_threshold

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
