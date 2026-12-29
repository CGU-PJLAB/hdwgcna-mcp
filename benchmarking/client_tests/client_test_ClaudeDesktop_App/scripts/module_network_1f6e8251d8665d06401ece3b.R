suppressPackageStartupMessages(library(hdWGCNA, attach.required = FALSE))
app_version <- "1.0.0"
random_seed <- 1
set.seed(random_seed)
seurat_obj <- readRDS("/Users/USER/MCP_apps/goose_rerun/workspace/ClaudeDesktop_APP_1/state/04_module_analysis.rds")
output_dir <- "/Users/USER/MCP_apps/goose_rerun/workspace/ClaudeDesktop_APP_1"
wgcna_name <- "WGCNA"
selected_module <- "turquoise"
plot_dir <- "/Users/USER/MCP_apps/goose_rerun/workspace/ClaudeDesktop_APP_1/plots/module_networks/1f6e8251d8665d06401ece3b"
net <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
if (!is.null(net$TOMFiles) && length(net$TOMFiles) > 0) {
  current_tom <- net$TOMFiles[[1]]
  expected_tom <- file.path(output_dir, "TOM", basename(current_tom))
  if (!file.exists(current_tom) && file.exists(expected_tom)) {
    net$TOMFiles[[1]] <- normalizePath(expected_tom, winslash = "/")
    seurat_obj <- SetNetworkData(seurat_obj, net, wgcna_name = wgcna_name)
  }
}
modules <- GetModules(seurat_obj, wgcna_name = wgcna_name)
stopifnot(selected_module %in% as.character(modules$module))
stopifnot(paste0("kME_", selected_module) %in% colnames(modules))
ModuleNetworkPlot(seurat_obj, mods = selected_module, outdir = plot_dir,
  n_inner = 10, n_outer = 15, edge.alpha = 0.25,
  vertex.size = 6, plot_size = c(5.5, 5.5), wgcna_name = wgcna_name)
loaded_packages <- sort(loadedNamespaces())
software <- list(
  hdwgcna_mcp_app = app_version,
  r = R.version.string,
  platform = R.version$platform,
  random_seed = random_seed,
  packages = setNames(lapply(loaded_packages, function(p) as.character(utils::packageVersion(p))), loaded_packages)
)
jsonlite::write_json(software, file.path(plot_dir, "software.json"), auto_unbox = TRUE, pretty = TRUE)
