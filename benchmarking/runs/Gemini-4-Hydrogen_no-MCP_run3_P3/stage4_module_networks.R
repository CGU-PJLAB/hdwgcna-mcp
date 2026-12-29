suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(dplyr)
})

set.seed(12345)
setwd("/output")

seurat_obj <- readRDS("/output/seurat_hdwgcna_modules.rds")
wgcna_name <- seurat_obj@misc$active_wgcna

modules <- GetModules(seurat_obj, wgcna_name = wgcna_name)
mods <- levels(modules$module)
mods <- mods[mods != "grey"]
cat("Non-grey modules to plot sequentially:", paste(mods, collapse = ", "), "\n")

outdir <- "/output/ModuleNetworks"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Generate network plot one module at a time (n_inner = 10, n_outer = 15)
for (cur_mod in mods) {
  cat(sprintf("\n[%s] Starting ModuleNetworkPlot for module: %s...\n", Sys.time(), cur_mod))
  set.seed(12345)
  ModuleNetworkPlot(
    seurat_obj = seurat_obj,
    mods = cur_mod,
    n_inner = 10,
    n_outer = 15,
    n_conns = 500,
    outdir = outdir,
    plot_size = c(7, 7),
    edge.alpha = 0.25,
    edge.width = 1,
    vertex.label.cex = 0.9,
    vertex.size = 6,
    wgcna_name = wgcna_name
  )

  pdf_file <- file.path(outdir, paste0(cur_mod, ".pdf"))
  png_prefix <- file.path(outdir, cur_mod)
  png_file <- paste0(png_prefix, ".png")

  if (!file.exists(pdf_file)) {
    stop(paste("Expected PDF was not created:", pdf_file))
  }

  cmd <- sprintf("pdftoppm -png -r 300 -singlefile %s %s", shQuote(pdf_file), shQuote(png_prefix))
  status <- system(cmd)
  if (status != 0 || !file.exists(png_file)) {
    stop(paste("Failed to render PNG from PDF for module:", cur_mod))
  }

  cat(sprintf("[%s] Completed module %s -> PDF (%s) & PNG (%s)\n",
              Sys.time(), cur_mod, pdf_file, png_file))
}

# Export the 25 hub genes (10 inner + 15 outer) per module for reference
hub25 <- GetHubGenes(seurat_obj, n_hubs = 25, wgcna_name = wgcna_name) %>%
  group_by(module) %>%
  mutate(rank = row_number(),
         ring = ifelse(rank <= 10, "inner", "outer")) %>%
  ungroup()
write.csv(hub25, file = file.path(outdir, "module_network_inner10_outer15_genes.csv"), row.names = FALSE)
cat("\nAll module network plots completed.\n")
