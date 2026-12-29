suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(WGCNA)
  library(igraph)
})

set.seed(12345)

out_dir <- "/output/module_networks"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading Seurat object from /output/seurat_obj_hdWGCNA_modules.rds...\n")
seurat_obj <- readRDS("/output/seurat_obj_hdWGCNA_modules.rds")

# Verify TOMFiles path
net <- GetNetworkData(seurat_obj)
if (!file.exists(net$TOMFiles)) {
  fixed_tom <- "/output/network/TOM/MHb_Neuron_TOM.rda"
  stopifnot(file.exists(fixed_tom))
  net$TOMFiles <- fixed_tom
  seurat_obj <- SetNetworkData(seurat_obj, net)
}

modules_df <- GetModules(seurat_obj)
mods <- levels(modules_df$module)
mods <- mods[mods != "grey"]

cat("Detected non-grey modules (", length(mods), "): ", paste(mods, collapse = ", "), "\n", sep = "")

for (cur_mod in mods) {
  cat(sprintf("\n[%s] Starting ModuleNetworkPlot for module '%s' (n_inner=10, n_outer=15)...\n",
              format(Sys.time(), "%H:%M:%S"), cur_mod))
  set.seed(12345)
  ModuleNetworkPlot(
    seurat_obj,
    n_inner = 10,
    n_outer = 15,
    mods = cur_mod,
    outdir = out_dir
  )
  pdf_path <- file.path(out_dir, paste0(cur_mod, ".pdf"))
  png_prefix <- file.path(out_dir, cur_mod)
  png_path <- paste0(png_prefix, ".png")
  stopifnot(file.exists(pdf_path))

  # Convert PDF to PNG synchronously and wait for completion
  status <- system2("pdftoppm", args = c("-png", "-r", "300", "-singlefile", pdf_path, png_prefix))
  stopifnot(status == 0, file.exists(png_path))

  cat(sprintf("[%s] Finished module '%s': %s (%d bytes), %s (%d bytes)\n",
              format(Sys.time(), "%H:%M:%S"), cur_mod,
              pdf_path, file.info(pdf_path)$size,
              png_path, file.info(png_path)$size))
}

cat("\nAll per-module network plots completed sequentially.\n")
