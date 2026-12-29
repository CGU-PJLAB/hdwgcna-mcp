suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(enrichR)
  library(ggplot2)
  library(patchwork)
})

set.seed(12345)

rds_in <- "/output/module_analysis/seurat_hdwgcna_completed.rds"
out_dir <- "/output/module_analysis"
net_dir <- file.path(out_dir, "ModuleNetworks_10_15")
enrich_dir <- file.path(out_dir, "enrichr_plots")
dir.create(net_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(enrich_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading Seurat object from:", rds_in, "\n")
seurat_obj <- readRDS(rds_in)

# Ensure TOM file path is valid
tom_path <- "/output/network/TOM/MHb_Neuron_TOM.rda"
if (!file.exists(seurat_obj@misc$MHb_Neuron$wgcna_net$TOMFiles)) {
  seurat_obj@misc$MHb_Neuron$wgcna_net$TOMFiles <- tom_path
}

modules <- GetModules(seurat_obj)
mods <- levels(modules$module)
mods <- mods[mods != "grey"]
cat("Detected non-grey modules (", length(mods), "):", paste(mods, collapse = ", "), "\n")

# ------------------------------------------------------------------------------
# Part 1: Sequential ModuleNetworkPlot (10 inner genes, 15 outer genes) -> PDF & PNG
# ------------------------------------------------------------------------------
cat("\n=== Running sequential ModuleNetworkPlot (n_inner=10, n_outer=15) ===\n")
for (cur_mod in mods) {
  cat(sprintf("[%s] Generating network plot for module: %s...\n", Sys.time(), cur_mod))
  ModuleNetworkPlot(
    seurat_obj,
    n_inner = 10,
    n_outer = 15,
    n_conns = 500,
    mods = cur_mod,
    outdir = net_dir
  )
  pdf_file <- file.path(net_dir, paste0(cur_mod, ".pdf"))
  if (!file.exists(pdf_file)) {
    stop(paste0("Expected PDF not generated for module: ", cur_mod))
  }
  # Convert PDF to PNG cleanly using pdftoppm
  png_prefix <- file.path(net_dir, cur_mod)
  cmd <- sprintf("pdftoppm -png -r 300 -singlefile %s %s", shQuote(pdf_file), shQuote(png_prefix))
  status <- system(cmd)
  png_file <- paste0(png_prefix, ".png")
  if (status != 0 || !file.exists(png_file)) {
    stop(paste0("Failed to convert PDF to PNG for module: ", cur_mod))
  }
  cat(sprintf("[%s] Completed module %s -> %s and %s\n", Sys.time(), cur_mod, pdf_file, png_file))
}

# Also create a combined labeled preview grid image of all 9 module network PNGs if png package is available
if (requireNamespace("png", quietly = TRUE)) {
  cat("Creating combined labeled preview grid of all module networks...\n")
  library(grid)
  plot_grobs <- lapply(mods, function(cur_mod) {
    img <- png::readPNG(file.path(net_dir, paste0(cur_mod, ".png")))
    g <- rasterGrob(img, interpolate = TRUE)
    ggplot() + annotation_custom(g, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
      ggtitle(paste0("Module: ", cur_mod)) +
      theme_void() +
      theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11))
  })
  p_net_grid <- wrap_plots(plot_grobs, ncol = 3) +
    plot_annotation(title = "Module Hub-Gene Networks (10 Inner Hub Genes + 15 Outer Genes per Module)")
  ggsave(file.path(out_dir, "module_networks_10inner_15outer_preview.png"), p_net_grid, width = 15, height = 15, dpi = 300)
}

# ------------------------------------------------------------------------------
# Part 2: Functional Enrichment with Enrichr (max_genes = 100, n_terms = 10)
# ------------------------------------------------------------------------------
dbs <- c(
  "GO_Biological_Process_2021",
  "GO_Cellular_Component_2021",
  "GO_Molecular_Function_2021",
  "WikiPathways_2019_Mouse",
  "KEGG_2019_Mouse"
)

cat("\n=== Running RunEnrichr (max_genes = 100) across 5 databases ===\n")
seurat_obj <- RunEnrichr(
  seurat_obj,
  dbs = dbs,
  max_genes = 100,
  wait = TRUE,
  wait_time = 2
)

enrich_df <- GetEnrichrTable(seurat_obj)
write.csv(enrich_df, file.path(out_dir, "enrichr_results_all_modules.csv"), row.names = FALSE)
cat("Total enrichment rows:", nrow(enrich_df), "\n")
cat("Significant enrichment rows (Adjusted.P.value <= 0.05):", sum(enrich_df$Adjusted.P.value <= 0.05, na.rm = TRUE), "\n")
cat("Significant enrichment rows (P.value <= 0.05):", sum(enrich_df$P.value <= 0.05, na.rm = TRUE), "\n")

# Save per-module enrichment summary count
enrich_summary <- as.data.frame(table(
  module = enrich_df$module[enrich_df$Adjusted.P.value <= 0.05],
  db = enrich_df$db[enrich_df$Adjusted.P.value <= 0.05]
))
write.csv(enrich_summary, file.path(out_dir, "enrichr_significant_term_counts_padj05.csv"), row.names = FALSE)

# Generate EnrichrBarPlot (n_terms = 10) -> PDFs + PNGs
cat("\n=== Generating EnrichrBarPlot (n_terms = 10) ===\n")
EnrichrBarPlot(
  seurat_obj,
  outdir = enrich_dir,
  n_terms = 10,
  p_cutoff = 0.05,
  p_adj = TRUE,
  plot_size = c(7, 15)
)

# Convert each EnrichrBarPlot PDF page(s) to PNGs as well
for (cur_mod in mods) {
  pdf_file <- file.path(enrich_dir, paste0(cur_mod, ".pdf"))
  if (file.exists(pdf_file)) {
    png_prefix <- file.path(enrich_dir, paste0(cur_mod, "_page"))
    system(sprintf("pdftoppm -png -r 200 %s %s", shQuote(pdf_file), shQuote(png_prefix)))
  }
}

# Generate EnrichrDotPlot for each database (n_terms = 10)
cat("\n=== Generating EnrichrDotPlot (n_terms = 10) per database ===\n")
dot_plots <- list()
for (db in dbs) {
  p_dot <- tryCatch({
    EnrichrDotPlot(
      seurat_obj,
      database = db,
      n_terms = 10,
      p_cutoff = 0.05,
      p_adj = TRUE
    )
  }, error = function(e) {
    message("EnrichrDotPlot warning/error for ", db, ": ", e$message)
    NULL
  })
  if (!is.null(p_dot)) {
    dot_plots[[db]] <- p_dot
    ggsave(file.path(enrich_dir, paste0("EnrichrDotPlot_", db, ".png")), p_dot, width = 12, height = 10, dpi = 300)
    ggsave(file.path(enrich_dir, paste0("EnrichrDotPlot_", db, ".pdf")), p_dot, width = 12, height = 10)
  } else {
    # Fallback with unadjusted p_cutoff = 0.05 if no adjusted p <= 0.05 terms
    p_dot_raw <- tryCatch({
      EnrichrDotPlot(
        seurat_obj,
        database = db,
        n_terms = 10,
        p_cutoff = 0.05,
        p_adj = FALSE
      )
    }, error = function(e) NULL)
    if (!is.null(p_dot_raw)) {
      p_dot_raw <- p_dot_raw + labs(subtitle = "Note: plotted using nominal P <= 0.05 (no terms at Adjusted P <= 0.05)")
      ggsave(file.path(enrich_dir, paste0("EnrichrDotPlot_", db, "_nominalP.png")), p_dot_raw, width = 12, height = 10, dpi = 300)
    }
  }
}

# Save final Seurat object
final_rds <- file.path(out_dir, "seurat_hdwgcna_final.rds")
saveRDS(seurat_obj, final_rds)
cat("\nFinal Seurat object saved to:", final_rds, "\n")
