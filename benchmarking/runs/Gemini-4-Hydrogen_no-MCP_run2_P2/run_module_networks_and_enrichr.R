library(Seurat)
library(hdWGCNA)
library(WGCNA)
library(enrichR)
library(ggplot2)
library(dplyr)

options(future.globals.maxSize = 10 * 1024^3)
set.seed(12345)

base_out <- "/output"
mod_net_dir <- file.path(base_out, "module_networks")
enrich_dir <- file.path(base_out, "enrichment")
enrich_bar_dir <- file.path(enrich_dir, "enrichr_barplots")
enrich_dot_dir <- file.path(enrich_dir, "enrichr_dotplots")
dir.create(mod_net_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(enrich_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(enrich_bar_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(enrich_dot_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load saved Seurat object from module analysis
seurat_obj <- readRDS("/output/seurat_hdwgcna_complete.rds")
wgcna_name <- GetActiveWGCNAName(seurat_obj)
cat("Loaded object. Active WGCNA:", wgcna_name, "\n")

modules <- GetModules(seurat_obj, wgcna_name = wgcna_name)
mods <- levels(modules$module)
non_grey_mods <- mods[mods != "grey"]
cat("Detected non-grey modules (", length(non_grey_mods), "):", paste(non_grey_mods, collapse = ", "), "\n")

# 2. Plot network for each detected module sequentially (10 inner, 15 outer genes; save PDF + PNG)
mod_plot_records <- list()
for (cur_mod in non_grey_mods) {
  cat("\n--- Plotting network for module:", cur_mod, "---\n")
  ModuleNetworkPlot(
    seurat_obj = seurat_obj,
    n_inner = 10,
    n_outer = 15,
    mods = cur_mod,
    outdir = mod_net_dir,
    wgcna_name = wgcna_name
  )
  pdf_path <- file.path(mod_net_dir, paste0(cur_mod, ".pdf"))
  png_prefix <- file.path(mod_net_dir, cur_mod)
  png_path <- file.path(mod_net_dir, paste0(cur_mod, ".png"))
  
  if (!file.exists(pdf_path)) {
    stop(paste0("Expected PDF not created for module ", cur_mod))
  }
  # Convert the exact PDF to PNG at 300 DPI so PDF and PNG are identical
  res <- system2("pdftoppm", args = c("-png", "-r", "300", "-singlefile", pdf_path, png_prefix))
  if (res != 0 || !file.exists(png_path)) {
    stop(paste0("Failed to render PNG for module ", cur_mod))
  }
  cat("Completed PDF and PNG for module:", cur_mod, "\n")
  
  # Record top inner (10) and outer (15) genes for preview summary
  hub_25 <- GetHubGenes(seurat_obj, n_hubs = 25, mods = cur_mod, wgcna_name = wgcna_name)
  mod_plot_records[[cur_mod]] <- data.frame(
    module = cur_mod,
    n_total_genes = sum(modules$module == cur_mod),
    inner_10_genes = paste(head(hub_25$gene_name, 10), collapse = ", "),
    outer_15_genes = paste(tail(hub_25$gene_name, nrow(hub_25) - 10), collapse = ", "),
    pdf_file = pdf_path,
    png_file = png_path,
    stringsAsFactors = FALSE
  )
}

mod_plot_summary <- do.call(rbind, mod_plot_records)
write.csv(mod_plot_summary, file.path(mod_net_dir, "module_network_plots_summary.csv"), row.names = FALSE)
cat("\nAll per-module network plots completed.\n")

# 3. Run functional enrichment for all modules (max_genes = 100)
dbs <- c(
  "GO_Biological_Process_2021",
  "GO_Cellular_Component_2021",
  "GO_Molecular_Function_2021",
  "WikiPathways_2019_Mouse",
  "KEGG_2019_Mouse"
)

cat("\n--- Running Enrichr across all non-grey modules ---\n")
seurat_obj <- RunEnrichr(
  seurat_obj = seurat_obj,
  dbs = dbs,
  max_genes = 100,
  wait = TRUE,
  wait_time = 2,
  wgcna_name = wgcna_name
)

enrich_df <- GetEnrichrTable(seurat_obj, wgcna_name = wgcna_name)
write.csv(enrich_df, file.path(enrich_dir, "enrichr_results_all_modules.csv"), row.names = FALSE)
cat("Enrichr table rows:", nrow(enrich_df), "\n")

# Summarize significant enrichment terms per module and database
enrich_sig_summary <- enrich_df %>%
  dplyr::group_by(module, db) %>%
  dplyr::summarise(
    total_terms = dplyr::n(),
    sig_padj_0.05 = sum(Adjusted.P.value <= 0.05, na.rm = TRUE),
    sig_pval_0.05 = sum(P.value <= 0.05, na.rm = TRUE),
    top_term = Term[which.min(Adjusted.P.value)],
    top_padj = min(Adjusted.P.value, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(enrich_sig_summary, file.path(enrich_dir, "enrichr_summary_by_module_db.csv"), row.names = FALSE)

# 4. Generate EnrichrBarPlot (n_terms = 10) for each module -> PDF and PNG
cat("\n--- Generating EnrichrBarPlot (n_terms = 10) ---\n")
EnrichrBarPlot(
  seurat_obj = seurat_obj,
  outdir = enrich_bar_dir,
  n_terms = 10,
  p_cutoff = 0.05,
  p_adj = TRUE,
  plot_size = c(7, 8),
  logscale = TRUE,
  wgcna_name = wgcna_name
)

# Convert each generated barplot PDF to PNG pages
bar_pdfs <- list.files(enrich_bar_dir, pattern = "\\.pdf$", full.names = TRUE)
for (bp in bar_pdfs) {
  prefix <- sub("\\.pdf$", "", bp)
  system2("pdftoppm", args = c("-png", "-r", "200", bp, prefix))
}

# Also generate EnrichrDotPlot (n_terms = 10) per database (and fallback to p_adj=FALSE if no adj sig terms)
cat("\n--- Generating EnrichrDotPlot (n_terms = 10) per database ---\n")
for (cur_db in dbs) {
  p_dot <- tryCatch({
    EnrichrDotPlot(
      seurat_obj = seurat_obj,
      mods = "all",
      database = cur_db,
      n_terms = 10,
      p_cutoff = 0.05,
      p_adj = TRUE,
      term_size = 8,
      wgcna_name = wgcna_name
    )
  }, error = function(e) {
    message("Error in EnrichrDotPlot (p_adj=TRUE) for ", cur_db, ": ", e$message)
    NULL
  })
  
  if (!is.null(p_dot)) {
    n_unique_terms <- length(unique(p_dot$data$Term))
    plot_h <- max(6, min(28, 2 + n_unique_terms * 0.25))
    ggsave(file.path(enrich_dot_dir, paste0(cur_db, "_dotplot.pdf")), p_dot, width = 10, height = plot_h, limitsize = FALSE)
    ggsave(file.path(enrich_dot_dir, paste0(cur_db, "_dotplot.png")), p_dot, width = 10, height = plot_h, dpi = 300, limitsize = FALSE)
  }
}

# Save final Seurat object
final_rds <- file.path(base_out, "seurat_hdwgcna_final.rds")
saveRDS(seurat_obj, final_rds)
cat("\nSaved final Seurat object to:", final_rds, "\n")
cat("All tasks completed successfully.\n")
