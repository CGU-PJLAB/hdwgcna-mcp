suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(enrichR)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(12345)
setwd("/output")

seurat_obj <- readRDS("/output/seurat_hdwgcna_modules.rds")
wgcna_name <- seurat_obj@misc$active_wgcna

dbs <- c(
  "GO_Biological_Process_2021",
  "GO_Cellular_Component_2021",
  "GO_Molecular_Function_2021",
  "WikiPathways_2019_Mouse",
  "KEGG_2019_Mouse"
)

cat("Running RunEnrichr with max_genes = 100 across 5 databases...\n")
seurat_obj <- RunEnrichr(
  seurat_obj = seurat_obj,
  dbs = dbs,
  max_genes = 100,
  wait = TRUE,
  wait_time = 2,
  wgcna_name = wgcna_name
)

enrich_df <- GetEnrichrTable(seurat_obj, wgcna_name = wgcna_name)
cat("Total enrichment rows:", nrow(enrich_df), "\n")
write.csv(enrich_df, file = "/output/enrichment/enrichr_all_modules_table.csv", row.names = FALSE)

# Summary of significant terms per module & database (Adjusted.P.value <= 0.05 and P.value <= 0.05)
sig_summary <- enrich_df %>%
  group_by(module, db) %>%
  summarise(
    total_terms = n(),
    n_padj_0.05 = sum(Adjusted.P.value <= 0.05, na.rm = TRUE),
    n_pval_0.05 = sum(P.value <= 0.05, na.rm = TRUE),
    top_term = Term[which.min(P.value)],
    top_padj = min(Adjusted.P.value, na.rm = TRUE),
    top_pval = min(P.value, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(sig_summary, file = "/output/enrichment/enrichr_significance_summary.csv", row.names = FALSE)
cat("\n=== Enrichment Significance Summary ===\n")
print(as.data.frame(sig_summary))

# Generate EnrichrBarPlot (10 terms per plot)
cat("\nGenerating EnrichrBarPlot (n_terms = 10, p_adj = TRUE, p_cutoff = 0.05)...\n")
EnrichrBarPlot(
  seurat_obj = seurat_obj,
  outdir = "/output/enrichment/barplots",
  n_terms = 10,
  p_cutoff = 0.05,
  p_adj = TRUE,
  plot_size = c(7, 8),
  logscale = TRUE,
  wgcna_name = wgcna_name
)

# Convert each barplot PDF page to PNG as well
barplot_pdfs <- list.files("/output/enrichment/barplots", pattern = "\\.pdf$", full.names = TRUE)
for (pdf_path in barplot_pdfs) {
  mod_base <- sub("\\.pdf$", "", pdf_path)
  system(sprintf("pdftoppm -png -r 200 %s %s", shQuote(pdf_path), shQuote(mod_base)))
}

# Generate EnrichrDotPlot for each database (10 terms per module)
cat("\nGenerating EnrichrDotPlot per database (n_terms = 10)...\n")
dotplot_list <- list()
for (cur_db in dbs) {
  p_dot <- tryCatch({
    EnrichrDotPlot(
      seurat_obj = seurat_obj,
      database = cur_db,
      mods = "all",
      n_terms = 10,
      p_cutoff = 0.05,
      p_adj = TRUE,
      term_size = 9,
      wgcna_name = wgcna_name
    )
  }, error = function(e) {
    message("Error with p_adj=TRUE for ", cur_db, ": ", e$message)
    NULL
  })

  if (!is.null(p_dot)) {
    dotplot_list[[cur_db]] <- p_dot
    n_terms_plotted <- length(unique(p_dot$data$Term))
    h <- max(6, min(22, 2 + n_terms_plotted * 0.28))
    ggsave(file.path("/output/enrichment/dotplots", paste0(cur_db, "_dotplot.png")),
           p_dot, width = 10, height = h, dpi = 300)
    ggsave(file.path("/output/enrichment/dotplots", paste0(cur_db, "_dotplot.pdf")),
           p_dot, width = 10, height = h)
  }
}

# Also save a combined multi-panel dotplot PNG/PDF if multiple exist
if (length(dotplot_list) > 0) {
  p_comb <- wrap_plots(dotplot_list, ncol = 1)
  ggsave("/output/enrichment/enrichr_dotplots_all_dbs.png", p_comb, width = 11, height = 6 * length(dotplot_list), dpi = 250, limitsize = FALSE)
  ggsave("/output/enrichment/enrichr_dotplots_all_dbs.pdf", p_comb, width = 11, height = 6 * length(dotplot_list), limitsize = FALSE)
}

# Save final Seurat object
saveRDS(seurat_obj, file = "/output/seurat_hdwgcna_final.rds")
cat("\nSaved final Seurat object to /output/seurat_hdwgcna_final.rds\n")
