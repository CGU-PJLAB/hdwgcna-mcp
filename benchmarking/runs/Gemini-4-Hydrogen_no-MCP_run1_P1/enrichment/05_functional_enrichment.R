suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(enrichR)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

set.seed(12345)

out_dir <- "/output/enrichment"
bar_dir <- file.path(out_dir, "enrichr_barplots")
dot_dir <- file.path(out_dir, "enrichr_dotplots")
dir.create(bar_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(dot_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading Seurat object from /output/seurat_obj_hdWGCNA_modules.rds...\n")
seurat_obj <- readRDS("/output/seurat_obj_hdWGCNA_modules.rds")

dbs <- c(
  "GO_Biological_Process_2021",
  "GO_Cellular_Component_2021",
  "GO_Molecular_Function_2021",
  "WikiPathways_2019_Mouse",
  "KEGG_2019_Mouse"
)

cat("Running RunEnrichr with max_genes = 100...\n")
seurat_obj <- RunEnrichr(
  seurat_obj,
  dbs = dbs,
  max_genes = 100,
  wait = TRUE,
  wait_time = 2
)

enrich_df <- GetEnrichrTable(seurat_obj)
cat("Total enrichment rows returned:", nrow(enrich_df), "\n")
write.csv(enrich_df, file.path(out_dir, "enrichr_results_all.csv"), row.names = FALSE)

# Summary of significant terms per module and database (Adjusted.P.value <= 0.05)
sig_summary <- enrich_df %>%
  mutate(sig_adj = Adjusted.P.value <= 0.05, sig_raw = P.value <= 0.05) %>%
  group_by(module, db) %>%
  summarise(
    total_terms = n(),
    n_sig_adj05 = sum(sig_adj, na.rm = TRUE),
    n_sig_raw05 = sum(sig_raw, na.rm = TRUE),
    top_term = Term[which.max(Combined.Score)],
    top_adj_p = Adjusted.P.value[which.max(Combined.Score)],
    .groups = "drop"
  )
write.csv(sig_summary, file.path(out_dir, "enrichr_significance_summary.csv"), row.names = FALSE)
cat("\n=== ENRICHMENT SIGNIFICANCE SUMMARY ===\n")
print(as.data.frame(sig_summary))

# Generate EnrichrBarPlot (n_terms = 10)
cat("\nGenerating EnrichrBarPlot (n_terms = 10)...\n")
EnrichrBarPlot(
  seurat_obj,
  outdir = bar_dir,
  n_terms = 10,
  p_cutoff = 0.05,
  p_adj = TRUE,
  plot_size = c(8, 10)
)

# Convert any generated barplot PDFs to PNGs (all pages)
bar_pdfs <- list.files(bar_dir, pattern = "\\.pdf$", full.names = TRUE)
for (pdf_f in bar_pdfs) {
  base_prefix <- sub("\\.pdf$", "", pdf_f)
  system2("pdftoppm", args = c("-png", "-r", "200", pdf_f, base_prefix))
}

# Generate EnrichrDotPlot (n_terms = 10) for each database
cat("\nGenerating EnrichrDotPlot (n_terms = 10) per database...\n")
dot_plots <- list()
for (cur_db in dbs) {
  p_dot <- tryCatch({
    EnrichrDotPlot(
      seurat_obj,
      database = cur_db,
      n_terms = 10,
      p_cutoff = 0.05,
      p_adj = TRUE
    )
  }, error = function(e) {
    message("Error in EnrichrDotPlot for ", cur_db, ": ", e$message)
    NULL
  })
  if (!is.null(p_dot)) {
    dot_plots[[cur_db]] <- p_dot
    n_y <- length(unique(p_dot$data$Term))
    h <- max(6, min(22, 2 + n_y * 0.35))
    ggsave(file.path(dot_dir, paste0(cur_db, "_dotplot.png")), p_dot, width = 10, height = h, dpi = 300)
    ggsave(file.path(dot_dir, paste0(cur_db, "_dotplot.pdf")), p_dot, width = 10, height = h)
    cat("Saved dotplot for", cur_db, "(", n_y, "terms )\n")
  } else {
    cat("No significant terms for dotplot in", cur_db, "\n")
  }
}

# Save final Seurat object
saveRDS(seurat_obj, "/output/seurat_obj_final.rds")
cat("\nSaved final Seurat object to /output/seurat_obj_final.rds\n")
