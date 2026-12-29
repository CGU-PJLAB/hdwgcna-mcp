suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(enrichR)
  library(dplyr)
  library(ggplot2)
})

set.seed(12345)

out_dir <- "/output/network"
rds_in <- file.path(out_dir, "seurat_wgcna_network.rds")
enrich_dir <- file.path(out_dir, "enrichr_plots")
dir.create(enrich_dir, showWarnings = FALSE, recursive = TRUE)

cat("Loading Seurat object from:", rds_in, "\n")
seurat_obj <- readRDS(rds_in)
wgcna_name <- "MHb_Neuron"
seurat_obj <- SetActiveWGCNA(seurat_obj, wgcna_name)

dbs <- c(
  "GO_Biological_Process_2021",
  "GO_Cellular_Component_2021",
  "GO_Molecular_Function_2021",
  "WikiPathways_2019_Mouse",
  "KEGG_2019_Mouse"
)

# Check available Enrichr databases
cat("Checking Enrichr connection & requested databases...\n")
avail_dbs <- enrichR::listEnrichrDbs()
cat("Requested dbs present in Enrichr:", all(dbs %in% avail_dbs$libraryName), "\n")
if (!all(dbs %in% avail_dbs$libraryName)) {
  missing_dbs <- setdiff(dbs, avail_dbs$libraryName)
  stop("Missing Enrichr DBs: ", paste(missing_dbs, collapse = ", "))
}

# RunEnrichr with up to 100 genes per module
cat("Running RunEnrichr (max_genes = 100)...\n")
seurat_obj <- RunEnrichr(
  seurat_obj,
  dbs = dbs,
  max_genes = 100,
  wait = TRUE,
  wait_time = 3,
  wgcna_name = wgcna_name
)

enrichr_df <- GetEnrichrTable(seurat_obj, wgcna_name = wgcna_name)
cat("Total enrichment rows returned:", nrow(enrichr_df), "\n")
write.csv(enrichr_df, file = file.path(out_dir, "enrichr_results_all_modules.csv"), row.names = FALSE)

# Summary of significant terms per module x db
sig_summary <- enrichr_df %>%
  group_by(module, db) %>%
  summarise(
    total_terms = n(),
    sig_adj_p05 = sum(Adjusted.P.value <= 0.05, na.rm = TRUE),
    sig_raw_p05 = sum(P.value <= 0.05, na.rm = TRUE),
    top_term = Term[which.min(Adjusted.P.value)],
    top_adj_p = min(Adjusted.P.value, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(sig_summary, file = file.path(out_dir, "enrichr_summary_by_module_db.csv"), row.names = FALSE)
print(as.data.frame(sig_summary))

# EnrichrBarPlot showing 10 terms per plot (PDF)
cat("\nGenerating EnrichrBarPlot (n_terms = 10)...\n")
EnrichrBarPlot(
  seurat_obj,
  outdir = enrich_dir,
  n_terms = 10,
  p_cutoff = 0.05,
  p_adj = TRUE,
  plot_size = c(7, 10),
  wgcna_name = wgcna_name
)

# Also generate PNG versions of EnrichrBarPlot per module x db, and EnrichrDotPlot per database (n_terms = 10)
modules <- GetModules(seurat_obj, wgcna_name)
mods <- levels(modules$module)
mods <- mods[mods != "grey"]

wrapText <- function(x, len) {
  sapply(x, function(y) paste(strwrap(y, len), collapse = "\n"), USE.NAMES = FALSE)
}

enrich_sig <- subset(enrichr_df, Adjusted.P.value <= 0.05)
for (cur_mod in mods) {
  cur_terms <- subset(enrich_sig, module == cur_mod)
  if (nrow(cur_terms) == 0) {
    cat(sprintf("Note: Module %s has 0 terms with Adjusted.P.value <= 0.05; skipping barplot.\n", cur_mod))
    next
  }
  cur_color <- modules %>% subset(module == cur_mod) %>% .$color %>% unique %>% as.character()
  text_color <- if (cur_color == "black") "grey" else "black"
  cur_terms$wrap <- wrapText(cur_terms$Term, 45)
  plot_list <- list()
  for (cur_db in dbs) {
    plot_df <- subset(cur_terms, db == cur_db) %>%
      slice_max(order_by = Combined.Score, n = 10)
    if (nrow(plot_df) == 0) next
    plot_list[[cur_db]] <- ggplot(plot_df, aes(x = Combined.Score, y = reorder(wrap, Combined.Score))) +
      geom_bar(stat = "identity", position = "identity", color = "white", fill = cur_color) +
      geom_text(aes(label = wrap), x = 5, color = text_color, size = 3.5, hjust = "left") +
      scale_x_continuous(expand = c(0, 0), limits = c(0, NA)) +
      xlab("Enrichment (combined score)") + ylab("") + ggtitle(paste0(cur_mod, " - ", cur_db)) +
      theme_bw() +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.title = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        plot.title = element_text(hjust = 0.5),
        axis.line.y = element_blank()
      )
  }
  if (length(plot_list) > 0) {
    p_comb <- patchwork::wrap_plots(plot_list, ncol = 1)
    ggsave(file.path(enrich_dir, paste0(cur_mod, "_combined.png")), p_comb,
           width = 7.5, height = max(4, 3.5 * length(plot_list)), dpi = 300, limitsize = FALSE)
  }
}

# EnrichrDotPlot for each database (showing up to 10 terms per module across modules)
dotplot_dir <- file.path(enrich_dir, "dotplots")
dir.create(dotplot_dir, showWarnings = FALSE, recursive = TRUE)
for (cur_db in dbs) {
  p_dot <- tryCatch({
    EnrichrDotPlot(
      seurat_obj,
      database = cur_db,
      mods = "all",
      n_terms = 10,
      p_cutoff = 0.05,
      p_adj = TRUE,
      term_size = 8,
      wgcna_name = wgcna_name
    )
  }, error = function(e) {
    cat("DotPlot error for", cur_db, ":", conditionMessage(e), "\n")
    NULL
  })
  if (!is.null(p_dot)) {
    n_terms_plotted <- length(unique(ggplot2::ggplot_build(p_dot)$layout$panel_params[[1]]$y$get_labels()))
    h_val <- max(6, min(24, 2.5 + 0.25 * n_terms_plotted))
    ggsave(file.path(dotplot_dir, paste0("EnrichrDotPlot_", cur_db, ".pdf")), p_dot, width = 10, height = h_val, limitsize = FALSE)
    ggsave(file.path(dotplot_dir, paste0("EnrichrDotPlot_", cur_db, ".png")), p_dot, width = 10, height = h_val, dpi = 300, limitsize = FALSE)
  }
}

# Save final Seurat object
cat("\nSaving final Seurat object to:", rds_in, "\n")
saveRDS(seurat_obj, file = rds_in)
cat("Enrichment analysis complete.\n")
