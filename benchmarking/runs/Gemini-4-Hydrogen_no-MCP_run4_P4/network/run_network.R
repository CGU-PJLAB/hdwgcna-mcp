suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(WGCNA)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(12345)
enableWGCNAThreads(nThreads = 4)

rds_in <- "/output/metacells/seurat_metacells_normalized.rds"
out_dir <- "/output/network"
tom_dir <- file.path(out_dir, "TOM")
dir.create(tom_dir, showWarnings = FALSE, recursive = TRUE)

cat("Loading Seurat object from metacell stage...\n")
seurat_obj <- readRDS(rds_in)
wgcna_name <- "MHb_Neuron"
seurat_obj <- SetActiveWGCNA(seurat_obj, wgcna_name)

# Verify metacell object & normalized RNA expression data
mc_obj <- GetMetacellObject(seurat_obj, wgcna_name = wgcna_name)
cat("Metacell object dimensions:", nrow(mc_obj), "genes x", ncol(mc_obj), "metacells\n")
cat("Metacell cell_type values:", paste(unique(mc_obj$cell_type), collapse = ", "), "\n")
cat("WGCNA genes before SetDatExpr:", length(GetWGCNAGenes(seurat_obj, wgcna_name = wgcna_name)), "\n")

# SetDatExpr on normalized RNA expression data (layer = 'data') using metacells for MHb-Neuron
seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name = "MHb-Neuron",
  group.by = "cell_type",
  use_metacells = TRUE,
  assay = "RNA",
  layer = "data",
  wgcna_name = wgcna_name
)

datExpr <- GetDatExpr(seurat_obj, wgcna_name = wgcna_name)
cat("datExpr dimensions (metacells x genes):", nrow(datExpr), "x", ncol(datExpr), "\n")
cat("WGCNA genes retained after goodGenes check:", length(GetWGCNAGenes(seurat_obj, wgcna_name = wgcna_name)), "\n")

# TestSoftPowers for signed network using Pearson correlation (corFnc = "cor")
seurat_obj <- TestSoftPowers(
  seurat_obj,
  networkType = "signed",
  corFnc = "cor",
  wgcna_name = wgcna_name
)

power_table <- GetPowerTable(seurat_obj, wgcna_name = wgcna_name)
write.csv(power_table, file = file.path(out_dir, "soft_power_table.csv"), row.names = FALSE)

# Determine automatically recommended power at SFT.R.sq >= 0.8 (matching hdWGCNA's ConstructNetwork/PlotSoftPowers convention)
rec_candidates_all <- power_table %>% filter(SFT.R.sq >= 0.8)
rec_power_all <- if (nrow(rec_candidates_all) > 0) min(rec_candidates_all$Power) else NA
rec_candidates_gt3 <- power_table %>% filter(SFT.R.sq >= 0.8 & Power > 3)
rec_power_gt3 <- if (nrow(rec_candidates_gt3) > 0) min(rec_candidates_gt3$Power) else NA

cat("\n--- Soft Power Table ---\n")
print(power_table)
cat("\nAutomatically recommended soft power (SFT.R.sq >= 0.8):", rec_power_all, "\n")
cat("Automatically recommended soft power (SFT.R.sq >= 0.8 & Power > 3, ConstructNetwork default):", rec_power_gt3, "\n")

# Plot soft powers diagnostic plot (highlight recommended power and also save with user's specified power 7)
plot_list_rec <- PlotSoftPowers(seurat_obj, selected_power = rec_power_all, wgcna_name = wgcna_name)
p_soft_rec <- wrap_plots(plot_list_rec, ncol = 2) +
  plot_annotation(title = sprintf("Soft-Power Diagnostic Plot (Recommended Power = %s at R^2 >= 0.8; Selected Power = 7)", rec_power_all))
ggsave(file.path(out_dir, "soft_power_diagnostics_recommended.pdf"), p_soft_rec, width = 11, height = 8.5)
ggsave(file.path(out_dir, "soft_power_diagnostics_recommended.png"), p_soft_rec, width = 11, height = 8.5, dpi = 300)

plot_list_7 <- PlotSoftPowers(seurat_obj, selected_power = 7, wgcna_name = wgcna_name)
p_soft_7 <- wrap_plots(plot_list_7, ncol = 2) +
  plot_annotation(title = sprintf("Soft-Power Diagnostic Plot (Selected Power = 7; Auto-Recommended = %s at R^2 >= 0.8)", rec_power_all))
ggsave(file.path(out_dir, "soft_power_diagnostics.pdf"), p_soft_7, width = 11, height = 8.5)
ggsave(file.path(out_dir, "soft_power_diagnostics.png"), p_soft_7, width = 11, height = 8.5, dpi = 300)

# Save soft power summary JSON/text
summary_txt <- file.path(out_dir, "soft_power_summary.txt")
sink(summary_txt)
cat("Soft-Power Testing Summary\n")
cat("Network type: signed\n")
cat("Correlation function: cor (Pearson)\n")
cat("datExpr dimensions:", nrow(datExpr), "metacells x", ncol(datExpr), "genes\n")
cat("Recommended soft power (lowest Power with SFT.R.sq >= 0.8):", rec_power_all, "\n")
cat("Recommended soft power (lowest Power > 3 with SFT.R.sq >= 0.8):", rec_power_gt3, "\n")
cat("User-specified soft power used for network construction: 7\n")
row7 <- power_table[power_table$Power == 7, ]
cat("Metrics at Power = 7:\n")
print(row7)
if (!is.na(rec_power_all)) {
  cat("Metrics at Recommended Power =", rec_power_all, ":\n")
  print(power_table[power_table$Power == rec_power_all, ])
}
sink()

# Construct signed co-expression network using Pearson correlation, signed TOM, soft_power = 7,
# minModuleSize = 50, mergeCutHeight = 0.2
cat("\nConstructing network with soft_power = 7, corType = 'pearson', networkType = 'signed', TOMType = 'signed', minModuleSize = 50, mergeCutHeight = 0.2...\n")
seurat_obj <- ConstructNetwork(
  seurat_obj,
  soft_power = 7,
  tom_outdir = tom_dir,
  tom_name = "MHb_Neuron_power7",
  overwrite_tom = TRUE,
  wgcna_name = wgcna_name,
  corType = "pearson",
  networkType = "signed",
  TOMType = "signed",
  minModuleSize = 50,
  mergeCutHeight = 0.2
)

# Save modules table & counts
modules_df <- GetModules(seurat_obj, wgcna_name = wgcna_name)
write.csv(modules_df, file = file.path(out_dir, "gene_modules.csv"), row.names = FALSE)

mod_counts <- modules_df %>%
  group_by(module, color) %>%
  summarise(n_genes = n(), .groups = "drop") %>%
  arrange(desc(n_genes))
write.csv(mod_counts, file = file.path(out_dir, "module_gene_counts.csv"), row.names = FALSE)

cat("\n--- Module Gene Counts ---\n")
print(as.data.frame(mod_counts))

# Plot dendrogram
pdf(file.path(out_dir, "hdWGCNA_dendrogram.pdf"), width = 12, height = 6)
PlotDendrogram(
  seurat_obj,
  wgcna_name = wgcna_name,
  main = "MHb-Neuron hdWGCNA Dendrogram (Soft Power = 7, Signed Pearson, minModuleSize = 50, mergeCutHeight = 0.2)"
)
dev.off()

png(file.path(out_dir, "hdWGCNA_dendrogram.png"), width = 12, height = 6, units = "in", res = 300)
PlotDendrogram(
  seurat_obj,
  wgcna_name = wgcna_name,
  main = "MHb-Neuron hdWGCNA Dendrogram (Soft Power = 7, Signed Pearson, minModuleSize = 50, mergeCutHeight = 0.2)"
)
dev.off()

# Save network object separately and full Seurat object
net_data <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
saveRDS(net_data, file = file.path(out_dir, "wgcna_network_data.rds"))
saveRDS(seurat_obj, file = file.path(out_dir, "seurat_wgcna_network.rds"))

cat("\nNetwork construction complete. Files saved in:", out_dir, "\n")
