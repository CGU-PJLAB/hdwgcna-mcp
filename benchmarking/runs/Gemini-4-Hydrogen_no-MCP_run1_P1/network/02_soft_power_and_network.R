suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(WGCNA)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

# Enable multithreading for WGCNA if beneficial
enableWGCNAThreads(nThreads = 4)
set.seed(12345)

out_dir <- "/output/network"
tom_dir <- file.path(out_dir, "TOM")
dir.create(tom_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading Seurat object with normalized metacells...\n")
seurat_obj <- readRDS("/output/seurat_obj_metacells.rds")

# SetDatExpr using normalized RNA expression data from metacells
seurat_obj <- SetDatExpr(
  seurat_obj,
  assay = "RNA",
  layer = "data",
  use_metacells = TRUE
)

datExpr <- GetDatExpr(seurat_obj)
cat("datExpr dimensions (metacells x genes):", nrow(datExpr), "x", ncol(datExpr), "\n")

# TestSoftPowers using Pearson correlation and signed network
seurat_obj <- TestSoftPowers(
  seurat_obj,
  powers = c(seq(1, 10, by = 1), seq(12, 30, by = 2)),
  networkType = "signed",
  corFnc = "cor"
)

power_table <- GetPowerTable(seurat_obj)
write.csv(power_table, file.path(out_dir, "soft_power_table.csv"), row.names = FALSE)

# Determine automatically recommended power at R-squared >= 0.8 (matching ConstructNetwork logic: Power > min_power=3, fallback if none)
cand <- power_table %>% filter(SFT.R.sq >= 0.8 & Power > 3)
if (nrow(cand) > 0) {
  rec_power <- min(cand$Power)
} else {
  cand_all <- power_table %>% filter(SFT.R.sq >= 0.8)
  rec_power <- if (nrow(cand_all) > 0) min(cand_all$Power) else NA
}
cat("Automatically recommended soft power (SFT.R.sq >= 0.8):", rec_power, "\n")

# Print full power table
print(power_table)

# Plot soft powers diagnostic plot (highlight selected power = 7)
plot_list <- PlotSoftPowers(seurat_obj, selected_power = 7)
p_soft <- wrap_plots(plot_list, ncol = 2)
ggsave(file.path(out_dir, "soft_power_diagnostic_plot.png"), p_soft, width = 12, height = 10, dpi = 300)
ggsave(file.path(out_dir, "soft_power_diagnostic_plot.pdf"), p_soft, width = 12, height = 10)

# Construct signed co-expression network with signed TOM, Pearson correlation, soft_power = 7, minModuleSize = 50, mergeCutHeight = 0.2
seurat_obj <- ConstructNetwork(
  seurat_obj,
  soft_power = 7,
  tom_outdir = tom_dir,
  tom_name = "MHb_Neuron",
  overwrite_tom = TRUE,
  corType = "pearson",
  networkType = "signed",
  TOMType = "signed",
  minModuleSize = 50,
  mergeCutHeight = 0.2,
  randomSeed = 12345
)

# Save modules table and module size summary
modules_df <- GetModules(seurat_obj)
write.csv(modules_df, file.path(out_dir, "modules_gene_assignments.csv"), row.names = FALSE)

mod_counts <- as.data.frame(table(module = modules_df$module, color = modules_df$color)) %>%
  filter(Freq > 0) %>%
  arrange(desc(Freq))
write.csv(mod_counts, file.path(out_dir, "module_gene_counts.csv"), row.names = FALSE)

cat("\n=== MODULE GENE COUNTS ===\n")
print(mod_counts)

# Save dendrogram (PNG and PDF)
png(file.path(out_dir, "network_dendrogram.png"), width = 3000, height = 1800, res = 300)
PlotDendrogram(seurat_obj, main = "MHb-Neuron hdWGCNA Dendrogram (power = 7)")
dev.off()

pdf(file.path(out_dir, "network_dendrogram.pdf"), width = 10, height = 6)
PlotDendrogram(seurat_obj, main = "MHb-Neuron hdWGCNA Dendrogram (power = 7)")
dev.off()

# Save updated Seurat object with network
saveRDS(seurat_obj, "/output/seurat_obj_network.rds")
cat("\nNetwork construction complete. Saved /output/seurat_obj_network.rds\n")
