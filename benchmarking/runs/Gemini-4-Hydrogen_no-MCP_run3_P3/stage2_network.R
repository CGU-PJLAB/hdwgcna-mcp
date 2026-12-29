suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(WGCNA)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(12345)

out_dir <- "/output/network"
tom_dir <- "/output/network/TOM"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tom_dir, recursive = TRUE, showWarnings = FALSE)

# Ensure relative TOM path works cleanly inside /output/network
setwd("/output/network")

seurat_obj <- readRDS("/output/seurat_hdwgcna_metacells.rds")
wgcna_name <- seurat_obj@misc$active_wgcna
cat("Active WGCNA:", wgcna_name, "\n")

# SetDatExpr on normalized metacell RNA expression data
# All cells in the dataset are MHb-Neuron, so we pass group_name = "MHb-Neuron", group.by = "cell_type"
seurat_obj <- SetDatExpr(
  seurat_obj = seurat_obj,
  group_name = "MHb-Neuron",
  group.by = "cell_type",
  use_metacells = TRUE,
  assay = "RNA",
  layer = "data",
  slot = "data",
  wgcna_name = wgcna_name
)

datExpr <- GetDatExpr(seurat_obj, wgcna_name = wgcna_name)
cat("datExpr dimensions (metacells x genes):", nrow(datExpr), "x", ncol(datExpr), "\n")

# 1. Test soft powers on the normalized RNA expression data
# Test with default hdWGCNA TestSoftPowers (bicor) AND Pearson correlation (cor) since network construction uses Pearson
# First run Pearson (matching ConstructNetwork corType='pearson') and default bicor, save both tables and diagnostic plots
powers_vec <- c(seq(1, 10, by = 1), seq(12, 30, by = 2))

# TestSoftPowers with Pearson correlation (corFnc = "cor")
seurat_pearson <- TestSoftPowers(
  seurat_obj,
  powers = powers_vec,
  networkType = "signed",
  corFnc = "cor",
  wgcna_name = wgcna_name
)
pt_pearson <- GetPowerTable(seurat_pearson, wgcna_name = wgcna_name)
rec_power_pearson <- pt_pearson %>% subset(SFT.R.sq >= 0.8) %>% .$Power %>% min
rec_power_pearson_gt3 <- pt_pearson %>% subset(SFT.R.sq >= 0.8 & Power > 3) %>% .$Power %>% min
cat("\n[Pearson (cor)] Recommended soft power (SFT.R.sq >= 0.8):", rec_power_pearson,
    "| (SFT.R.sq >= 0.8 & Power > 3):", rec_power_pearson_gt3, "\n")
write.csv(pt_pearson, file = file.path(out_dir, "soft_power_table_pearson.csv"), row.names = FALSE)

# Also run TestSoftPowers with default hdWGCNA settings (bicor) for completeness & comparison
seurat_bicor <- TestSoftPowers(
  seurat_obj,
  powers = powers_vec,
  networkType = "signed",
  corFnc = "bicor",
  wgcna_name = wgcna_name
)
pt_bicor <- GetPowerTable(seurat_bicor, wgcna_name = wgcna_name)
rec_power_bicor <- pt_bicor %>% subset(SFT.R.sq >= 0.8) %>% .$Power %>% min
rec_power_bicor_gt3 <- pt_bicor %>% subset(SFT.R.sq >= 0.8 & Power > 3) %>% .$Power %>% min
cat("[Default (bicor)] Recommended soft power (SFT.R.sq >= 0.8):", rec_power_bicor,
    "| (SFT.R.sq >= 0.8 & Power > 3):", rec_power_bicor_gt3, "\n")
write.csv(pt_bicor, file = file.path(out_dir, "soft_power_table_bicor.csv"), row.names = FALSE)

# Keep Pearson power table as primary soft_power_table.csv (and bicor stored separately)
#Wait: check which PlotSoftPowers should be plotted - plot both Pearson and default bicor, plus highlighted power=7
seurat_obj <- seurat_pearson
write.csv(pt_pearson, file = file.path(out_dir, "soft_power_table.csv"), row.names = FALSE)

# Diagnostic plot for Pearson (auto-recommended power highlighted)
plots_pearson_auto <- PlotSoftPowers(seurat_pearson, selected_power = rec_power_pearson)
p_pearson_auto <- wrap_plots(plots_pearson_auto, ncol = 2) +
  plot_annotation(title = paste0("Soft Power Thresholding (Signed, Pearson) - Auto Recommended Power = ", rec_power_pearson, " (R^2 >= 0.8)"))
ggsave(file.path(out_dir, "soft_power_diagnostic_pearson_auto.png"), p_pearson_auto, width = 10, height = 8, dpi = 300)
ggsave(file.path(out_dir, "soft_power_diagnostic_pearson_auto.pdf"), p_pearson_auto, width = 10, height = 8)

# Diagnostic plot for Pearson (selected power = 7 highlighted)
plots_pearson_7 <- PlotSoftPowers(seurat_pearson, selected_power = 7)
p_pearson_7 <- wrap_plots(plots_pearson_7, ncol = 2) +
  plot_annotation(title = "Soft Power Thresholding (Signed, Pearson) - Specified Power = 7")
ggsave(file.path(out_dir, "soft_power_diagnostic_plot.png"), p_pearson_7, width = 10, height = 8, dpi = 300)
ggsave(file.path(out_dir, "soft_power_diagnostic_plot.pdf"), p_pearson_7, width = 10, height = 8)

# Diagnostic plot for default bicor (auto-recommended power highlighted)
plots_bicor_auto <- PlotSoftPowers(seurat_bicor, selected_power = rec_power_bicor)
p_bicor_auto <- wrap_plots(plots_bicor_auto, ncol = 2) +
  plot_annotation(title = paste0("Soft Power Thresholding (Signed, bicor default) - Auto Recommended Power = ", rec_power_bicor, " (R^2 >= 0.8)"))
ggsave(file.path(out_dir, "soft_power_diagnostic_bicor_auto.png"), p_bicor_auto, width = 10, height = 8, dpi = 300)

# 2. Construct signed co-expression network with soft power = 7, signed TOM, Pearson correlation, minModuleSize = 50, mergeCutHeight = 0.2
seurat_obj <- ConstructNetwork(
  seurat_obj,
  soft_power = 7,
  tom_outdir = "TOM",
  tom_name = "MHb_Neuron_WGCNA",
  overwrite_tom = TRUE,
  wgcna_name = wgcna_name,
  corType = "pearson",
  networkType = "signed",
  TOMType = "signed",
  minModuleSize = 50,
  mergeCutHeight = 0.2
)

# Inspect modules and network
modules <- GetModules(seurat_obj, wgcna_name = wgcna_name)
net <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
cat("\nTOM file:", net$TOMFiles, "\n")

module_counts <- modules %>%
  group_by(module, color) %>%
  summarise(n_genes = n(), .groups = "drop") %>%
  arrange(desc(n_genes))

cat("\n=== Module Gene Counts ===\n")
print(as.data.frame(module_counts))
cat("Total genes in network:", nrow(modules), "\n")
cat("Total modules (including grey):", nrow(module_counts), "\n")
cat("Non-grey modules:", sum(module_counts$module != "grey"), "\n")

write.csv(modules, file = file.path(out_dir, "network_modules.csv"), row.names = FALSE)
write.csv(module_counts, file = file.path(out_dir, "module_gene_counts.csv"), row.names = FALSE)
saveRDS(net, file = file.path(out_dir, "wgcna_network_data.rds"))

# 3. Save dendrogram
png(file.path(out_dir, "hdWGCNA_dendrogram.png"), width = 12, height = 6, units = "in", res = 300)
PlotDendrogram(seurat_obj, main = "MHb-Neuron hdWGCNA Dendrogram (Soft Power = 7, Signed TOM, Pearson)")
dev.off()

pdf(file.path(out_dir, "hdWGCNA_dendrogram.pdf"), width = 12, height = 6)
PlotDendrogram(seurat_obj, main = "MHb-Neuron hdWGCNA Dendrogram (Soft Power = 7, Signed TOM, Pearson)")
dev.off()

# Save updated Seurat object for next stages
saveRDS(seurat_obj, file = "/output/seurat_hdwgcna_network.rds")
cat("\nSaved updated Seurat object to /output/seurat_hdwgcna_network.rds\n")
