library(Seurat)
library(hdWGCNA)
library(WGCNA)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(12345)
allowWGCNAThreads(nThreads = 4)

out_dir <- "/output/network"
tom_dir <- file.path(out_dir, "TOM")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tom_dir, recursive = TRUE, showWarnings = FALSE)

# Load completed metacell Seurat object
seurat_obj <- readRDS("/output/seurat_hdwgcna_metacells.rds")
wgcna_name <- GetActiveWGCNAName(seurat_obj)
cat("Active WGCNA name:", wgcna_name, "\n")

mc_obj <- GetMetacellObject(seurat_obj, wgcna_name = wgcna_name)
all_annotations <- sort(unique(as.character(mc_obj$annotation)))
cat("Metacell annotations present:", paste(all_annotations, collapse = ", "), "\n")
cat("Total metacells:", ncol(mc_obj), "\n")

# 1. SetDatExpr using normalized RNA expression data (layer = "data") across all MHb-Neuron metacells
seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name = all_annotations,
  group.by = "annotation",
  assay = "RNA",
  layer = "data",
  use_metacells = TRUE,
  wgcna_name = wgcna_name
)

datExpr <- GetDatExpr(seurat_obj, wgcna_name = wgcna_name)
cat("datExpr dimensions (metacells x genes):", nrow(datExpr), "x", ncol(datExpr), "\n")

# 2. Test soft powers (using Pearson correlation to match signed co-expression network construction)
seurat_obj <- TestSoftPowers(
  seurat_obj,
  networkType = "signed",
  corFnc = "cor",
  wgcna_name = wgcna_name
)

power_table <- GetPowerTable(seurat_obj, wgcna_name = wgcna_name)
write.csv(power_table, file.path(out_dir, "soft_power_table.csv"), row.names = FALSE)

# Identify automatically recommended power with R^2 >= 0.8
rec_power_all <- min(power_table$Power[power_table$SFT.R.sq >= 0.8])
rec_power_gt3 <- min(power_table$Power[power_table$SFT.R.sq >= 0.8 & power_table$Power > 3])

cat("\nAutomatically recommended power (lowest Power with SFT.R.sq >= 0.8):", rec_power_all, "\n")
cat("Automatically recommended power (hdWGCNA ConstructNetwork rule: SFT.R.sq >= 0.8 & Power > 3):", rec_power_gt3, "\n")

# Plot soft power diagnostics (highlighting specified power = 7 and auto-recommended power = 4)
p_soft_rec <- PlotSoftPowers(seurat_obj, selected_power = rec_power_gt3, wgcna_name = wgcna_name)
p_soft_7 <- PlotSoftPowers(seurat_obj, selected_power = 7, wgcna_name = wgcna_name)

combined_soft_7 <- wrap_plots(p_soft_7, ncol = 2) +
  plot_annotation(title = paste0("Soft Power Thresholding (Selected Power = 7; Auto-recommended >= 0.8 = ", rec_power_all, ")"))

combined_soft_rec <- wrap_plots(p_soft_rec, ncol = 2) +
  plot_annotation(title = paste0("Soft Power Thresholding (Auto-recommended Power = ", rec_power_gt3, ")"))

ggsave(file.path(out_dir, "soft_power_plot.png"), combined_soft_7, width = 10, height = 8, dpi = 300)
ggsave(file.path(out_dir, "soft_power_plot_recommended.png"), combined_soft_rec, width = 10, height = 8, dpi = 300)

pdf(file.path(out_dir, "soft_power_plot.pdf"), width = 10, height = 8)
print(combined_soft_7)
print(combined_soft_rec)
dev.off()

# 3. Construct signed co-expression network with soft_power = 7, Pearson correlation, signed TOM, minModuleSize = 50, mergeCutHeight = 0.2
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
  wgcna_name = wgcna_name
)

# Extract and save network data and module assignments
net <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
modules <- GetModules(seurat_obj, wgcna_name = wgcna_name)

saveRDS(net, file.path(out_dir, "wgcna_network_data.rds"))
write.csv(modules, file.path(out_dir, "modules_gene_assignments.csv"), row.names = FALSE)

mod_counts <- modules %>%
  dplyr::group_by(module, color) %>%
  dplyr::summarise(n_genes = dplyr::n(), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(n_genes))
write.csv(mod_counts, file.path(out_dir, "module_gene_counts.csv"), row.names = FALSE)

cat("\nModule gene counts:\n")
print(as.data.frame(mod_counts), row.names = FALSE)

# 4. Save Dendrogram
png(file.path(out_dir, "hdWGCNA_dendrogram.png"), width = 10, height = 6, units = "in", res = 300)
PlotDendrogram(seurat_obj, main = "MHb-Neuron hdWGCNA Dendrogram (soft power = 7)", wgcna_name = wgcna_name)
dev.off()

pdf(file.path(out_dir, "hdWGCNA_dendrogram.pdf"), width = 10, height = 6)
PlotDendrogram(seurat_obj, main = "MHb-Neuron hdWGCNA Dendrogram (soft power = 7)", wgcna_name = wgcna_name)
dev.off()

# Save Seurat object for next stage
saveRDS(seurat_obj, "/output/seurat_hdwgcna_network.rds")

cat("\nNetwork construction stage completed successfully.\n")
