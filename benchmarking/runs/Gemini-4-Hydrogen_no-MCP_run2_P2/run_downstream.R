library(Seurat)
library(hdWGCNA)
library(WGCNA)
library(UCell)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(12345)
allowWGCNAThreads(nThreads = 4)

out_dir <- "/output/module_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load Seurat object with constructed network
seurat_obj <- readRDS("/output/seurat_hdwgcna_network.rds")
wgcna_name <- GetActiveWGCNAName(seurat_obj)
cat("Active WGCNA name:", wgcna_name, "\n")

# Fix TOMFiles path if it had "/output//output/..." from ConstructNetwork
net <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
cat("Original TOMFiles:", net$TOMFiles, "\n")
if (!file.exists(net$TOMFiles[[1]])) {
  candidate_tom <- "/output/network/TOM/MHb_Neuron_TOM.rda"
  if (file.exists(candidate_tom)) {
    net$TOMFiles <- candidate_tom
    seurat_obj <- SetNetworkData(seurat_obj, net, wgcna_name = wgcna_name)
    cat("Updated TOMFiles to:", candidate_tom, "\n")
  } else {
    stop("TOM file not found!")
  }
}

# Verify cell_type is MHb-Neuron
cat("Cells in object:", ncol(seurat_obj), "| cell_types:", paste(unique(seurat_obj$cell_type), collapse = ", "), "\n")

# 1. Compute Module Eigengenes (harmonizing across Sample)
seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars = "Sample",
  assay = "RNA",
  verbose = FALSE,
  wgcna_name = wgcna_name
)

# 2. Compute Gene Connectivity (kMEs and intramodular degree) for MHb-Neuron cells
# Using harmonized = TRUE (hMEs) and restricting to cell_type == "MHb-Neuron"
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = "cell_type",
  group_name = "MHb-Neuron",
  harmonized = TRUE,
  assay = "RNA",
  layer = "data",
  wgcna_name = wgcna_name
)

# Export module assignments (with kME values) and module eigengenes / degrees
modules_df <- GetModules(seurat_obj, wgcna_name = wgcna_name)
write.csv(modules_df, file.path(out_dir, "module_assignments_kME.csv"), row.names = FALSE)

mod_counts <- modules_df %>%
  dplyr::group_by(module, color) %>%
  dplyr::summarise(n_genes = dplyr::n(), .groups = "drop")
write.csv(mod_counts, file.path(out_dir, "module_gene_counts_post_kME.csv"), row.names = FALSE)

hMEs <- GetMEs(seurat_obj, harmonized = TRUE, wgcna_name = wgcna_name)
MEs <- GetMEs(seurat_obj, harmonized = FALSE, wgcna_name = wgcna_name)
write.csv(hMEs, file.path(out_dir, "harmonized_module_eigengenes.csv"), row.names = TRUE)
write.csv(MEs, file.path(out_dir, "raw_module_eigengenes.csv"), row.names = TRUE)

degrees_df <- tryCatch(GetDegrees(seurat_obj, wgcna_name = wgcna_name), error = function(e) NULL)
if (!is.null(degrees_df)) {
  write.csv(degrees_df, file.path(out_dir, "module_intramodular_degrees.csv"), row.names = FALSE)
}

# 3. Export the 10 highest-ranked hub genes per module
hub_df <- GetHubGenes(seurat_obj, n_hubs = 10, wgcna_name = wgcna_name)
write.csv(hub_df, file.path(out_dir, "top10_hub_genes_per_module.csv"), row.names = FALSE)
cat("\nTop 10 hub genes exported. Total rows:", nrow(hub_df), "\n")
print(hub_df)

# 4. kME plots (PlotKMEs)
p_kme <- PlotKMEs(seurat_obj, n_hubs = 10, ncol = 3, wgcna_name = wgcna_name)
ggsave(file.path(out_dir, "kME_plots.png"), p_kme, width = 14, height = 10, dpi = 300)
pdf(file.path(out_dir, "kME_plots.pdf"), width = 14, height = 10)
print(p_kme)
dev.off()

# 5. Module activity plots on neuron_umap (hMEs)
p_mod_feat <- ModuleFeaturePlot(
  seurat_obj,
  features = "hMEs",
  reduction = "neuron_umap",
  order_points = TRUE,
  wgcna_name = wgcna_name
)
p_mod_feat_wrap <- wrap_plots(p_mod_feat, ncol = 3) +
  plot_annotation(title = "Module Activity (Harmonized Module Eigengenes) on neuron_umap")
ggsave(file.path(out_dir, "module_activity_hMEs_neuron_umap.png"), p_mod_feat_wrap, width = 13, height = 11, dpi = 300)
pdf(file.path(out_dir, "module_activity_hMEs_neuron_umap.pdf"), width = 13, height = 11)
print(p_mod_feat_wrap)
dev.off()

# 6. Module correlogram
png(file.path(out_dir, "module_correlogram.png"), width = 8, height = 8, units = "in", res = 300)
ModuleCorrelogram(seurat_obj, features = "hMEs", exclude_grey = TRUE, wgcna_name = wgcna_name)
dev.off()

pdf(file.path(out_dir, "module_correlogram.pdf"), width = 8, height = 8)
ModuleCorrelogram(seurat_obj, features = "hMEs", exclude_grey = TRUE, wgcna_name = wgcna_name)
dev.off()

# 7. Compute UCell module scores using top 25 genes per module and plot on neuron_umap
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method = "UCell",
  wgcna_name = wgcna_name
)

ucell_scores <- GetModuleScores(seurat_obj, wgcna_name = wgcna_name)
write.csv(ucell_scores, file.path(out_dir, "ucell_module_scores_top25.csv"), row.names = TRUE)

p_ucell <- ModuleFeaturePlot(
  seurat_obj,
  features = "scores",
  reduction = "neuron_umap",
  ucell = TRUE,
  order_points = TRUE,
  wgcna_name = wgcna_name
)
p_ucell_wrap <- wrap_plots(p_ucell, ncol = 3) +
  plot_annotation(title = "UCell Module Scores (Top 25 Genes) on neuron_umap")
ggsave(file.path(out_dir, "module_ucell_scores_neuron_umap.png"), p_ucell_wrap, width = 13, height = 11, dpi = 300)
pdf(file.path(out_dir, "module_ucell_scores_neuron_umap.pdf"), width = 13, height = 11)
print(p_ucell_wrap)
dev.off()

# 8. Hub-gene network plot: 3 hub genes, 5 additional genes per module, 75% of connections
png(file.path(out_dir, "hub_gene_network_plot.png"), width = 10, height = 10, units = "in", res = 300)
HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 3,
  n_other = 5,
  edge_prop = 0.75,
  mods = "all",
  wgcna_name = wgcna_name
)
dev.off()

pdf(file.path(out_dir, "hub_gene_network_plot.pdf"), width = 10, height = 10)
HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 3,
  n_other = 5,
  edge_prop = 0.75,
  mods = "all",
  wgcna_name = wgcna_name
)
dev.off()

# 9. Gene-network UMAP: 10 hub genes per module, 5% of connections, label 5 hub genes per module
seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 10,
  n_neighbors = 15,
  min_dist = 0.1,
  wgcna_name = wgcna_name
)

umap_df <- GetModuleUMAP(seurat_obj, wgcna_name = wgcna_name)
write.csv(umap_df, file.path(out_dir, "module_gene_network_umap_coords.csv"), row.names = FALSE)

png(file.path(out_dir, "module_gene_network_umap.png"), width = 10, height = 10, units = "in", res = 300)
ModuleUMAPPlot(
  seurat_obj,
  edge.alpha = 0.25,
  sample_edges = TRUE,
  edge_prop = 0.05,
  label_hubs = 5,
  keep_grey_edges = FALSE,
  wgcna_name = wgcna_name
)
dev.off()

pdf(file.path(out_dir, "module_gene_network_umap.pdf"), width = 10, height = 10)
ModuleUMAPPlot(
  seurat_obj,
  edge.alpha = 0.25,
  sample_edges = TRUE,
  edge_prop = 0.05,
  label_hubs = 5,
  keep_grey_edges = FALSE,
  wgcna_name = wgcna_name
)
dev.off()

# Save updated Seurat object
saveRDS(seurat_obj, "/output/seurat_hdwgcna_complete.rds")
cat("\nModule eigengene, connectivity, and visualization stage completed successfully.\n")
