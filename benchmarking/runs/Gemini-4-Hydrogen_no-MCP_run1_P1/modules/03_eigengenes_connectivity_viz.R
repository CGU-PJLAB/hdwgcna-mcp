options(future.globals.maxSize = 8 * 1024^3)
suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(WGCNA)
  library(UCell)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(igraph)
})

set.seed(12345)

out_dir <- "/output/modules"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading Seurat object with network...\n")
seurat_obj <- readRDS("/output/seurat_obj_network.rds")

# Fix TOMFiles path (ConstructNetwork prefixed getwd() to absolute tom_outdir)
net <- GetNetworkData(seurat_obj)
cat("Original TOMFiles:", net$TOMFiles, "\n")
if (!file.exists(net$TOMFiles)) {
  fixed_tom <- "/output/network/TOM/MHb_Neuron_TOM.rda"
  stopifnot(file.exists(fixed_tom))
  net$TOMFiles <- fixed_tom
  seurat_obj <- SetNetworkData(seurat_obj, net)
  cat("Updated TOMFiles to:", GetNetworkData(seurat_obj)$TOMFiles, "\n")
}

# 1. Calculate module eigengenes accounting for Sample differences
cat("Computing ModuleEigengenes (group.by.vars = 'Sample')...\n")
seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars = "Sample",
  assay = "RNA"
)

# Save MEs and harmonized MEs
MEs <- GetMEs(seurat_obj, harmonized = FALSE)
hMEs <- GetMEs(seurat_obj, harmonized = TRUE)
write.csv(MEs, file.path(out_dir, "module_eigengenes_raw.csv"), row.names = TRUE)
write.csv(hMEs, file.path(out_dir, "module_eigengenes_harmonized.csv"), row.names = TRUE)

# 2. Calculate gene connectivity (kME and intramodular TOM degree) for MHb-Neuron cells
cat("Computing ModuleConnectivity...\n")
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = "cell_type",
  group_name = "MHb-Neuron",
  harmonized = TRUE,
  assay = "RNA",
  layer = "data"
)

# Export module assignments (with kMEs) and degrees
modules_df <- GetModules(seurat_obj)
write.csv(modules_df, file.path(out_dir, "module_assignments_with_kME.csv"), row.names = FALSE)

degrees_df <- GetDegrees(seurat_obj)
write.csv(degrees_df, file.path(out_dir, "module_intramodular_degrees.csv"), row.names = FALSE)

mod_counts <- as.data.frame(table(module = modules_df$module, color = modules_df$color)) %>%
  filter(Freq > 0) %>%
  arrange(desc(Freq))
write.csv(mod_counts, file.path(out_dir, "module_counts_post_connectivity.csv"), row.names = FALSE)
cat("\n=== MODULE COUNTS AFTER ModuleConnectivity ===\n")
print(mod_counts)

# Export top 10 hub genes per module
hub_df <- GetHubGenes(seurat_obj, n_hubs = 10)
write.csv(hub_df, file.path(out_dir, "top10_hub_genes_per_module.csv"), row.names = FALSE)
cat("\n=== TOP 10 HUB GENES PER MODULE ===\n")
print(hub_df)

# 3. Generate kME plots
cat("Generating kME plots...\n")
p_kmes <- PlotKMEs(seurat_obj, n_hubs = 10, ncol = 3)
ggsave(file.path(out_dir, "kME_plots.png"), p_kmes, width = 15, height = 12, dpi = 300)
ggsave(file.path(out_dir, "kME_plots.pdf"), p_kmes, width = 15, height = 12)

# 4. Module activity plots (hMEs) on neuron_umap
cat("Generating module activity plots (hMEs) on neuron_umap...\n")
plot_list_hme <- ModuleFeaturePlot(
  seurat_obj,
  features = "hMEs",
  reduction = "neuron_umap",
  order_points = TRUE
)
p_hme_grid <- wrap_plots(plot_list_hme, ncol = 3)
ggsave(file.path(out_dir, "module_activity_hMEs_neuron_umap.png"), p_hme_grid, width = 15, height = 13, dpi = 300)
ggsave(file.path(out_dir, "module_activity_hMEs_neuron_umap.pdf"), p_hme_grid, width = 15, height = 13)

# 5. Module correlogram
cat("Generating module correlogram...\n")
png(file.path(out_dir, "module_correlogram.png"), width = 2400, height = 2200, res = 300)
ModuleCorrelogram(seurat_obj, features = "hMEs")
dev.off()

pdf(file.path(out_dir, "module_correlogram.pdf"), width = 8, height = 7.5)
ModuleCorrelogram(seurat_obj, features = "hMEs")
dev.off()

# 6. Calculate UCell module scores using top 25 genes per module and display on neuron_umap
cat("Calculating UCell module scores (top 25 genes)...\n")
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method = "UCell"
)

ucell_scores <- GetModuleScores(seurat_obj)
write.csv(ucell_scores, file.path(out_dir, "module_UCell_scores_top25.csv"), row.names = TRUE)

plot_list_ucell <- ModuleFeaturePlot(
  seurat_obj,
  features = "scores",
  reduction = "neuron_umap",
  order_points = TRUE,
  ucell = TRUE
)
p_ucell_grid <- wrap_plots(plot_list_ucell, ncol = 3)
ggsave(file.path(out_dir, "module_UCell_scores_neuron_umap.png"), p_ucell_grid, width = 15, height = 13, dpi = 300)
ggsave(file.path(out_dir, "module_UCell_scores_neuron_umap.pdf"), p_ucell_grid, width = 15, height = 13)

# 7. Hub-gene network plot: 3 hub genes, 5 additional genes per module, 75% of connections
cat("Generating HubGeneNetworkPlot (n_hubs = 3, n_other = 5, edge_prop = 0.75)...\n")
png(file.path(out_dir, "hub_gene_network_plot.png"), width = 3000, height = 3000, res = 300)
set.seed(12345)
HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 3,
  n_other = 5,
  edge_prop = 0.75,
  mods = "all"
)
dev.off()

pdf(file.path(out_dir, "hub_gene_network_plot.pdf"), width = 10, height = 10)
set.seed(12345)
HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 3,
  n_other = 5,
  edge_prop = 0.75,
  mods = "all"
)
dev.off()

# 8. Gene-network UMAP: 10 hub genes per module, display 5% of connections, label 5 hub genes per module
cat("Running RunModuleUMAP (n_hubs = 10)...\n")
set.seed(12345)
seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 10,
  n_neighbors = 15,
  min_dist = 0.1
)

umap_df <- GetModuleUMAP(seurat_obj)
write.csv(umap_df, file.path(out_dir, "module_gene_umap_coords.csv"), row.names = FALSE)

cat("Generating ModuleUMAPPlot (edge_prop = 0.05, label_hubs = 5)...\n")
# Note: hdWGCNA::ModuleUMAPPlot sets vertex.label.cex=0 internally in igraph plot;
# we save standard ModuleUMAPPlot AND also generate a labeled ggplot/igraph version using the same graph so the 5 hub labels are clearly readable!
png(file.path(out_dir, "module_gene_network_umap.png"), width = 3000, height = 3000, res = 300)
set.seed(12345)
ModuleUMAPPlot(
  seurat_obj,
  edge.alpha = 0.25,
  sample_edges = TRUE,
  edge_prop = 0.05,
  label_hubs = 5,
  keep_grey_edges = FALSE
)
dev.off()

pdf(file.path(out_dir, "module_gene_network_umap.pdf"), width = 10, height = 10)
set.seed(12345)
ModuleUMAPPlot(
  seurat_obj,
  edge.alpha = 0.25,
  sample_edges = TRUE,
  edge_prop = 0.05,
  label_hubs = 5,
  keep_grey_edges = FALSE
)
dev.off()

# Also render labeled version from ModuleUMAPPlot(..., return_graph=TRUE) with visible vertex labels
set.seed(12345)
g_umap <- ModuleUMAPPlot(
  seurat_obj,
  edge.alpha = 0.25,
  sample_edges = TRUE,
  edge_prop = 0.05,
  label_hubs = 5,
  keep_grey_edges = FALSE,
  return_graph = TRUE
)
png(file.path(out_dir, "module_gene_network_umap_labeled.png"), width = 3300, height = 3300, res = 300)
par(mar = c(1, 1, 2, 1))
plot(
  g_umap,
  layout = as.matrix(data.frame(UMAP1 = V(g_umap)$UMAP1, UMAP2 = V(g_umap)$UMAP2)),
  edge.color = adjustcolor(E(g_umap)$color_alpha, alpha.f = 0.25),
  vertex.size = V(g_umap)$kME * 3,
  edge.curved = 0,
  edge.width = 0.5,
  vertex.color = V(g_umap)$color,
  vertex.label = V(g_umap)$label,
  vertex.label.dist = 0.5,
  vertex.label.degree = -pi/4,
  vertex.label.family = "Helvetica",
  vertex.label.font = 3,
  vertex.label.color = V(g_umap)$fontcolor,
  vertex.label.cex = 0.55,
  vertex.frame.color = V(g_umap)$framecolor,
  main = "Gene-Network UMAP (10 hubs/mod, 5% edges, 5 labeled hubs/mod)"
)
dev.off()

pdf(file.path(out_dir, "module_gene_network_umap_labeled.pdf"), width = 11, height = 11)
par(mar = c(1, 1, 2, 1))
plot(
  g_umap,
  layout = as.matrix(data.frame(UMAP1 = V(g_umap)$UMAP1, UMAP2 = V(g_umap)$UMAP2)),
  edge.color = adjustcolor(E(g_umap)$color_alpha, alpha.f = 0.25),
  vertex.size = V(g_umap)$kME * 3,
  edge.curved = 0,
  edge.width = 0.5,
  vertex.color = V(g_umap)$color,
  vertex.label = V(g_umap)$label,
  vertex.label.dist = 0.5,
  vertex.label.degree = -pi/4,
  vertex.label.family = "Helvetica",
  vertex.label.font = 3,
  vertex.label.color = V(g_umap)$fontcolor,
  vertex.label.cex = 0.55,
  vertex.frame.color = V(g_umap)$framecolor,
  main = "Gene-Network UMAP (10 hubs/mod, 5% edges, 5 labeled hubs/mod)"
)
dev.off()

# Save updated Seurat object
saveRDS(seurat_obj, "/output/seurat_obj_hdWGCNA_modules.rds")
cat("\nAll module eigengenes, connectivity, UCell scores, and network plots saved.\n")
