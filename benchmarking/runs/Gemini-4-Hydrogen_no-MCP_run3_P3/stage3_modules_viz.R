suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(WGCNA)
  library(UCell)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

options(future.globals.maxSize = Inf)
set.seed(12345)

out_dir <- "/output/modules_and_viz"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
setwd("/output")

cat("Loading Seurat object from /output/seurat_hdwgcna_network.rds...\n")
seurat_obj <- readRDS("/output/seurat_hdwgcna_network.rds")
wgcna_name <- seurat_obj@misc$active_wgcna
cat("Active WGCNA:", wgcna_name, "\n")

net <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
cat("TOM file path:", net$TOMFiles, "exists:", file.exists(net$TOMFiles), "\n")

# 1. Calculate module eigengenes (using Sample to account for sample differences) and gene connectivity for MHb-Neuron cells
cat("\nRunning ModuleEigengenes (group.by.vars = 'Sample')...\n")
seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars = "Sample",
  assay = "RNA",
  wgcna_name = wgcna_name
)

cat("\nRunning ModuleConnectivity (group.by = 'cell_type', group_name = 'MHb-Neuron', harmonized = TRUE)...\n")
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = "cell_type",
  group_name = "MHb-Neuron",
  harmonized = TRUE,
  assay = "RNA",
  layer = "data",
  slot = "data",
  wgcna_name = wgcna_name
)

# Save eigengenes
hMEs <- GetMEs(seurat_obj, harmonized = TRUE, wgcna_name = wgcna_name)
MEs  <- GetMEs(seurat_obj, harmonized = FALSE, wgcna_name = wgcna_name)
write.csv(hMEs, file = file.path(out_dir, "harmonized_module_eigengenes.csv"), row.names = TRUE)
write.csv(MEs,  file = file.path(out_dir, "raw_module_eigengenes.csv"), row.names = TRUE)

# 2. Export module assignments and top 10 hub genes per module
modules <- GetModules(seurat_obj, wgcna_name = wgcna_name)
write.csv(modules, file = file.path(out_dir, "module_assignments_with_kME.csv"), row.names = FALSE)

module_counts <- modules %>%
  group_by(module, color) %>%
  summarise(n_genes = n(), .groups = "drop") %>%
  arrange(desc(n_genes))
write.csv(module_counts, file = file.path(out_dir, "module_gene_counts.csv"), row.names = FALSE)
cat("\n=== Module Gene Counts (after ModuleConnectivity) ===\n")
print(as.data.frame(module_counts))

hub_df <- GetHubGenes(seurat_obj, n_hubs = 10, wgcna_name = wgcna_name)
write.csv(hub_df, file = file.path(out_dir, "top10_hub_genes_per_module.csv"), row.names = FALSE)
cat("\n=== Top 10 Hub Genes per Module ===\n")
print(hub_df)

# Generate kME plots
cat("\nGenerating kME plots...\n")
p_kme <- PlotKMEs(seurat_obj, n_hubs = 10, ncol = 3, wgcna_name = wgcna_name)
ggsave(file.path(out_dir, "kME_plots.png"), p_kme, width = 14, height = 10, dpi = 300)
ggsave(file.path(out_dir, "kME_plots.pdf"), p_kme, width = 14, height = 10)

# Generate module activity plots (hMEs) on neuron_umap
cat("\nGenerating module activity plots (hMEs) on neuron_umap...\n")
plot_list_hme <- ModuleFeaturePlot(
  seurat_obj,
  features = "hMEs",
  reduction = "neuron_umap",
  order_points = TRUE,
  wgcna_name = wgcna_name
)
p_hme <- wrap_plots(plot_list_hme, ncol = 3) +
  plot_annotation(title = "Module Activity (Harmonized Module Eigengenes) on neuron_umap")
ggsave(file.path(out_dir, "module_activity_hMEs_neuron_umap.png"), p_hme, width = 15, height = 13, dpi = 300)
ggsave(file.path(out_dir, "module_activity_hMEs_neuron_umap.pdf"), p_hme, width = 15, height = 13)

# Generate module correlogram
cat("\nGenerating module correlogram...\n")
png(file.path(out_dir, "module_correlogram.png"), width = 8, height = 8, units = "in", res = 300)
ModuleCorrelogram(seurat_obj, features = "hMEs", wgcna_name = wgcna_name)
dev.off()

pdf(file.path(out_dir, "module_correlogram.pdf"), width = 8, height = 8)
ModuleCorrelogram(seurat_obj, features = "hMEs", wgcna_name = wgcna_name)
dev.off()

# 3. Compute UCell module scores from top 25 genes per module and display on neuron_umap
cat("\nComputing UCell module scores (top 25 genes per module)...\n")
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method = "UCell",
  wgcna_name = wgcna_name
)

ucell_scores <- GetModuleScores(seurat_obj, wgcna_name = wgcna_name)
write.csv(ucell_scores, file = file.path(out_dir, "ucell_module_scores_top25.csv"), row.names = TRUE)

plot_list_ucell <- ModuleFeaturePlot(
  seurat_obj,
  features = "scores",
  reduction = "neuron_umap",
  order_points = TRUE,
  ucell = TRUE,
  wgcna_name = wgcna_name
)
p_ucell <- wrap_plots(plot_list_ucell, ncol = 3) +
  plot_annotation(title = "UCell Module Scores (Top 25 Genes) on neuron_umap")
ggsave(file.path(out_dir, "module_ucell_scores_neuron_umap.png"), p_ucell, width = 15, height = 13, dpi = 300)
ggsave(file.path(out_dir, "module_ucell_scores_neuron_umap.pdf"), p_ucell, width = 15, height = 13)

# 4. Hub-gene network plot: 3 hub genes and 5 additional genes per module, 75% of connections
cat("\nGenerating HubGeneNetworkPlot (n_hubs = 3, n_other = 5, edge_prop = 0.75)...\n")
png(file.path(out_dir, "hub_gene_network_plot.png"), width = 11, height = 11, units = "in", res = 300)
set.seed(12345)
HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 3,
  n_other = 5,
  edge_prop = 0.75,
  mods = "all",
  wgcna_name = wgcna_name
)
dev.off()

pdf(file.path(out_dir, "hub_gene_network_plot.pdf"), width = 11, height = 11)
set.seed(12345)
HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 3,
  n_other = 5,
  edge_prop = 0.75,
  mods = "all",
  wgcna_name = wgcna_name
)
dev.off()

# 5. Gene-network UMAP: 10 hub genes per module, show 5% of connections, label 5 hub genes per module
cat("\nRunning RunModuleUMAP (n_hubs = 10)...\n")
seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 10,
  n_neighbors = 15,
  min_dist = 0.1,
  wgcna_name = wgcna_name
)

umap_df <- GetModuleUMAP(seurat_obj, wgcna_name = wgcna_name)
write.csv(umap_df, file = file.path(out_dir, "module_gene_umap_coords.csv"), row.names = FALSE)

cat("\nGenerating ModuleUMAPPlot (edge_prop = 0.05, label_hubs = 5)...\n")
# Note: in hdWGCNA 0.4.12, ModuleUMAPPlot hardcodes vertex.label.cex = 0 in plot(g, ...),
# so we use return_graph = TRUE and plot with visible vertex.label.cex = 0.55 AND also save standard ModuleUMAPPlot if desired.
g_umap <- ModuleUMAPPlot(
  seurat_obj,
  edge.alpha = 0.25,
  sample_edges = TRUE,
  edge_prop = 0.05,
  label_hubs = 5,
  keep_grey_edges = TRUE,
  return_graph = TRUE,
  wgcna_name = wgcna_name
)

plot_module_umap <- function(g, umap_df, edge.alpha = 0.25, vertex.label.cex = 0.55) {
  verts <- igraph::as_data_frame(g, what = "vertices")
  plot(
    g,
    layout = as.matrix(verts[, c("UMAP1", "UMAP2")]),
    edge.color = adjustcolor(igraph::E(g)$color_alpha, alpha.f = edge.alpha),
    vertex.size = igraph::V(g)$kME * 3,
    edge.curved = 0,
    edge.width = 0.5,
    vertex.color = igraph::V(g)$color,
    vertex.label = igraph::V(g)$label,
    vertex.label.dist = 0.8,
    vertex.label.degree = -pi / 4,
    vertex.label.family = "Helvetica",
    vertex.label.font = 3,
    vertex.label.color = igraph::V(g)$fontcolor,
    vertex.label.cex = vertex.label.cex,
    vertex.frame.color = igraph::V(g)$framecolor,
    margin = 0.05
  )
}

png(file.path(out_dir, "module_gene_network_umap.png"), width = 12, height = 12, units = "in", res = 300)
plot_module_umap(g_umap, umap_df, edge.alpha = 0.25, vertex.label.cex = 0.6)
dev.off()

pdf(file.path(out_dir, "module_gene_network_umap.pdf"), width = 12, height = 12)
plot_module_umap(g_umap, umap_df, edge.alpha = 0.25, vertex.label.cex = 0.6)
dev.off()

# Save updated Seurat object
saveRDS(seurat_obj, file = "/output/seurat_hdwgcna_modules.rds")
cat("\nSaved updated Seurat object to /output/seurat_hdwgcna_modules.rds\n")
