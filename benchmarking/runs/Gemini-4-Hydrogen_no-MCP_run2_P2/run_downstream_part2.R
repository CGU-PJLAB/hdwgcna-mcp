library(Seurat)
library(hdWGCNA)
library(WGCNA)
library(UCell)
library(ggplot2)
library(patchwork)
library(dplyr)

options(future.globals.maxSize = 10 * 1024^3)
set.seed(12345)
allowWGCNAThreads(nThreads = 4)

out_dir <- "/output/module_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load Seurat object with constructed network
seurat_obj <- readRDS("/output/seurat_hdwgcna_network.rds")
wgcna_name <- GetActiveWGCNAName(seurat_obj)

# Fix TOMFiles path if needed
net <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
if (!file.exists(net$TOMFiles[[1]])) {
  net$TOMFiles <- "/output/network/TOM/MHb_Neuron_TOM.rda"
  seurat_obj <- SetNetworkData(seurat_obj, net, wgcna_name = wgcna_name)
}

# 1. ModuleEigengenes
seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars = "Sample",
  assay = "RNA",
  verbose = FALSE,
  wgcna_name = wgcna_name
)

# 2. ModuleConnectivity
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = "cell_type",
  group_name = "MHb-Neuron",
  harmonized = TRUE,
  assay = "RNA",
  layer = "data",
  wgcna_name = wgcna_name
)

# 3. ModuleExprScore (UCell, top 25 genes)
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method = "UCell",
  wgcna_name = wgcna_name
)

# 4. HubGeneNetworkPlot: 3 hub genes and 5 additional genes per module, 75% of connections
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

# 5. Gene-network UMAP: 10 hub genes per module, 5% of connections, label 5 hub genes per module
seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 10,
  n_neighbors = 15,
  min_dist = 0.1,
  wgcna_name = wgcna_name
)

umap_df <- GetModuleUMAP(seurat_obj, wgcna_name = wgcna_name)
write.csv(umap_df, file.path(out_dir, "module_gene_network_umap_coords.csv"), row.names = FALSE)

# Standard ModuleUMAPPlot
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

# Also generate a labeled version using return_graph = TRUE so hub labels are clearly visible
# (since hdWGCNA 0.4.12 hardcodes vertex.label.cex=0 inside ModuleUMAPPlot's internal plot call)
g_umap <- ModuleUMAPPlot(
  seurat_obj,
  edge.alpha = 0.25,
  sample_edges = TRUE,
  edge_prop = 0.05,
  label_hubs = 5,
  keep_grey_edges = FALSE,
  return_graph = TRUE,
  wgcna_name = wgcna_name
)
umap_coords <- as.matrix(igraph::vertex_attr(g_umap, "UMAP1"))
umap_layout <- cbind(igraph::V(g_umap)$UMAP1, igraph::V(g_umap)$UMAP2)

png(file.path(out_dir, "module_gene_network_umap_labeled.png"), width = 11, height = 11, units = "in", res = 300)
plot(
  g_umap,
  layout = umap_layout,
  edge.color = adjustcolor(igraph::E(g_umap)$color_alpha, alpha.f = 0.25),
  vertex.size = igraph::V(g_umap)$kME * 3,
  edge.curved = 0,
  edge.width = 0.5,
  vertex.color = igraph::V(g_umap)$color,
  vertex.label = igraph::V(g_umap)$label,
  vertex.label.dist = 0.6,
  vertex.label.degree = -pi/4,
  vertex.label.family = "Helvetica",
  vertex.label.font = 3,
  vertex.label.color = igraph::V(g_umap)$fontcolor,
  vertex.label.cex = 0.55,
  vertex.frame.color = igraph::V(g_umap)$framecolor,
  margin = 0.05
)
dev.off()

pdf(file.path(out_dir, "module_gene_network_umap_labeled.pdf"), width = 11, height = 11)
plot(
  g_umap,
  layout = umap_layout,
  edge.color = adjustcolor(igraph::E(g_umap)$color_alpha, alpha.f = 0.25),
  vertex.size = igraph::V(g_umap)$kME * 3,
  edge.curved = 0,
  edge.width = 0.5,
  vertex.color = igraph::V(g_umap)$color,
  vertex.label = igraph::V(g_umap)$label,
  vertex.label.dist = 0.6,
  vertex.label.degree = -pi/4,
  vertex.label.family = "Helvetica",
  vertex.label.font = 3,
  vertex.label.color = igraph::V(g_umap)$fontcolor,
  vertex.label.cex = 0.55,
  vertex.frame.color = igraph::V(g_umap)$framecolor,
  margin = 0.05
)
dev.off()

# Save updated Seurat object
saveRDS(seurat_obj, "/output/seurat_hdwgcna_complete.rds")
cat("\nAll calculations and visualizations completed successfully.\n")
