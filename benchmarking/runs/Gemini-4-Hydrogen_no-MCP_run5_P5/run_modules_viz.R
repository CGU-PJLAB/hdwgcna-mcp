suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(WGCNA)
  library(UCell)
  library(ggplot2)
  library(patchwork)
  library(igraph)
})

options(future.globals.maxSize = 8 * 1024^3)
allowWGCNAThreads()
set.seed(12345)

rds_in <- "/output/network/seurat_wgcna_network.rds"
out_dir <- "/output/module_analysis"
net_plots_dir <- file.path(out_dir, "ModuleNetworks")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(net_plots_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading Seurat object with WGCNA network...\n")
seurat_obj <- readRDS(rds_in)

# Fix TOMFiles path if needed
tom_path <- "/output/network/TOM/MHb_Neuron_TOM.rda"
if (!file.exists(seurat_obj@misc$MHb_Neuron$wgcna_net$TOMFiles)) {
  seurat_obj@misc$MHb_Neuron$wgcna_net$TOMFiles <- tom_path
}
cat("Verified TOM file exists:", file.exists(GetNetworkData(seurat_obj)$TOMFiles), "\n")

if (!any(grepl("ScaleData", names(seurat_obj@commands)))) {
  cat("Running ScaleData...\n")
  seurat_obj <- ScaleData(seurat_obj, features = VariableFeatures(seurat_obj))
}

# 1. Compute harmonized module eigengenes accounting for Sample differences
cat("Computing ModuleEigengenes with group.by.vars = 'Sample'...\n")
seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars = "Sample"
)

# 2. Compute module connectivity (kME) on MHb-Neuron cells
cat("Computing ModuleConnectivity for cell_type == 'MHb-Neuron'...\n")
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = "cell_type",
  group_name = "MHb-Neuron",
  harmonized = TRUE
)

# Export module assignments (with kMEs) and top 10 hub genes
modules <- GetModules(seurat_obj)
write.csv(modules, file.path(out_dir, "module_assignments_kME.csv"), row.names = FALSE)

hub_df <- GetHubGenes(seurat_obj, n_hubs = 10)
write.csv(hub_df, file.path(out_dir, "top10_hub_genes.csv"), row.names = FALSE)

# Export hMEs and MEs matrices
hMEs <- GetMEs(seurat_obj, harmonized = TRUE)
MEs <- GetMEs(seurat_obj, harmonized = FALSE)
write.csv(hMEs, file.path(out_dir, "harmonized_module_eigengenes.csv"), row.names = TRUE)
write.csv(MEs, file.path(out_dir, "module_eigengenes.csv"), row.names = TRUE)

cat("Module counts after ModuleConnectivity (reassignment):\n")
print(table(modules$module))

# 3. Plot kMEs
cat("Plotting kMEs...\n")
p_kme <- PlotKMEs(seurat_obj, ncol = 3, n_hubs = 10)
ggsave(file.path(out_dir, "kME_plot.png"), p_kme, width = 14, height = 10, dpi = 300)

# 4. Plot module activity (hMEs) on neuron_umap
cat("Plotting module activity (hMEs) on neuron_umap...\n")
plot_list_hme <- ModuleFeaturePlot(
  seurat_obj,
  features = "hMEs",
  reduction = "neuron_umap",
  order_points = TRUE
)
p_hme_grid <- wrap_plots(plot_list_hme, ncol = 3) +
  plot_annotation(title = "Module Activity (Harmonized Module Eigengenes) on neuron_umap")
ggsave(file.path(out_dir, "module_activity_neuron_umap.png"), p_hme_grid, width = 14, height = 12, dpi = 300)

# 5. Plot module correlogram
cat("Plotting module correlogram...\n")
png(file.path(out_dir, "module_correlogram.png"), width = 8, height = 8, units = "in", res = 300)
ModuleCorrelogram(seurat_obj, features = "hMEs")
dev.off()

pdf(file.path(out_dir, "module_correlogram.pdf"), width = 8, height = 8)
ModuleCorrelogram(seurat_obj, features = "hMEs")
dev.off()

# 6. Calculate UCell module scores using each module's top 25 genes and visualize on neuron_umap
cat("Computing UCell module scores (top 25 genes per module)...\n")
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method = "UCell"
)
ucell_scores <- GetModuleScores(seurat_obj)
write.csv(ucell_scores, file.path(out_dir, "ucell_module_scores_top25.csv"), row.names = TRUE)

cat("Plotting UCell module scores on neuron_umap...\n")
plot_list_ucell <- ModuleFeaturePlot(
  seurat_obj,
  features = "scores",
  reduction = "neuron_umap",
  order_points = TRUE,
  ucell = TRUE
)
p_ucell_grid <- wrap_plots(plot_list_ucell, ncol = 3) +
  plot_annotation(title = "UCell Module Scores (Top 25 Genes) on neuron_umap")
ggsave(file.path(out_dir, "module_ucell_scores_neuron_umap.png"), p_ucell_grid, width = 14, height = 12, dpi = 300)

# 7. Plot hub-gene network with 3 hub genes and 5 additional genes per module, displaying 75% of connections
n_inner <- 3
n_outer <- 5
n_total_nodes <- n_inner + n_outer
n_conns_75 <- round(0.75 * (n_total_nodes ^ 2))
cat(sprintf("Plotting ModuleNetworkPlot (n_inner=%d, n_outer=%d, n_conns=%d [75%% of %d])...\n",
            n_inner, n_outer, n_conns_75, n_total_nodes^2))

ModuleNetworkPlot(
  seurat_obj,
  n_inner = n_inner,
  n_outer = n_outer,
  n_conns = n_conns_75,
  outdir = net_plots_dir,
  mods = "all"
)

# 8. Run gene-network UMAP with 10 hub genes per module, display 5% of connections, label 5 hub genes per module
cat("Running RunModuleUMAP (n_hubs = 10)...\n")
seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 10,
  n_neighbors = 15,
  min_dist = 0.1
)

umap_df <- GetModuleUMAP(seurat_obj)
write.csv(umap_df, file.path(out_dir, "module_gene_network_umap.csv"), row.names = FALSE)

cat("Plotting ModuleUMAPPlot (edge_prop = 0.05, label_hubs = 5)...\n")
png(file.path(out_dir, "gene_network_umap_hdwgcna.png"), width = 10, height = 10, units = "in", res = 300)
ModuleUMAPPlot(
  seurat_obj,
  edge_prop = 0.05,
  sample_edges = TRUE,
  edge.alpha = 0.2,
  label_hubs = 5,
  keep_grey_edges = FALSE
)
dev.off()

# Also generate labeled version using return_graph=TRUE because hdWGCNA 0.4.12 hardcodes vertex.label.cex=0 in ModuleUMAPPlot
g_umap <- ModuleUMAPPlot(
  seurat_obj,
  edge_prop = 0.05,
  sample_edges = TRUE,
  edge.alpha = 0.2,
  label_hubs = 5,
  keep_grey_edges = FALSE,
  return_graph = TRUE
)

plot_labeled_umap <- function(g) {
  layout_mat <- cbind(igraph::V(g)$UMAP1, igraph::V(g)$UMAP2)
  plot(
    g,
    layout = layout_mat,
    edge.color = adjustcolor(igraph::E(g)$color_alpha, alpha.f = 0.2),
    vertex.size = igraph::V(g)$kME * 3,
    edge.curved = 0,
    edge.width = 0.5,
    vertex.color = igraph::V(g)$color,
    vertex.label = igraph::V(g)$label,
    vertex.label.dist = 0.8,
    vertex.label.degree = -pi/4,
    vertex.label.family = "Helvetica",
    vertex.label.font = 3,
    vertex.label.color = igraph::V(g)$fontcolor,
    vertex.label.cex = 0.55,
    vertex.frame.color = igraph::V(g)$framecolor,
    margin = 0.05,
    main = "Gene-Network UMAP (10 hubs/module, 5% edges, 5 labeled hubs/module)"
  )
}

png(file.path(out_dir, "gene_network_umap.png"), width = 11, height = 11, units = "in", res = 300)
plot_labeled_umap(g_umap)
dev.off()

pdf(file.path(out_dir, "gene_network_umap.pdf"), width = 11, height = 11)
plot_labeled_umap(g_umap)
dev.off()

# Save updated Seurat object
saveRDS(seurat_obj, file.path(out_dir, "seurat_hdwgcna_completed.rds"))
cat("\nAll module calculations, tables, plots, and updated Seurat object saved to:", out_dir, "\n")
