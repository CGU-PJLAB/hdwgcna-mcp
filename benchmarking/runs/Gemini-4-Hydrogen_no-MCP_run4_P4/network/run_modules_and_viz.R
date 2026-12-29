suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(WGCNA)
  library(UCell)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(igraph)
})

options(future.globals.maxSize = 8 * 1024^3)
set.seed(12345)
enableWGCNAThreads(nThreads = 4)

out_dir <- "/output/network"
rds_in <- file.path(out_dir, "seurat_wgcna_network.rds")
tom_file <- file.path(out_dir, "TOM", "MHb_Neuron_power7_TOM.rda")
hub_net_dir <- file.path(out_dir, "ModuleNetworks")
dir.create(hub_net_dir, showWarnings = FALSE, recursive = TRUE)

cat("Loading Seurat object from:", rds_in, "\n")
seurat_obj <- readRDS(rds_in)
wgcna_name <- "MHb_Neuron"
seurat_obj <- SetActiveWGCNA(seurat_obj, wgcna_name)

# Fix TOMFiles path (ConstructNetwork appended getwd() to an already absolute path)
if (!file.exists(tom_file)) {
  stop("TOM file not found at expected path: ", tom_file)
}
net_data <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
net_data$TOMFiles <- tom_file
seurat_obj <- SetNetworkData(seurat_obj, net_data, wgcna_name = wgcna_name)

# 1. Compute module eigengenes (accounting for Sample differences)
cat("\nComputing ModuleEigengenes with group.by.vars = 'Sample'...\n")
seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars = "Sample",
  assay = "RNA",
  verbose = FALSE,
  wgcna_name = wgcna_name
)

# 2. Compute gene connectivity (kME) for MHb-Neuron cells
cat("\nComputing ModuleConnectivity for MHb-Neuron cells...\n")
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = "cell_type",
  group_name = "MHb-Neuron",
  harmonized = TRUE,
  assay = "RNA",
  layer = "data",
  wgcna_name = wgcna_name
)

# Check modules & counts after ModuleConnectivity
modules_df <- GetModules(seurat_obj, wgcna_name = wgcna_name)
mod_counts <- modules_df %>%
  group_by(module, color) %>%
  summarise(n_genes = n(), .groups = "drop") %>%
  arrange(desc(n_genes))
print(as.data.frame(mod_counts))

# Export module assignments (with kMEs), degrees, MEs/hMEs, and top 10 hub genes
write.csv(modules_df, file = file.path(out_dir, "module_assignments_kME.csv"), row.names = FALSE)
write.csv(mod_counts, file = file.path(out_dir, "module_gene_counts_final.csv"), row.names = FALSE)

deg_df <- tryCatch(GetDegrees(seurat_obj, wgcna_name = wgcna_name), error = function(e) NULL)
if (!is.null(deg_df)) {
  write.csv(deg_df, file = file.path(out_dir, "intramodular_degrees.csv"), row.names = FALSE)
}

hMEs <- GetMEs(seurat_obj, harmonized = TRUE, wgcna_name = wgcna_name)
MEs <- GetMEs(seurat_obj, harmonized = FALSE, wgcna_name = wgcna_name)
write.csv(cbind(cell_barcode = rownames(hMEs), hMEs), file = file.path(out_dir, "module_eigengenes_harmonized.csv"), row.names = FALSE)
write.csv(cbind(cell_barcode = rownames(MEs), MEs), file = file.path(out_dir, "module_eigengenes_unharmonized.csv"), row.names = FALSE)

hub_df_10 <- GetHubGenes(seurat_obj, n_hubs = 10, wgcna_name = wgcna_name)
write.csv(hub_df_10, file = file.path(out_dir, "top10_hub_genes_per_module.csv"), row.names = FALSE)

# 3. kME plots
cat("\nGenerating kME plots...\n")
p_kme <- PlotKMEs(seurat_obj, n_hubs = 10, ncol = 3, wgcna_name = wgcna_name)
ggsave(file.path(out_dir, "kME_plots.pdf"), p_kme, width = 15, height = 12)
ggsave(file.path(out_dir, "kME_plots.png"), p_kme, width = 15, height = 12, dpi = 300)

# 4. Module activity plots on neuron_umap (hMEs)
cat("\nGenerating module activity plots (hMEs) on neuron_umap...\n")
plot_list_hme <- ModuleFeaturePlot(
  seurat_obj,
  features = "hMEs",
  reduction = "neuron_umap",
  order_points = TRUE,
  ucell = FALSE,
  wgcna_name = wgcna_name
)
p_hme <- wrap_plots(plot_list_hme, ncol = 3) +
  plot_annotation(title = "Module Activity (Harmonized Module Eigengenes) on neuron_umap")
ggsave(file.path(out_dir, "module_activity_hMEs_neuron_umap.pdf"), p_hme, width = 14, height = 12)
ggsave(file.path(out_dir, "module_activity_hMEs_neuron_umap.png"), p_hme, width = 14, height = 12, dpi = 300)

# 5. Module correlogram
cat("\nGenerating module correlogram...\n")
pdf(file.path(out_dir, "module_correlogram.pdf"), width = 8, height = 8)
ModuleCorrelogram(seurat_obj, features = "hMEs", exclude_grey = TRUE, wgcna_name = wgcna_name)
dev.off()

png(file.path(out_dir, "module_correlogram.png"), width = 8, height = 8, units = "in", res = 300)
ModuleCorrelogram(seurat_obj, features = "hMEs", exclude_grey = TRUE, wgcna_name = wgcna_name)
dev.off()

# 6. UCell module scores using top 25 genes per module, and plot on neuron_umap
cat("\nComputing UCell module scores using top 25 genes per module...\n")
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method = "UCell",
  wgcna_name = wgcna_name
)

ucell_scores <- GetModuleScores(seurat_obj, wgcna_name = wgcna_name)
write.csv(cbind(cell_barcode = rownames(ucell_scores), ucell_scores),
          file = file.path(out_dir, "module_ucell_scores_top25.csv"), row.names = FALSE)

cat("\nGenerating UCell module score plots on neuron_umap...\n")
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
ggsave(file.path(out_dir, "module_ucell_scores_neuron_umap.pdf"), p_ucell, width = 14, height = 12)
ggsave(file.path(out_dir, "module_ucell_scores_neuron_umap.png"), p_ucell, width = 14, height = 12, dpi = 300)

# 7. Hub-gene network plot: 3 hub genes and 5 additional genes per module, display 75% of connections
cat("\nGenerating hub-gene network plots (n_inner = 3, n_outer = 5, 75% connections = 48)...\n")
n_conns_75pct <- round(0.75 * (3 + 5)^2)
ModuleNetworkPlot(
  seurat_obj,
  n_inner = 3,
  n_outer = 5,
  n_conns = n_conns_75pct,
  mods = "all",
  outdir = hub_net_dir,
  wgcna_name = wgcna_name
)

# 8. Gene-network UMAP: include 10 hub genes from each module, display 5% of connections, label 5 hub genes per module
cat("\nRunning RunModuleUMAP (n_hubs = 10)...\n")
seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 10,
  exclude_grey = TRUE,
  wgcna_name = wgcna_name,
  n_neighbors = 25,
  metric = "cosine",
  spread = 1,
  min_dist = 0.4
)

umap_df <- GetModuleUMAP(seurat_obj, wgcna_name = wgcna_name)
write.csv(umap_df, file = file.path(out_dir, "gene_network_umap_coords.csv"), row.names = FALSE)

cat("\nGenerating gene-network UMAP plot (edge_prop = 0.05, label_hubs = 5)...\n")
pdf(file.path(out_dir, "gene_network_umap.pdf"), width = 10, height = 10)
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

png(file.path(out_dir, "gene_network_umap.png"), width = 10, height = 10, units = "in", res = 300)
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

# Save updated Seurat object in /output/network
cat("\nSaving updated Seurat object...\n")
saveRDS(seurat_obj, file = file.path(out_dir, "seurat_wgcna_network.rds"))

cat("\nAll module calculations and visualizations complete. Files saved in:", out_dir, "\n")
