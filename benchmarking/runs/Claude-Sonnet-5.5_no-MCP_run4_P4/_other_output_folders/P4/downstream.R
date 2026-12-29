suppressMessages({library(Seurat);library(hdWGCNA);library(WGCNA);library(ggplot2);library(patchwork);library(UCell);library(igraph)})
options(future.globals.maxSize=20*1024^3)
enableWGCNAThreads(4)
o <- readRDS("seurat_hdwgcna_network.rds")
DefaultAssay(o) <- "RNA"
# eigengenes (harmonized by Sample)
o <- ModuleEigengenes(o, group.by.vars="Sample")
hMEs <- GetMEs(o); MEs <- GetMEs(o, harmonized=FALSE)
write.csv(hMEs,"harmonized_module_eigengenes.csv"); write.csv(MEs,"module_eigengenes.csv")
# connectivity: use all neuron cells grouped by annotation
o <- SetDatExpr(o, group_name=levels(droplevels(o$annotation)), group.by="annotation", assay="RNA", slot="data")
o <- ModuleConnectivity(o)
mods <- GetModules(o); write.csv(mods,"module_assignments_kME.csv",row.names=FALSE)
hub <- GetHubGenes(o, n_hubs=10); write.csv(hub,"top10_hub_genes_per_module.csv",row.names=FALSE)
# kME plots
pk <- PlotKMEs(o, ncol=5)
ggsave("kME_plots.png",pk,width=16,height=9)
# module activity on neuron_umap
plots <- ModuleFeaturePlot(o, features="hMEs", order=TRUE, reduction="neuron_umap")
ggsave("module_eigengene_featureplots_neuron_umap.png",wrap_plots(plots,ncol=4),width=18,height=12)
# correlogram
png("module_correlogram.png",width=1200,height=1200,res=150); ModuleCorrelogram(o); dev.off()
# UCell
o <- ModuleExprScore(o, n_genes=25, method="UCell")
plots <- ModuleFeaturePlot(o, features="scores", order="shuffle", ucell=TRUE, reduction="neuron_umap")
ggsave("module_UCell_scores_neuron_umap.png",wrap_plots(plots,ncol=4),width=18,height=12)
# hub gene network
png("hub_gene_network.png",width=1800,height=1800,res=150)
HubGeneNetworkPlot(o, n_hubs=3, n_other=5, edge_prop=0.75, mods="all")
dev.off()
# gene network UMAP
o <- RunModuleUMAP(o, n_hubs=10, n_neighbors=15, min_dist=0.1, spread=1)
png("module_gene_network_umap.png",width=1800,height=1800,res=150)
ModuleUMAPPlot(o, edge.alpha=0.25, sample_edges=TRUE, edge_prop=0.05, label_hubs=5, keep_grey_edges=FALSE)
dev.off()
umd <- GetModuleUMAP(o); write.csv(umd,"module_umap_coordinates.csv",row.names=FALSE)
saveRDS(o,"seurat_hdwgcna_modules.rds")
print(head(hub,12)); print(table(hub$module))
