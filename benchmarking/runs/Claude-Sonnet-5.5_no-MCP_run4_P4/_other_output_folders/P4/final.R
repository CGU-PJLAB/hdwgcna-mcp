options(future.globals.maxSize=20*1024^3)
suppressMessages({library(Seurat);library(hdWGCNA);library(WGCNA);library(ggplot2);library(enrichR)})
o <- readRDS("seurat_hdwgcna_modules.rds"); DefaultAssay(o) <- "RNA"
mods <- levels(GetModules(o)$module); mods <- mods[mods!="grey"]
cat("modules:",mods,"\n")
for(m in mods){
  cat("Plotting",m,"\n")
  # ModuleNetworkPlot writes a PDF itself into its own folder
  ModuleNetworkPlot(o, mods=m, outdir="module_network_plots_raw", n_inner=10, n_outer=15)
  for(ext in c("pdf","png")) NULL
}
