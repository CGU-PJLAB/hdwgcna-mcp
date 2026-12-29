options(future.globals.maxSize=Inf)
suppressMessages({library(Seurat);library(hdWGCNA);library(igraph)})
o<-readRDS("seurat_modules.rds")
mods<-levels(GetModules(o)$module);mods<-mods[mods!="grey"];print(mods)
dir.create("module_networks",showWarnings=FALSE)
for(m in mods){cat("Plotting",m,"\n")
 ModuleNetworkPlot(o,mods=m,outdir="module_networks",n_inner=10,n_outer=15,plot_size=c(6,6))
 cat("done",m,"\n")}
print(list.files("module_networks",recursive=TRUE))
