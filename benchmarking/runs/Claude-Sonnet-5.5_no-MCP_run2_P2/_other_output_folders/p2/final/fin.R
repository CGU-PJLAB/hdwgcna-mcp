options(future.globals.maxSize=20*1024^3)
suppressMessages({library(Seurat);library(hdWGCNA);library(WGCNA);library(enrichR)})
o<-readRDS("/output/modules/seurat_modules.rds")
mods<-setdiff(levels(GetModules(o)$module),"grey");mods<-mods[mods %in% GetModules(o)$module]
dir.create("module_networks",showWarnings=FALSE)
for(m in mods){cat("== module",m,"\n")
 ModuleNetworkPlot(o,mods=m,outdir="module_networks",n_inner=10,n_outer=15)
 d<-file.path("module_networks",m);f<-list.files(d,pattern="pdf$",full.names=TRUE);print(f)}
saveRDS(o,"seurat_final.rds")
