suppressMessages({library(Seurat);library(hdWGCNA)})
options(future.globals.maxSize=20*1024^3); set.seed(12345)
o<-readRDS("modules/hdwgcna_modules_stage.rds")
mods<-setdiff(levels(GetModules(o)$module),"grey"); print(mods)
for(m in mods){
 cat("== module",m,"\n")
 ModuleNetworkPlot(o,mods=m,n_inner=10,n_outer=15,outdir="module_networks")
 cat("done",m,"\n")
}
