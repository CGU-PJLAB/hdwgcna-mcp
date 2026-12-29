suppressMessages({library(Seurat);library(hdWGCNA);library(WGCNA);library(ggplot2)})
enableWGCNAThreads(4)
o <- readRDS("seurat_with_metacells.rds")
DefaultAssay(o) <- "RNA"
grps <- unique(as.character(GetMetacellObject(o)$annotation))
o <- SetDatExpr(o, group_name=grps, group.by="annotation", assay="RNA", slot="data")
o <- TestSoftPowers(o, networkType="signed", corFnc="cor")
pt <- GetPowerTable(o)
write.csv(pt,"soft_power_table.csv",row.names=FALSE)
pl <- PlotSoftPowers(o)
png("soft_power_diagnostics.png",width=1600,height=1200,res=150); print(patchwork::wrap_plots(pl,ncol=2)); dev.off()
# recommended power at R2 >= 0.8
rec <- pt$Power[pt$SFT.R.sq >= 0.8][1]
cat("Recommended power (R2>=0.8):", rec, "\n")
writeLines(paste("Recommended power at R2 0.8:", rec, "\nUsed power: 7"),"soft_power_summary.txt")
print(pt[,c("Power","SFT.R.sq","slope","mean.k.")])
o <- ConstructNetwork(o, soft_power=7, networkType="signed", TOMType="signed",
  corType="pearson", minModuleSize=50, mergeCutHeight=0.2, tom_name="MHb_TOM",
  overwrite_tom=TRUE, detectCutHeight=0.995, deepSplit=4)
png("network_dendrogram.png",width=1600,height=900,res=150); PlotDendrogram(o,main="MHb hdWGCNA dendrogram"); dev.off()
mods <- GetModules(o); write.csv(mods,"gene_modules.csv",row.names=FALSE)
print(table(mods$module))
saveRDS(o,"seurat_hdwgcna_network.rds")
