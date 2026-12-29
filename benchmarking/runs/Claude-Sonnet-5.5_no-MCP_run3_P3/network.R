suppressMessages({library(Seurat);library(hdWGCNA);library(WGCNA);library(ggplot2)})
set.seed(12345); enableWGCNAThreads(4)
o<-readRDS("metacells/hdwgcna_metacells_stage.rds")
o<-SetDatExpr(o,group_name="MHb-Neuron",group.by="cell_type",assay="RNA",layer="data")
o<-TestSoftPowers(o,networkType="signed",corFnc="cor")
pt<-GetPowerTable(o); write.csv(pt,"network/soft_power_table.csv",row.names=FALSE)
pl<-PlotSoftPowers(o)
pdf("network/soft_power_diagnostics.pdf",w=10,h=8);print(patchwork::wrap_plots(pl,ncol=2));dev.off()
png("network/soft_power_diagnostics.png",w=2000,h=1600,res=200);print(patchwork::wrap_plots(pl,ncol=2));dev.off()
pt$sft<- -sign(pt$slope)*pt$SFT.R.sq
ok<-pt$Power[pt$sft>=0.8]
cat("Recommended power (R2>=0.8):",if(length(ok))min(ok) else "none reached; fallback", "\n")
print(pt[,c("Power","SFT.R.sq","slope","truncated.R.sq","mean.k.")])
o<-ConstructNetwork(o,soft_power=7,networkType="signed",TOMType="signed",corType="pearson",
 minModuleSize=50,mergeCutHeight=0.2,detectCutHeight=0.995,deepSplit=4,
 tom_name="MHb",overwrite_tom=TRUE,tom_outdir="network",saveConsensusTOMs=TRUE)
png("network/dendrogram.png",w=1800,h=900,res=200);PlotDendrogram(o,main="MHb-Neuron hdWGCNA dendrogram");dev.off()
pdf("network/dendrogram.pdf",w=10,h=5);PlotDendrogram(o,main="MHb-Neuron hdWGCNA dendrogram");dev.off()
mods<-GetModules(o);write.csv(mods,"network/gene_modules.csv",row.names=FALSE)
print(table(mods$module))
saveRDS(o,"network/hdwgcna_network_stage.rds")
