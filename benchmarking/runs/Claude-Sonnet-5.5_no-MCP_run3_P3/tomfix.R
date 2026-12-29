suppressMessages({library(Seurat);library(hdWGCNA);library(WGCNA)})
set.seed(12345); enableWGCNAThreads(4)
o<-readRDS("network/hdwgcna_network_stage.rds")
old<-GetModules(o)
o<-ConstructNetwork(o,soft_power=7,networkType="signed",TOMType="signed",corType="pearson",
 minModuleSize=50,mergeCutHeight=0.2,detectCutHeight=0.995,deepSplit=4,
 tom_name="MHb",overwrite_tom=TRUE,tom_outdir="network",saveConsensusTOMs=TRUE)
new<-GetModules(o)
cat("Modules identical:",identical(as.character(old$module),as.character(new$module)),"\n")
saveRDS(o,"network/hdwgcna_network_stage.rds")
