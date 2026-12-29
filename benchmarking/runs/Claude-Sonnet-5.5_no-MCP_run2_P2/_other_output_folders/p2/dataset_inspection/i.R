suppressMessages(library(Seurat))
o<-readRDS("/data/GSE208081_MHb_neuronmap.rds")
sink("inspection.txt")
cat("Class:",class(o),"\nCells:",ncol(o),"\nGenes:",nrow(o),"\n")
cat("Assays:",Assays(o),"\nDefault:",DefaultAssay(o),"\nReductions:",Reductions(o),"\n")
for(a in Assays(o)) cat(a,"dims:",dim(o[[a]]),"\n")
m<-o@meta.data
cat("\nMetadata columns:\n");print(sapply(m,function(x)class(x)[1]))
cat("\nFirst 5 cells:\n");print(head(m,5))
cat("\nDistinct values (up to 20):\n")
for(c in colnames(m)){u<-unique(m[[c]]);cat("\n##",c,"- n distinct:",length(u),"\n");print(head(u,20))}
sink()
